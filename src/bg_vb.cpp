// Mean-field variational Bayes for dynamic variable selection in time-varying
// parameter regressions (Bianco, Bernardi and Bianchi, 2026, JCGS).
//
//   y_t = sum_j gamma_{j,t} b_{j,t} x_{j,t-1} + eps_t,   eps_t ~ N(0, sigma2_t)
//   b_j ~ N(0, eta2_j Q^{-1}),  gamma_{j,t} ~ Bern(expit(omega_{j,t})),
//   omega_j ~ N(0, xi2_j Q^{-1}),  h = log sigma2 ~ N(0, nu2 Q^{-1}) or sigma2 ~ IG.
//
// One routine covers the full (K = p), group and joint (K = 1) factorizations
// of q(b), constant or stochastic volatility, the B-spline smoothing of the
// inclusion probabilities (Proposition 5) and the dropping of irrelevant
// predictors (Proposition 6). Row t of X holds x_{t-1}, the predictors used
// for y_t. Proposition numbers refer to the paper and its supplement.

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "bg_utils.h"
#include <R_ext/Applic.h>
#include <vector>

using namespace arma;
using namespace bgdvs;

static double hyper_get(const Rcpp::List& h, const char* name) {
  if (!h.containsElementNamed(name)) Rcpp::stop("hyperparameter '%s' is missing", name);
  return Rcpp::as<double>(h[name]);
}

// Proposition 5 is solved exactly as in the original implementation, with R's
// BFGS routine (the one behind optim(method = "BFGS")) and its default
// settings, warm-started at the previous solution. Note: psi has no interior
// maximiser in general (the logits can drift towards +/- infinity where the
// non-smooth probabilities are close to 0 or 1); the early stopping of BFGS is
// what keeps the fitted trajectories smooth.
struct SmoothData { const mat* W; const vec* om; };

static double smooth_fn(int k, double* f, void* ex) {
  SmoothData* d = static_cast<SmoothData*>(ex);
  vec fv(f, k, false, true);
  vec u = (*d->W) * fv;
  double s = 0.0;
  for (uword t = 0; t < u.n_elem; t++) s += ((*d->om)(t) - u(t)) * expit(u(t)) + bg_log1pexp(u(t));
  return -s;
}

static void smooth_gr(int k, double* f, double* gr, void* ex) {
  SmoothData* d = static_cast<SmoothData*>(ex);
  vec fv(f, k, false, true);
  vec u = (*d->W) * fv, sg(u.n_elem);
  for (uword t = 0; t < u.n_elem; t++) { double s = expit(u(t)); sg(t) = ((*d->om)(t) - u(t)) * s * (1.0 - s); }
  vec g = -((*d->W).t() * sg);
  for (int i = 0; i < k; i++) gr[i] = g(i);
}

static vec smooth_fit(const mat& W, const vec& om, vec f) {
  int k = (int) f.n_elem, fncount = 0, grcount = 0, fail = 0;
  std::vector<int> mask(k, 1);
  SmoothData d = {&W, &om};
  double Fmin = 0.0;
  vmmin(k, f.memptr(), &Fmin, smooth_fn, smooth_gr, 100, 0, mask.data(),
        R_NegInf, 1.490116119384765625e-08, 10, &d, &fncount, &grcount, &fail);
  return f;
}

// [[Rcpp::export(name = ".bg_vb")]]
Rcpp::List bg_vb(const arma::vec& y, const arma::mat& X, const arma::uvec& group, bool sv,
                 Rcpp::List hyper, const arma::mat& W, int smooth_start, const arma::mat& B0,
                 double tol, int maxIter, double drop_tol, int trace) {

  const uword n = y.n_elem, p = X.n_cols, N = n + 1;
  const double nn = (double) n, NN = (double) N;
  if (X.n_rows != n) Rcpp::stop("X must have one row per observation");

  const double As = hyper_get(hyper, "As"), Bs = hyper_get(hyper, "Bs");
  const double Ae = hyper_get(hyper, "Ae"), Be = hyper_get(hyper, "Be");
  const double Ax = hyper_get(hyper, "Ax"), Bx = hyper_get(hyper, "Bx");
  const double k0 = hyper_get(hyper, "k0");
  const bool smoothing = W.n_cols > 0;

  const vec qd = q_diag(N, k0);
  const mat X2 = square(X);

  // ------------------------------------------------------------ state
  mat Mb = B0;                                   // N x p
  mat s2b(N, p); s2b.fill(0.8);
  mat cb(n, p, fill::zeros);                      // Cov(b_t, b_{t+1})
  const double eta2inv0 = hyper.containsElementNamed("eta2inv0") ? Rcpp::as<double>(hyper["eta2inv0"]) : std::sqrt(nn);
  const double s2inv0 = hyper.containsElementNamed("s2inv0") ? Rcpp::as<double>(hyper["s2inv0"]) : 0.5;
  vec eta2inv(p); eta2inv.fill(eta2inv0);
  vec A_eta(p); A_eta.fill(Ae + 0.5 * NN);
  vec B_eta(p), EbQb(p, fill::zeros);
  for (uword j = 0; j < p; j++) B_eta(j) = A_eta(j) / eta2inv(j);
  mat G(n, p); G.fill(0.5);                       // E[gamma]
  mat Mo(N, p, fill::zeros), s2o(N, p), co(n, p, fill::zeros);
  s2o.fill(0.5);
  vec logdet_o(p, fill::zeros), EoQo(p, fill::zeros);
  mat Z(n, p); Z.fill(1e-3);
  vec xi2inv(p); xi2inv.fill(0.1);
  vec A_xi(p); A_xi.fill(Ax + 0.5 * NN);
  vec B_xi(p);
  for (uword j = 0; j < p; j++) B_xi(j) = A_xi(j) / xi2inv(j);
  mat Fsm(smoothing ? W.n_cols : 0, p, fill::zeros);

  // volatility
  vec sinv(n); sinv.fill(s2inv0);                 // E[1/sigma2_t]
  vec mh(N, fill::zeros), s2h(N, fill::ones), oh(n, fill::zeros);
  double logdetPh = 0.0, nu2inv = 3.0, A_nu = As + 0.5 * NN, B_nu = A_nu / 3.0, EhQh = 0.0;
  double A_s = As + 0.5 * nn, B_s = A_s / 0.5;

  // groups and active set
  uword K = group.max() + 1;
  std::vector<uvec> members(K);
  for (uword k = 0; k < K; k++) members[k] = find(group == k);
  std::vector<cube> Sgrp(K);
  std::vector<uvec> members_used = members;
  vec logdetPb(K, fill::zeros);
  uvec active(p, fill::ones);

  vec elboIter(maxIter, fill::zeros);
  vec par_old, gam_old, beta_old;
  bool converged = false, smooth_on = false;
  int it = 0, smooth_it = 0;
  double delta = NA_REAL;

  while (it < maxIter) {
    it++;
    Rcpp::checkUserInterrupt();
    if (smooth_on) smooth_it++;
    members_used = members;

    // fitted contribution of each predictor: x_j E[gamma_j] E[b_j]
    mat Fit = X % G % Mb.rows(1, n);
    vec fit = sum(Fit, 1);

    for (uword k = 0; k < K; k++) {
      const uvec& idx = members[k];
      const uword m = idx.n_elem;
      if (m == 0) continue;
      vec r = y - fit + sum(Fit.cols(idx), 1);    // residual of the other groups

      // ---- q(b_k): Proposition 2 (block tridiagonal, O(n m^3))
      vec e = eta2inv.elem(idx);
      cube A(m, m, N);
      mat g(m, N, fill::zeros);
      A.slice(0) = diagmat(qd(0) * e);
      for (uword t = 1; t < N; t++) {
        rowvec xt = rowvec(X.row(t - 1)).cols(idx);
        rowvec gt = rowvec(G.row(t - 1)).cols(idx);
        mat Egg = gt.t() * gt;
        Egg.diag() = gt.t();                         // E[gamma_j^2] = E[gamma_j]
        A.slice(t) = sinv(t - 1) * ((xt.t() * xt) % Egg) + diagmat(qd(t) * e);
        g.col(t) = sinv(t - 1) * (gt % xt).t() * r(t - 1);
      }
      BlockTri bt = block_tri_solve(A, e, g);
      logdetPb(k) = bt.logdet;
      Sgrp[k] = bt.S;
      for (uword a = 0; a < m; a++) {
        uword j = idx(a);
        Mb.col(j) = bt.x.row(a).t();
        for (uword t = 0; t < N; t++) s2b(t, j) = bt.S(a, a, t);
        cb.col(j) = bt.od.row(a).t();
      }

      // within-group fitted values with the new b_k
      mat Fk = X.cols(idx) % G.cols(idx) % mat(Mb.rows(1, n)).cols(idx);
      vec fitk = sum(Fk, 1);

      for (uword a = 0; a < m; a++) {
        uword j = idx(a);
        // ---- q(eta2_j): Proposition B.8
        vec mb = Mb.col(j);
        EbQb(j) = dot(mb, q_times(qd, mb)) + dot(qd, s2b.col(j)) - 2.0 * accu(cb.col(j));
        B_eta(j) = Be + 0.5 * EbQb(j);
        eta2inv(j) = A_eta(j) / B_eta(j);

        // ---- q(omega_j): Proposition B.3
        vec ao(N), rhs(N, fill::zeros);
        ao(0) = xi2inv(j) * qd(0);
        for (uword t = 1; t < N; t++) { ao(t) = Z(t - 1, j) + xi2inv(j) * qd(t); rhs(t) = G(t - 1, j) - 0.5; }
        Tri to = tri_solve(ao, -xi2inv(j), rhs);
        Mo.col(j) = to.x; s2o.col(j) = to.d; co.col(j) = to.od; logdet_o(j) = to.logdet;

        // ---- q(z_j): Proposition B.7
        for (uword t = 1; t < N; t++) {
          double c = std::sqrt(s2o(t, j) + Mo(t, j) * Mo(t, j));
          Z(t - 1, j) = (c < 1e-8) ? 0.25 : 0.5 * std::tanh(0.5 * c) / c;
        }

        // ---- q(xi2_j): Proposition B.9
        EoQo(j) = dot(to.x, q_times(qd, to.x)) + dot(qd, to.d) - 2.0 * accu(to.od);
        B_xi(j) = Bx + 0.5 * EoQo(j);
        xi2inv(j) = A_xi(j) / B_xi(j);

        // ---- q(gamma_j): Proposition 1
        vec omq(n);
        for (uword t = 1; t < N; t++) {
          double x = X(t - 1, j), bj = Mb(t, j);
          double eps = r(t - 1) - (fitk(t - 1) - x * G(t - 1, j) * bj);
          double covterm = 0.0;
          for (uword l = 0; l < m; l++) if (l != a)
            covterm += X(t - 1, idx(l)) * G(t - 1, idx(l)) * Sgrp[k](l, a, t);
          double v = Mo(t, j) - 0.5 * sinv(t - 1) * (x * x * (s2b(t, j) + bj * bj) - 2.0 * bj * x * eps)
            - sinv(t - 1) * x * covterm;
#ifdef BG_LEGACY
          v = std::max(-10.0, std::min(10.0, v));
#endif
          omq(t - 1) = v;
        }
        vec gnew(n);
        if (smooth_on) {                           // Proposition 5
          Fsm.col(j) = smooth_fit(W, omq, Fsm.col(j));
          vec u = W * Fsm.col(j);
          for (uword t = 0; t < n; t++) gnew(t) = expit(u(t));
        } else {
          for (uword t = 0; t < n; t++) gnew(t) = expit(omq(t));
        }
        vec xb = X.col(j) % Mb.submat(1, j, n, j);
        fitk += xb % (gnew - G.col(j));
        G.col(j) = gnew;
      }
      // refresh the fitted values of this group for the next groups
      mat Fk2 = X.cols(idx) % G.cols(idx) % mat(Mb.rows(1, n)).cols(idx);
      fit += sum(Fk2, 1) - sum(Fit.cols(idx), 1);
      Fit.cols(idx) = Fk2;
    }

    // ---- E[eps_t^2] with within-group covariances
    mat Bt = Mb.rows(1, n), S2t = s2b.rows(1, n);
    vec Ee2 = square(y - fit) + sum(X2 % (G % (S2t + square(Bt)) - square(G % Bt)), 1);
#ifndef BG_LEGACY
    for (uword k = 0; k < K; k++) {
      const uvec& idx = members[k];
      const uword m = idx.n_elem;
      if (m < 2) continue;
      for (uword t = 1; t < N; t++) {
        vec v = (rowvec(X.row(t - 1)).cols(idx) % rowvec(G.row(t - 1)).cols(idx)).t();
        mat St = Sgrp[k].slice(t);
        Ee2(t - 1) += as_scalar(v.t() * St * v) - dot(square(v), St.diag());
      }
    }
#endif

    // ---- volatility
    if (sv) {                                      // Proposition 4 and B.10
      vec splus(N, fill::zeros); splus.subvec(1, n) = Ee2;
      vec ind(N, fill::ones); ind(0) = 0.0;
      vec mu = mh, s2 = s2h, p0 = mh;
      Tri th;
      for (int k = 1; k <= 1000; k++) {
        vec dvec = splus % exp(-mu + 0.5 * s2);
        vec grad = -0.5 * ind + 0.5 * dvec - nu2inv * q_times(qd, mu);
        th = tri_solve(0.5 * dvec + nu2inv * qd, -nu2inv, grad);
        s2 = th.d;
        vec munew = mu + th.x;
#ifdef BG_LEGACY
        munew = clamp(munew, -10.0, 10.0);
        double dl = max(abs((munew - p0) / p0));
        mu = munew; p0 = munew;
        if (k > 1 && dl < 1e-2) break;
#else
        double dl = max(abs(munew - mu));
        mu = munew;
        if (dl < 1e-8) break;
#endif
      }
      mh = mu; s2h = s2; oh = th.od; logdetPh = th.logdet;
      for (uword t = 1; t < N; t++) sinv(t - 1) = std::exp(-mh(t) + 0.5 * s2h(t));
      EhQh = dot(mh, q_times(qd, mh)) + dot(qd, s2h) - 2.0 * accu(oh);
      B_nu = Bs + 0.5 * EhQh;
      nu2inv = A_nu / B_nu;
    } else {                                       // Proposition B.6
      B_s = Bs + 0.5 * accu(Ee2);
      sinv.fill(A_s / B_s);
    }

    // ---- evidence lower bound (of the model with the active predictors)
    double elbo = -0.5 * nn * LOG2PI;
    if (sv) {
      elbo += -0.5 * accu(mh.subvec(1, n)) - 0.5 * dot(sinv, Ee2);
      double Elnu = ig_elog(A_nu, B_nu);
      elbo += -0.5 * NN * LOG2PI - 0.5 * NN * Elnu - 0.5 * std::log(k0) - 0.5 * nu2inv * EhQh
        + 0.5 * NN * (1.0 + LOG2PI) - 0.5 * logdetPh
        + ig_elogprior(As, Bs, A_nu, B_nu) + ig_entropy(A_nu, B_nu);
    } else {
      elbo += -0.5 * nn * ig_elog(A_s, B_s) - 0.5 * (A_s / B_s) * accu(Ee2)
        + ig_elogprior(As, Bs, A_s, B_s) + ig_entropy(A_s, B_s);
    }
    for (uword k = 0; k < K; k++) {
      double m = (double) members[k].n_elem;
      if (m > 0) elbo += 0.5 * NN * m * (1.0 + LOG2PI) - 0.5 * logdetPb(k);
    }
    for (uword j = 0; j < p; j++) {
      if (!active(j)) continue;
      double Eleta = ig_elog(A_eta(j), B_eta(j)), Elxi = ig_elog(A_xi(j), B_xi(j));
      elbo += -0.5 * NN * LOG2PI - 0.5 * NN * Eleta - 0.5 * std::log(k0) - 0.5 * eta2inv(j) * EbQb(j)
        + ig_elogprior(Ae, Be, A_eta(j), B_eta(j)) + ig_entropy(A_eta(j), B_eta(j));
      elbo += -0.5 * NN * LOG2PI - 0.5 * NN * Elxi - 0.5 * std::log(k0) - 0.5 * xi2inv(j) * EoQo(j)
        + 0.5 * NN * (1.0 + LOG2PI) - 0.5 * logdet_o(j)
        + ig_elogprior(Ax, Bx, A_xi(j), B_xi(j)) + ig_entropy(A_xi(j), B_xi(j));
      for (uword t = 1; t < N; t++) {
        double c = std::sqrt(s2o(t, j) + Mo(t, j) * Mo(t, j)), gt = G(t - 1, j);
        elbo += -M_LN2 + (gt - 0.5) * Mo(t, j) - logcosh(0.5 * c) + bern_entropy(gt);
      }
    }
    elboIter(it - 1) = elbo;

    // ---- convergence
    vec par_new(1 + 2 * p);
    par_new(0) = sv ? B_nu / (A_nu - 1.0) : B_s / (A_s - 1.0);
    par_new.subvec(1, p) = B_eta / (A_eta - 1.0);
    par_new.subvec(p + 1, 2 * p) = B_xi / (A_xi - 1.0);
    vec gam_new = vectorise(G), beta_new = vectorise(G % Mb.rows(1, n));
    bool conv_now = false;
    if (it > 1) {
      double d1 = max(abs(par_new - par_old) / par_old);
#ifdef BG_LEGACY
      delta = d1;
#else
      double d2 = max(abs(gam_new - gam_old));
      double d3 = norm(beta_new - beta_old) / std::max(norm(beta_old), 1e-10);
      delta = std::max(d1, std::max(d2, d3));
#endif
      conv_now = delta < tol;
    }
    par_old = par_new; gam_old = gam_new; beta_old = beta_new;

    // ---- smoothing schedule: switch on after smooth_start iterations or at
    //      convergence, then run until convergence with smoothing on
    if (smoothing) {
      if (smooth_on) {
#ifndef BG_LEGACY
        if (smooth_it < 2) conv_now = false;
#endif
      } else {
#ifdef BG_LEGACY
        if (it >= smooth_start) smooth_on = true;
#else
        if (it >= smooth_start || conv_now) { smooth_on = true; conv_now = false; }
#endif
      }
    }

    // ---- drop predictors with negligible inclusion probabilities (Proposition 6)
    if (drop_tol > 0 && it > 1) {
      bool any = false;
      for (uword j = 0; j < p; j++) {
        if (active(j) && G.col(j).max() < drop_tol) {
          active(j) = 0; any = true;
          G.col(j).zeros(); Mb.col(j).zeros(); s2b.col(j).zeros(); cb.col(j).zeros();
        }
      }
      if (any) for (uword k = 0; k < K; k++) {
        uvec keep = find(active.elem(members[k]) == 1);
        members[k] = members[k].elem(keep);
      }
    }

    if (trace > 0)
      Rcpp::Rcout << "iteration " << it << "  ELBO = " << elbo << "  change = " << delta
                  << "  active = " << accu(active) << (smooth_on ? "  (smoothing)" : "") << std::endl;
    if (conv_now) { converged = true; break; }
  }

  // ------------------------------------------------------------ output
  mat Bt = Mb.rows(1, n), S2t = s2b.rows(1, n);
  mat Ebeta = G % Bt;
  mat Vbeta = G % (S2t + square(Bt)) - square(Ebeta);
  // joint covariance of b_{.,T} (block diagonal by group) for forecasting
  mat Sb_last(p, p, fill::zeros);
  for (uword k = 0; k < K; k++) {
    const uvec& idx = members_used[k];
    if (idx.n_elem == 0) continue;
    Sb_last.submat(idx, idx) = Sgrp[k].slice(n);
  }
  for (uword j = 0; j < p; j++) if (!active(j)) Sb_last.row(j).zeros(), Sb_last.col(j).zeros();

  Rcpp::List out;
  out["mu_q_b"] = Bt.t();
  out["sigma2_q_b"] = S2t.t();
  out["mu_q_gamma"] = G.t();
  out["mu_q_beta"] = Ebeta.t();
  out["sigma2_q_beta"] = Vbeta.t();
  out["mu_q_om"] = Mo.rows(1, n).t();
  out["sigma2_q_om"] = s2o.rows(1, n).t();
  out["mu_q_eta2"] = B_eta / (A_eta - 1.0);
  out["mu_q_xi2"] = B_xi / (A_xi - 1.0);
  out["b_last_mean"] = Mb.row(n).t();
  out["b_last_cov"] = Sb_last;
  out["om_last_mean"] = Mo.row(n).t();
  out["om_last_var"] = s2o.row(n).t();
  if (sv) {
    out["mu_q_h"] = mh.subvec(1, n);
    out["sigma2_q_h"] = s2h.subvec(1, n);
    out["mu_q_s2"] = exp(mh.subvec(1, n) + 0.5 * s2h.subvec(1, n));
    out["mu_q_nu2"] = B_nu / (A_nu - 1.0);
    out["a_q_nu2"] = A_nu;
    out["b_q_nu2"] = B_nu;
  } else {
    out["mu_q_s2"] = B_s / (A_s - 1.0);
    out["a_q_s2"] = A_s;
    out["b_q_s2"] = B_s;
  }
  out["active"] = active;
  out["lowerBoundIter"] = elboIter.head(it);
  out["lowerBound"] = elboIter(it - 1);
  out["iterations"] = it;
  out["convergence"] = converged ? 1 : 0;
  out["smoothing_iterations"] = smooth_it;
  return out;
}
