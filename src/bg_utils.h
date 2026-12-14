// Numerical helpers for BGdvs: scalar and block tridiagonal algebra for the
// Gaussian Markov random fields b_j, omega_j and h, and small distribution
// helpers.
#ifndef BGDVS_UTILS_H
#define BGDVS_UTILS_H

#include <RcppArmadillo.h>
#include <cmath>
#include <algorithm>

namespace bgdvs {

const double LOG2PI = std::log(2.0 * M_PI);

inline double expit(double x) {
  if (x >= 0) { double e = std::exp(-x); return 1.0 / (1.0 + e); }
  double e = std::exp(x); return e / (1.0 + e);
}
inline double bg_log1pexp(double x) {        // log(1 + exp(x))
  return (x > 0) ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x));
}
inline double logcosh(double x) {          // log(cosh(x)), x >= 0
  x = std::fabs(x);
  return x + std::log1p(std::exp(-2.0 * x)) - M_LN2;
}
inline double bern_entropy(double p) {
  double h = 0.0;
  if (p > 0.0) h -= p * std::log(p);
  if (p < 1.0) h -= (1.0 - p) * std::log1p(-p);
  return h;
}
inline double ig_elog(double a, double b) { return std::log(b) - R::digamma(a); }
inline double ig_entropy(double a, double b) {
  return a + std::log(b) + R::lgammafn(a) - (1.0 + a) * R::digamma(a);
}
// E_q[log IG(x; a0, b0)] when q(x) = IG(a, b)
inline double ig_elogprior(double a0, double b0, double a, double b) {
  return a0 * std::log(b0) - R::lgammafn(a0) - (a0 + 1.0) * ig_elog(a, b) - b0 * a / b;
}

// Diagonal of the random-walk precision Q (size N = n + 1)
inline arma::vec q_diag(arma::uword N, double k0) {
  arma::vec q(N); q.fill(2.0); q(0) = 1.0 + 1.0 / k0; q(N - 1) = 1.0;
  return q;
}
// Q * m for the random-walk precision
inline arma::vec q_times(const arma::vec& qd, const arma::vec& m) {
  arma::uword N = m.n_elem;
  arma::vec out = qd % m;
  out.subvec(0, N - 2) -= m.subvec(1, N - 1);
  out.subvec(1, N - 1) -= m.subvec(0, N - 2);
  return out;
}

// ---------------------------------------------------------------------------
// Scalar symmetric tridiagonal P: diagonal a, constant off-diagonal b.
// Solution of P x = g, diagonal and super-diagonal of P^{-1}, log|P|: O(N).
// ---------------------------------------------------------------------------
struct Tri {
  arma::vec x, d, od;
  double logdet;
};

inline Tri tri_solve(const arma::vec& a, double b, const arma::vec& g) {
  const arma::uword N = a.n_elem;
  arma::vec r(N), s(N), z(N);
  r(0) = a(0);
  for (arma::uword i = 1; i < N; i++) r(i) = a(i) - b * b / r(i - 1);
  s(N - 1) = a(N - 1);
  for (arma::uword i = N - 1; i-- > 0;) s(i) = a(i) - b * b / s(i + 1);
  Tri out;
  out.x.set_size(N);
  z(0) = g(0);
  for (arma::uword i = 1; i < N; i++) z(i) = g(i) - (b / r(i - 1)) * z(i - 1);
  out.x(N - 1) = z(N - 1) / r(N - 1);
  for (arma::uword i = N - 1; i-- > 0;) out.x(i) = z(i) / r(i) - (b / r(i)) * out.x(i + 1);
  out.d = 1.0 / (r + s - a);
  out.od.set_size(N - 1);
  for (arma::uword i = 0; i + 1 < N; i++) out.od(i) = -b * out.d(i) / s(i + 1);
  out.logdet = arma::accu(arma::log(r));
  return out;
}

// ---------------------------------------------------------------------------
// Block tridiagonal P with diagonal blocks A_t (m x m, t = 0..N-1) and
// constant off-diagonal block -E, E = diag(e) (the random-walk prior).
// Returns P^{-1} g, the diagonal blocks of P^{-1}, the diagonals of the
// super-diagonal blocks of P^{-1} and log|P|. Cost O(N m^3).
// ---------------------------------------------------------------------------
struct BlockTri {
  arma::mat x;        // m x N  (column t = mean at time t)
  arma::cube S;       // m x m x N  diagonal blocks of P^{-1}
  arma::mat od;       // m x (N-1)  diag of the (t, t+1) blocks of P^{-1}
  double logdet;
};

inline BlockTri block_tri_solve(const arma::cube& A, const arma::vec& e, const arma::mat& g) {
  const arma::uword m = A.n_rows, N = A.n_slices;
  arma::mat B = -arma::diagmat(e);
  arma::cube Rinv(m, m, N), Sinv(m, m, N);
  BlockTri out;
  out.logdet = 0.0;
  // forward pivots R_t = A_t - B R_{t-1}^{-1} B
  arma::mat R = A.slice(0);
  for (arma::uword t = 0; t < N; t++) {
    if (t > 0) R = A.slice(t) - B * Rinv.slice(t - 1) * B;
    R = arma::symmatu(R);
    Rinv.slice(t) = arma::inv_sympd(R);
    out.logdet += arma::log_det_sympd(R);
  }
  // backward pivots S_t = A_t - B S_{t+1}^{-1} B
  arma::mat Sp = A.slice(N - 1);
  for (arma::uword t = N; t-- > 0;) {
    if (t < N - 1) Sp = A.slice(t) - B * Sinv.slice(t + 1) * B;
    Sinv.slice(t) = arma::inv_sympd(arma::symmatu(Sp));
  }
  // solve
  arma::mat z(m, N);
  z.col(0) = g.col(0);
  for (arma::uword t = 1; t < N; t++) z.col(t) = g.col(t) - B * (Rinv.slice(t - 1) * z.col(t - 1));
  out.x.set_size(m, N);
  out.x.col(N - 1) = Rinv.slice(N - 1) * z.col(N - 1);
  for (arma::uword t = N - 1; t-- > 0;) out.x.col(t) = Rinv.slice(t) * (z.col(t) - B * out.x.col(t + 1));
  // diagonal and first off-diagonal blocks of the inverse
  out.S.set_size(m, m, N);
  out.od.set_size(m, N - 1);
  for (arma::uword t = 0; t < N; t++) {
    arma::mat Rt = arma::inv_sympd(arma::symmatu(Rinv.slice(t)));   // R_t
    arma::mat St = arma::inv_sympd(arma::symmatu(Sinv.slice(t)));   // S_t
    out.S.slice(t) = arma::inv_sympd(arma::symmatu(Rt + St - A.slice(t)));
  }
  for (arma::uword t = 0; t + 1 < N; t++) {
    arma::mat C = -out.S.slice(t) * B * Sinv.slice(t + 1);
    out.od.col(t) = C.diag();
  }
  return out;
}

} // namespace bgdvs

#endif
