#' Default hyperparameters
#'
#' Default hyperparameters of \code{\link{bg_dvs}}, as in Section 2.1.4 of the
#' paper and Section D of the supplement.
#'
#' \describe{
#'   \item{\code{As}, \code{Bs}}{inverse-gamma prior on the variance \eqn{\nu^2}
#'     of the log-volatility random walk (stochastic volatility) or on the error
#'     variance \eqn{\sigma^2} (constant volatility).}
#'   \item{\code{Ae}, \code{Be}}{inverse-gamma prior on the variances
#'     \eqn{\eta^2_j} of the coefficient random walks.}
#'   \item{\code{Ax}, \code{Bx}}{inverse-gamma prior on the variances
#'     \eqn{\xi^2_j} of the random walks \eqn{\omega_j} driving the inclusion
#'     probabilities. \code{Bx} is the main tuning parameter (see Section D of
#'     the supplement).}
#'   \item{\code{k0}}{scale of the initial states: \eqn{b_{j,0} \sim N(0, k_0 \eta^2_j)},
#'     and likewise for \eqn{\omega_{j,0}} and \eqn{h_0}.}
#'   \item{\code{smIt}}{with smoothing, number of iterations without smoothing
#'     before the B-spline smoothing of the inclusion probabilities is switched on.}
#' }
#' @return A named list.
#' @examples
#' bg_hyper()
#' @export
bg_hyper <- function() {
  list(As = 0.01, Bs = 0.01, Ae = 0.01, Be = 0.01, Ax = 2, Bx = 5, k0 = 100, smIt = 50)
}

#' Dynamic variable selection in time-varying parameter regressions
#'
#' Variational Bayes inference for the dynamic Bernoulli-Gaussian
#' regression of Bianco, Bernardi and Bianchi (2026)
#' \deqn{y_t = \sum_{j=1}^p \gamma_{j,t} b_{j,t} x_{j,t-1} + \varepsilon_t,}
#' where \eqn{b_{j,t}} follows a random walk, \eqn{\gamma_{j,t} \in \{0,1\}}
#' selects predictor \eqn{j} at time \eqn{t} with probability
#' \eqn{\mathrm{expit}(\omega_{j,t})}, \eqn{\omega_{j,t}} follows a random walk, and
#' \eqn{\varepsilon_t} has stochastic or constant volatility.
#'
#' @param y numeric vector of length \code{n}: the response \eqn{y_1, \dots, y_n}.
#' @param X numeric \code{n x p} matrix of predictors. Row \code{t} must hold
#'   the predictors used for \code{y[t]}, i.e. \eqn{x_{t-1}} (lag them before
#'   calling the function). Include a column of ones for a time-varying
#'   intercept.
#' @param hyper list of hyperparameters; entries not given are taken from
#'   \code{\link{bg_hyper}()}. Optional starting values: \code{s2_init}
#'   (default 2) and \code{eta2_init} (default \code{1/sqrt(n)}). For
#'   compatibility, \code{group_index} and \code{W} are also read from here.
#' @param meanField factorisation of \eqn{q(b)}: \code{"full"} (independent
#'   predictors, \code{BG}), \code{"group"} (predictors correlated within the
#'   groups given in \code{groups}, \code{BG group}), \code{"joint"} (all
#'   predictors correlated, \code{BG joint}; slow for large \code{p}).
#' @param options list with \code{sv = 1} (stochastic volatility, default) or
#'   \code{sv = 0} (constant volatility), and \code{smooth = 1} (B-spline
#'   smoothing of the inclusion probabilities, \code{BGS}) or \code{smooth = 0}
#'   (default).
#' @param initialize \code{"null"} (coefficients start at zero) or \code{"OLS"}
#'   (they start at a ridge estimate).
#' @param Tol_Par tolerance of the stopping rule: the algorithm stops when the
#'   relative change of the variance parameters, the largest change of an
#'   inclusion probability and the relative change of the coefficients are all
#'   below \code{Tol_Par}.
#' @param Trace if \code{1}, print the progress of the algorithm.
#' @param groups with \code{meanField = "group"}: vector of length \code{p}
#'   assigning each predictor to a group (see \code{\link{getGroups}}).
#' @param maxIter maximum number of iterations.
#' @param drop_tol a predictor whose inclusion probability is below
#'   \code{drop_tol} at all times is removed from the model during the
#'   iterations (Proposition 6). Set to \code{0} to keep all predictors.
#' @param smooth_df number of B-spline basis functions used for smoothing
#'   (default \code{max(4, round(n / 10))}); ignored if \code{hyper$W} is
#'   given.
#' @param scale_y \code{NULL} (default) or a positive number \code{s}: the
#'   model is then fitted to \code{y} rescaled to standard deviation \code{s},
#'   and all results are converted back to the units of \code{y}. The starting
#'   values of the algorithm (\code{hyper$s2_init}, \code{hyper$eta2_init})
#'   are not scale-free, so the estimates depend on the units of \code{y}
#'   (see Details); fixing \code{scale_y} makes them invariant to rescaling
#'   \code{y}.
#' @details The variational algorithm starts from \eqn{E[\sigma^2_t] = 2}
#'   (\code{hyper$s2_init}) and \eqn{E[\eta^2_j] = 1/\sqrt{n}}
#'   (\code{hyper$eta2_init}), as in the original implementation. Because the
#'   algorithm converges to a local optimum, these values matter: if \code{y}
#'   is multiplied by a constant, the selected predictors can change
#'   substantially (for example, with \code{y} in basis points, irrelevant
#'   predictors can be selected). In the simulation design of the paper
#'   \code{sd(y)} is about 5. Either express \code{y} in units comparable to
#'   those, set \code{scale_y}, or set the starting values to match the scale
#'   of \code{y}.
#'
#' @return An object of class \code{"bgdvs"}: a list with (\code{p x n}
#'   matrices, one row per predictor)
#'   \item{mu_q_beta, sigma2_q_beta}{mean and variance of the time-varying
#'     coefficients \eqn{\beta_{j,t} = \gamma_{j,t} b_{j,t}} (Proposition 3).}
#'   \item{mu_q_gamma}{posterior inclusion probabilities.}
#'   \item{mu_q_b, sigma2_q_b}{mean and variance of the latent states \eqn{b_{j,t}}.}
#'   \item{mu_q_om, sigma2_q_om}{mean and variance of \eqn{\omega_{j,t}}.}
#'   \item{mu_q_eta2, mu_q_xi2}{posterior means of \eqn{\eta^2_j}, \eqn{\xi^2_j}.}
#'   \item{mu_q_s2}{posterior mean of the error variance (a vector over time
#'     with stochastic volatility), plus \code{mu_q_h}, \code{sigma2_q_h} and
#'     \code{mu_q_nu2} with stochastic volatility.}
#'   \item{active}{logical, \code{FALSE} for predictors dropped during the
#'     iterations.}
#'   \item{lowerBound, lowerBoundIter}{evidence lower bound (of the model with
#'     the active predictors) at the end and at each iteration.}
#'   \item{iterations, convergence}{number of iterations and \code{1} if the
#'     tolerance was met (\code{0} if \code{maxIter} was reached).}
#'
#' @references Bianco, N., Bernardi, M. and Bianchi, D. (2026). Scalable
#'   variational Bayes inference for dynamic variable selection. \emph{Journal
#'   of Computational and Graphical Statistics}, 35(4), 1548-1558.
#'   \doi{10.1080/10618600.2026.2634826}
#'
#' @examples
#' set.seed(1)
#' dat <- generateData(n = 150, p_in = 1, p_dyn = 1, p_low = 1, p_null = 7,
#'                     lam = 60, delta = 20)
#' fit <- bg_dvs(dat$y, dat$X)
#' fit
#' round(rowMeans(fit$mu_q_gamma), 2)     # average inclusion probabilities
#' @export
bg_dvs <- function(y, X, hyper = list(),
                   meanField = c("full", "group", "joint"),
                   options = list(sv = 1, smooth = 0),
                   initialize = c("null", "OLS"),
                   Tol_Par = 1e-3, Trace = 0,
                   groups = NULL, maxIter = 1000, drop_tol = 0.1, smooth_df = NULL,
                   scale_y = NULL) {
  cl <- match.call()
  meanField <- match.arg(meanField)
  initialize <- match.arg(initialize)

  # ---- data
  if (is.data.frame(X)) X <- as.matrix(X)
  if (is.vector(X)) X <- matrix(X, ncol = 1)
  if (!is.matrix(X) || !is.numeric(X)) stop("'X' must be a numeric matrix (time in rows, predictors in columns)")
  y <- as.numeric(y)
  n <- length(y); p <- ncol(X)
  if (nrow(X) != n) stop("'X' must have one row per observation of 'y'")
  if (n < 10) stop("at least 10 observations are needed")
  if (anyNA(y) || anyNA(X) || any(!is.finite(y)) || any(!is.finite(X)))
    stop("'y' and 'X' must not contain missing or non-finite values")
  xnames <- if (!is.null(colnames(X))) colnames(X) else paste0("x", seq_len(p))
  sy <- 1
  if (!is.null(scale_y)) {
    if (!is.numeric(scale_y) || length(scale_y) != 1 || !(scale_y > 0))
      stop("'scale_y' must be NULL or a positive number (the standard deviation y is rescaled to)")
    sy <- stats::sd(y) / scale_y
    y <- y / sy
  }
  storage.mode(X) <- "double"

  # ---- options
  if (!is.list(options)) stop("'options' must be a list with elements 'sv' and 'smooth'")
  sv <- if (is.null(options$sv)) 1 else options$sv
  smooth <- if (is.null(options$smooth)) 0 else options$smooth
  if (!sv %in% c(0, 1) || !smooth %in% c(0, 1)) stop("'options$sv' and 'options$smooth' must be 0 or 1")

  # ---- hyperparameters
  if (!is.list(hyper)) stop("'hyper' must be a list")
  defaults <- bg_hyper()
  extra <- c("group_index", "W", "s2_init", "eta2_init")
  unknown <- setdiff(names(hyper), c(names(defaults), extra))
  if (length(unknown)) warning("unknown hyperparameters ignored: ", paste(unknown, collapse = ", "))
  hp <- modifyList(defaults, hyper[intersect(names(hyper), names(defaults))])
  bad <- names(hp)[!vapply(hp, function(v) is.numeric(v) && length(v) == 1 && is.finite(v) && v > 0, logical(1))]
  if (length(bad)) stop("hyperparameters must be positive numbers: ", paste(bad, collapse = ", "))

  for (nm in c("s2_init", "eta2_init")) if (!is.null(hyper[[nm]]) && !(is.numeric(hyper[[nm]]) && hyper[[nm]] > 0))
    stop("'hyper$", nm, "' must be a positive number")
  if (!is.null(hyper$s2_init)) hp$s2inv0 <- 1 / hyper$s2_init
  if (!is.null(hyper$eta2_init)) hp$eta2inv0 <- 1 / hyper$eta2_init
  B0 <- matrix(0, n + 1, p)
  if (initialize == "OLS") {
    b_ols <- solve(crossprod(X) + diag(1, p), crossprod(X, y))
    B0 <- matrix(b_ols, n + 1, p, byrow = TRUE)
  }

  # ---- groups
  if (meanField == "full") grp <- seq_len(p)
  if (meanField == "joint") grp <- rep(1L, p)
  if (meanField == "group") {
    if (is.null(groups)) groups <- hyper$group_index
    if (is.null(groups)) stop("meanField = \"group\" needs 'groups' (one group label per predictor)")
    if (length(groups) != p) stop("'groups' must have one entry per column of 'X'")
    grp <- as.integer(factor(groups))
  }
  # ---- smoothing basis
  W <- matrix(0, n, 0)
  if (smooth == 1) {
    if (!is.null(hyper$W)) {
      W <- as.matrix(hyper$W)
      if (nrow(W) != n) stop("'hyper$W' must have one row per observation")
    } else {
      df <- if (is.null(smooth_df)) max(4, round(n / 10)) else smooth_df
      W <- splines::bs(seq_len(n), df = df, intercept = TRUE)
    }
    W <- unclass(W)
    attributes(W) <- list(dim = dim(W))
  }
  out <- .bg_vb(y, X, as.integer(grp - 1L), sv == 1, hp, W, as.integer(hp$smIt), B0,
                Tol_Par, as.integer(maxIter), drop_tol, as.integer(Trace))
  if (out$convergence == 0)
    warning("the algorithm did not converge in ", maxIter, " iterations")
  for (nm in c("mu_q_b", "sigma2_q_b", "mu_q_gamma", "mu_q_beta", "sigma2_q_beta", "mu_q_om", "sigma2_q_om"))
    rownames(out[[nm]]) <- xnames
  for (nm in c("mu_q_eta2", "mu_q_xi2", "b_last_mean", "om_last_mean", "om_last_var"))
    out[[nm]] <- setNames(as.vector(out[[nm]]), xnames)
  dimnames(out$b_last_cov) <- list(xnames, xnames)
  out$active <- setNames(as.logical(out$active), xnames)
  out$lowerBoundIter <- as.vector(out$lowerBoundIter)
  for (nm in c("mu_q_h", "sigma2_q_h")) if (!is.null(out[[nm]])) out[[nm]] <- as.vector(out[[nm]])
  out$mu_q_s2 <- as.vector(out$mu_q_s2)
  out$groups <- grp
  if (sy != 1) out <- .rescale_fit(out, sy, n)
  out$scale_y <- sy
  out$meanField <- meanField
  out$options <- list(sv = sv, smooth = smooth)
  out$hyper <- hp
  out$dims <- c(n = n, p = p)
  out$call <- cl
  class(out) <- c("bgdvs", "list")
  out
}

#' @export
print.bgdvs <- function(x, ...) {
  cat("Dynamic variable selection (BGdvs)\n")
  cat("  method:     variational Bayes, ", x$meanField, " factorisation\n", sep = "")
  cat("  volatility: ", if (x$options$sv == 1) "stochastic" else "constant",
      if (x$options$smooth == 1) ", smoothed inclusion probabilities" else "", "\n", sep = "")
  cat("  data:       n = ", x$dims[["n"]], ", p = ", x$dims[["p"]], "\n", sep = "")
  cat("  active:     ", sum(x$active), " of ", length(x$active), " predictors\n", sep = "")
  cat("  iterations: ", x$iterations, if (x$convergence == 1) " (converged)" else " (NOT converged)", "\n", sep = "")
  cat("  ELBO:       ", format(x$lowerBound, digits = 8), "\n", sep = "")
  invisible(x)
}

#' Time-varying coefficients of a fitted model
#'
#' @param object a fit from \code{\link{bg_dvs}}.
#' @param ... unused.
#' @return The \code{p x n} matrix of posterior means of
#'   \eqn{\beta_{j,t} = \gamma_{j,t} b_{j,t}}.
#' @export
coef.bgdvs <- function(object, ...) object$mu_q_beta

# convert a fit on y / sy back to the units of y
.rescale_fit <- function(out, sy, n) {
  s2 <- sy^2
  mult <- function(nm, f) if (!is.null(out[[nm]])) out[[nm]] <<- out[[nm]] * f
  for (nm in c("mu_q_b", "mu_q_beta", "b_last_mean")) mult(nm, sy)
  for (nm in c("sigma2_q_b", "sigma2_q_beta", "b_last_cov", "mu_q_eta2", "mu_q_s2", "b_q_s2")) mult(nm, s2)
  if (!is.null(out$mu_q_h)) out$mu_q_h <- out$mu_q_h + 2 * log(sy)
  if (!is.null(out$lowerBound)) {
    out$lowerBound <- out$lowerBound - n * log(sy)
    out$lowerBoundIter <- out$lowerBoundIter - n * log(sy)
  }
  out
}
