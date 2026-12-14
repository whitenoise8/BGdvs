#' One-step-ahead predictive distribution
#'
#' Simulates from the one-step-ahead predictive distribution of
#' \eqn{y_{n+1}} implied by the variational posterior: the states are
#' propagated with their random-walk dynamics,
#' \eqn{b_{n+1} = b_n + v}, \eqn{\omega_{n+1} = \omega_n + e},
#' \eqn{\gamma_{n+1} \sim \mathrm{Bern}(\mathrm{expit}(\omega_{n+1}))}, and
#' \eqn{h_{n+1} = h_n + u} with stochastic volatility, using the posterior means
#' of \eqn{\eta^2_j}, \eqn{\xi^2_j} and \eqn{\nu^2} as plug-in values. Predictors
#' dropped during the estimation are excluded.
#'
#' @param object a variational fit from \code{\link{bg_dvs}}.
#' @param newx numeric vector of length \code{p}: the predictors \eqn{x_n} used
#'   to forecast \eqn{y_{n+1}}.
#' @param R number of draws.
#' @param y optional realised value of \eqn{y_{n+1}}: if given, the log
#'   predictive score is returned.
#' @param probs probabilities of the predictive quantiles.
#' @param ... unused.
#' @return A list with \code{mean}, \code{sd}, \code{quantiles}, \code{draws}
#'   and, if \code{y} is given, \code{log_score}, the log predictive density at
#'   \code{y} (a Monte Carlo average of Gaussian densities).
#' @export
predict.bgdvs <- function(object, newx, R = 10000, y = NULL,
                          probs = c(0.05, 0.25, 0.5, 0.75, 0.95), ...) {
  p <- object$dims[["p"]]
  newx <- as.numeric(newx)
  if (length(newx) != p) stop("'newx' must have length ", p)
  act <- which(object$active)
  mean_y <- rep(0, R)
  if (length(act)) {
    m <- object$b_last_mean[act]
    S <- object$b_last_cov[act, act, drop = FALSE] + diag(object$mu_q_eta2[act], length(act))
    L <- chol((S + t(S)) / 2)
    b <- matrix(m, R, length(act), byrow = TRUE) + matrix(rnorm(R * length(act)), R) %*% L
    om_sd <- sqrt(object$om_last_var[act] + object$mu_q_xi2[act])
    om <- matrix(object$om_last_mean[act], R, length(act), byrow = TRUE) +
      sweep(matrix(rnorm(R * length(act)), R), 2, om_sd, `*`)
    g <- matrix(stats::runif(R * length(act)), R) < stats::plogis(om)
    mean_y <- drop((g * b) %*% newx[act])
  }
  if (object$options$sv == 1) {
    nT <- length(object$mu_q_h)
    h <- object$mu_q_h[nT] + sqrt(object$sigma2_q_h[nT] + object$mu_q_nu2) * rnorm(R)
    s2 <- exp(h)
  } else {
    s2 <- object$b_q_s2 / stats::rgamma(R, object$a_q_s2)
  }
  draws <- mean_y + sqrt(s2) * rnorm(R)
  out <- list(mean = mean(draws), sd = stats::sd(draws),
              quantiles = stats::quantile(draws, probs), draws = draws)
  if (!is.null(y)) {
    ld <- stats::dnorm(y, mean_y, sqrt(s2), log = TRUE)
    mx <- max(ld)
    out$log_score <- mx + log(mean(exp(ld - mx)))
  }
  out
}
