#' BGdvs: Scalable Variational Bayes for Dynamic Variable Selection
#'
#' Dynamic variable selection in high-dimensional time-varying parameter
#' regressions with stochastic volatility, by mean-field variational Bayes
#' (Bianco, Bernardi and Bianchi, 2026). Predictors enter and leave the model
#' over time through Bernoulli indicators whose probabilities follow latent
#' random walks; the variational posterior can treat the coefficients as
#' independent, correlated within groups, or jointly correlated.
#'
#' Main functions: \code{\link{bg_dvs}} (estimation),
#' \code{\link{predict.bgdvs}} (one-step-ahead forecasts),
#' \code{\link{generateData}} (simulation), \code{\link{getGroups}} (groups of
#' correlated predictors), \code{\link{matrixplot}} (plots).
#'
#' @references Bianco, N., Bernardi, M. and Bianchi, D. (2026). Scalable
#'   variational Bayes inference for dynamic variable selection. \emph{Journal
#'   of Computational and Graphical Statistics}, 35(4), 1548-1558.
#'   \doi{10.1080/10618600.2026.2634826}
#'
#' @useDynLib BGdvs, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats rnorm rpois rbinom runif setNames
#' @importFrom utils modifyList
#' @keywords internal
"_PACKAGE"
