#' Simulate data with dynamic sparsity
#'
#' Generates time-varying coefficients with different sparsity patterns (as in
#' Section E of the supplement) and a response
#' \eqn{y_t = \sum_j \gamma_{j,t} \beta_{j,t} x_{j,t} + \varepsilon_t} with
#' independent standard normal predictors. Row \code{t} of \code{X} is the
#' predictor vector used for \code{y[t]}, as expected by \code{\link{bg_dvs}}.
#'
#' @param n length of the series.
#' @param p_in number of coefficients always included.
#' @param p_dyn vector: each element adds that many coefficients that switch in
#'   and out of the model; \code{sum(p_dyn)} coefficients in total.
#' @param p_low number of coefficients included only for a short period.
#' @param p_null number of coefficients always zero.
#' @param lam average length of the periods of the dynamic coefficients (one
#'   value per dynamic coefficient, recycled if shorter).
#' @param delta average length of the short active period of the \code{p_low}
#'   coefficients (recycled if shorter).
#' @param thresh minimum absolute value of a non-zero coefficient.
#' @param eta2 innovation variance of the coefficient processes.
#' @param s2 error variance.
#' @param nu2 if \code{NULL} (default), homoskedastic errors; otherwise the
#'   innovation variance of a persistent log-volatility process.
#' @return A list with \code{y} (length \code{n}), \code{X} (\code{n x p}),
#'   \code{beta} and \code{gamma} (\code{p x n}) and \code{s2} (error variances).
#' @examples
#' set.seed(1)
#' dat <- generateData(n = 100, p_in = 1, p_dyn = 1, p_low = 1, p_null = 2, lam = 40, delta = 15)
#' dim(dat$X)
#' @export
generateData <- function(n, p_in, p_dyn, p_low, p_null, lam, delta, thresh = 0.5,
                         eta2 = 0.1, s2 = 0.25, nu2 = NULL) {
  # same random number stream as version 1.0, so that seeded simulations are unchanged
  if (sum(p_dyn) > 0) lam <- rep_len(lam, sum(p_dyn))
  if (p_low > 0) delta <- rep_len(delta, p_low)
  TVPparams <- getTVPparams(n, p_in, p_dyn, p_low, p_null, eta2, lam, delta, thresh)
  p <- p_in + sum(p_dyn) + p_low + p_null
  beta <- TVPparams$beta
  gamma <- TVPparams$gamma
  y <- rep(0, n)
  X <- matrix(rnorm(n * p), n, p)
  if (is.null(nu2)) {
    for (t in 1:n) y[t] <- rnorm(1, sum(X[t, ] * gamma[t, ] * beta[t, ]), sqrt(s2))
    s2out <- s2
  } else {
    h <- rep(1, n + 1)
    m <- log(s2)
    h[1] <- rnorm(1, m, 0.1)
    for (t in 1:n) {
      h[t + 1] <- rnorm(1, m + 0.99 * (h[t] - m), sqrt(nu2))
      y[t] <- rnorm(1, sum(X[t, ] * gamma[t, ] * beta[t, ]), sqrt(exp(h[t + 1])))
    }
    s2out <- exp(h[-1])
  }
  list(y = y, X = X, beta = t(beta), gamma = t(gamma), s2 = s2out)
}

getTVPparams = function(n,p_in,p_dyn,p_low,p_null,eta2,lam,delta,thresh=0.5) {
  
  p = p_in+sum(p_dyn)+p_low+p_null
  beta = NULL
  
  if (p_in > 0) {
    beta1 = matrix(0,n+1,p_in)
    for (j in 1:p_in) {
      c = sample(c(-1,1),1)*runif(1,2,4)
      beta1[1,j] = rnorm(1,c,0.01)
      for (t in 1:n) {
        while (abs(beta1[t+1,j]) < thresh) {
          beta1[t+1,j] = rnorm(1,c+0.98*(beta1[t,j]-c),sqrt(eta2))
        }
      }
    }
    beta = cbind(beta,beta1)
  }
  
  if (sum(p_dyn) > 0) {
    beta_ = matrix(0,n+1,sum(p_dyn))
    
    for (j in 1:sum(p_dyn)) {
      
      tint = cumsum(c(1,rpois(n,lam[j])))
      tint = tint[tint<n]
      tint = c(tint,n)
      
      signal = rbinom(1,1,0.5)
      
      for (id in 2:length(tint)-1) {
        
        if (signal == 0)  {
          beta_[tint[id]:tint[id+1],j] = 0
          signal = 1
        } else {
          c = sample(c(-1,1),1)*runif(1,thresh,1.5)
          beta_[tint[id],j] = c
          for (t in tint[id]:tint[id+1]) {
            while (abs(beta_[t+1,j]) < thresh) {
              beta_[t+1,j] = rnorm(1,c+0.98*(beta_[t,j]-c),sqrt(eta2))
            }
          }
          signal = 0
        }
      }
    }
    
    beta = cbind(beta,beta_)
  }
  
  if (p_low > 0) {
    beta1_ = matrix(0,n+1,p_low)
    
    for (j in 1:p_low) {
      
      tint = rpois(1,delta[j])
      start = sample(1:(n-tint),1)
      
      c = sample(c(-1,1),1)*runif(1,thresh,1.5)
      beta1_[start,j] = c
      for (t in start:(start+tint)) {
        while (abs(beta1_[t+1,j]) < thresh) {
          beta1_[t+1,j] = rnorm(1,c+0.98*(beta1_[t,j]-c),sqrt(eta2))
        }
      }
      
    }
    
    beta = cbind(beta,beta1_)
  }
  
  if (p_null > 0) {
    beta0 = matrix(0,n+1,p_null)
    beta = cbind(beta,beta0)
  }
  
  beta = matrix(beta,n+1,p)
  beta = beta[-1,]
  beta = matrix(beta,n,p)
  
  gamma = matrix(1,n,p)
  gamma[beta == 0] = 0
  
  out = list(beta=beta,gamma=gamma)
  
  out
}

#' Groups of correlated predictors
#'
#' Clusters the predictors by their correlation with
#' \code{klaR::corclust} and \code{klaR::cvtree} (as in Section E.2 of the
#' supplement) and splits groups larger than \code{maxSize}.
#'
#' @param X \code{n x p} matrix of predictors.
#' @param mincor minimum within-group correlation passed to \code{klaR::cvtree}.
#' @param maxSize maximum group size.
#' @return A list with \code{groups}, the group of each column of \code{X} (to
#'   pass to \code{bg_dvs(..., meanField = "group", groups = )}),
#'   \code{group_index} and \code{varOrder} (the groups of the variables ordered
#'   by group, and that order).
#' @export
getGroups <- function(X, mincor = 0.1, maxSize = 20) {
  if (!requireNamespace("klaR", quietly = TRUE))
    stop("getGroups() requires the 'klaR' package: install.packages(\"klaR\")")
  clust <- klaR::corclust(X)
  cl <- klaR::cvtree(clust, mincor = mincor)$cluster
  .split_groups(cl, maxSize)
}

# Order clusters by size, split those larger than maxSize, return groups
.split_groups <- function(cl, maxSize) {
  cardGroups <- tapply(cl, cl, length)
  grIds <- as.numeric(names(cardGroups))[order(cardGroups, decreasing = TRUE)]
  newGr <- NULL; varOrd <- NULL
  for (v in seq_along(grIds)) {
    newGr <- c(newGr, rep(v, sum(cl == grIds[v])))
    varOrd <- c(varOrd, which(cl == grIds[v]))
  }
  redGr <- integer(0)
  for (v in unique(newGr)) {
    lvid <- sum(newGr == v)
    base <- if (length(redGr)) max(redGr) else 0L
    redGr <- c(redGr, base + as.integer(ceiling(seq_len(lvid) / maxSize)))
  }
  groups <- integer(length(cl)); groups[varOrd] <- redGr
  list(groups = groups, group_index = redGr, varOrder = varOrd)
}

#' Heatmap of time-varying coefficients
#'
#' @param m1 \code{p x n} matrix (e.g. \code{fit$mu_q_beta} or
#'   \code{fit$mu_q_gamma}).
#' @param ynames labels of the rows; \code{"none"} hides them.
#' @param xdate values of the time axis (default \code{1:n}).
#' @return The \code{ggplot} object, invisibly (the plot is printed).
#' @export
matrixplot <- function(m1, ynames = NULL, xdate = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("matrixplot() requires the 'ggplot2' package: install.packages(\"ggplot2\")")
  m1 <- as.matrix(m1)
  p <- nrow(m1); n <- ncol(m1)
  hide <- !is.null(ynames) && identical(ynames[1], "none")
  if (is.null(ynames) || hide) ynames <- if (!is.null(rownames(m1))) rownames(m1) else seq_len(p)
  if (is.null(xdate)) xdate <- seq_len(n)
  df <- data.frame(x = rep(xdate, each = p), y = rep(rev(seq_len(p)), times = n), value = as.vector(m1))
  x <- y <- value <- NULL
  lim <- max(abs(df$value), 1e-12)
  pl <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(low = "red", mid = "white", high = "blue", midpoint = 0,
                                  limits = c(-lim, lim), name = "Value") +
    ggplot2::scale_y_continuous(breaks = seq_len(p), labels = rev(ynames), expand = c(0, 0)) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.title = ggplot2::element_blank())
  if (hide) pl <- pl + ggplot2::theme(axis.text.y = ggplot2::element_blank())
  print(pl)
  invisible(pl)
}
