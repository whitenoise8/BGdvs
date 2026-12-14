# BGdvs

<!-- badges: start -->
[![R-CMD-check](https://github.com/whitenoise8/BGdvs/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/whitenoise8/BGdvs/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Scalable variational Bayes for dynamic variable selection in high-dimensional
regressions with time-varying parameters and stochastic volatility, as proposed in

> Bianco, N., Bernardi, M. and Bianchi, D. (2026). Scalable Variational Bayes
> Inference for Dynamic Variable Selection. *Journal of Computational and
> Graphical Statistics*, 35(4), 1548–1558.
> [doi:10.1080/10618600.2026.2634826](https://doi.org/10.1080/10618600.2026.2634826)

The model is

$$y_t = \sum_{j=1}^p \gamma_{j,t}\, b_{j,t}\, x_{j,t-1} + \varepsilon_t, \qquad \varepsilon_t \sim N(0, e^{h_t}),$$

where the latent coefficients $b_{j,t}$ follow random walks. The indicators
$\gamma_{j,t} \in \{0,1\}$ switch predictor $j$ on and off over time, with
probability $\mathrm{expit}(\omega_{j,t})$, and $\omega_{j,t}$ follows a random
walk. The log-volatility $h_t$ is also a random walk; constant volatility is
available too.

| Paper  | `bg_dvs()` call |
|--------|-----------------|
| BG     | `bg_dvs(y, X)` |
| BGS    | `bg_dvs(y, X, options = list(sv = 1, smooth = 1))` |
| BGH    | `bg_dvs(y, X, options = list(sv = 0, smooth = 0))` |
| BG group | `bg_dvs(y, X, meanField = "group", groups = g)` |
| BG joint | `bg_dvs(y, X, meanField = "joint")` |

## Installation

The package contains C++ code, so a compiler toolchain is needed: [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
on Windows, the Xcode command line tools on macOS (`xcode-select --install`).

```r
install.packages("remotes")
remotes::install_github("whitenoise8/BGdvs")
```

## Quick start

```r
library(BGdvs)

# Simulate: 1 always-active, 2 switching, 1 short-lived and 16 irrelevant predictors
set.seed(1)
dat <- generateData(n = 200, p_in = 1, p_dyn = c(1, 1), p_low = 1, p_null = 16,
                    lam = c(100, 50), delta = 20, nu2 = 0.01)

fit <- bg_dvs(dat$y, dat$X)                       # BG, stochastic volatility
fit
fit$mu_q_gamma                                    # inclusion probabilities (p x n)
coef(fit)                                         # time-varying coefficients (p x n)
matrixplot(coef(fit))                             # heatmap (needs ggplot2)

# Smoothed inclusion probabilities, and correlated predictors in groups
fit_s <- bg_dvs(dat$y, dat$X, options = list(sv = 1, smooth = 1))
fit_g <- bg_dvs(dat$y, dat$X, meanField = "group", groups = rep(1:4, each = 5))

# One-step-ahead forecast of y[n+1] given x_n, with log predictive score
fit_f <- bg_dvs(dat$y[-200], dat$X[-200, ])
predict(fit_f, newx = dat$X[200, ], y = dat$y[200])
```

A longer, self-checking example that installs the package from GitHub is in
[`examples/test_from_github.R`](examples/test_from_github.R).

## Data layout and scaling

* `y` has length `n`. `X` is `n x p`, and row `t` must hold the predictors
  used for `y[t]`, i.e. $x_{t-1}$: lag the predictors before calling `bg_dvs()`.
  Add a column of ones for a time-varying intercept. Standardising the
  predictors is advisable.
* **Units of `y` matter.** The algorithm starts from $E[\sigma^2_t] = 2$ and
  $E[\eta^2_j] = 1/\sqrt{n}$ and converges to a local optimum. If `y` is
  multiplied by a constant, the selection can change a lot. For example, in
  the simulation design of the paper (where `sd(y)` is about 5), expressing
  `y` in units 10 times larger or smaller drops the F1 score from about 0.9 to
  0.3–0.5. Keep `y` in units comparable to the paper, or fix the scale with
  `scale_y = s`: `y` is then rescaled to standard deviation `s` for the
  fit, all results are returned in the units of `y`, and they no longer
  depend on those units. The starting values can also be set directly with
  `hyper = list(s2_init = ..., eta2_init = ...)`.

## Hyperparameters and settings

Defaults are returned by `bg_hyper()` and follow the paper:

| Name         | Role                                                                     | Default |
|--------------|--------------------------------------------------------------------------|---------|
| `As`, `Bs`   | IG prior on $\nu^2$ (log-volatility random walk) or on $\sigma^2$ (constant volatility) | 0.01, 0.01 |
| `Ae`, `Be`   | IG prior on $\eta_j^2$ (coefficient random walks)                        | 0.01, 0.01 |
| `Ax`, `Bx`   | IG prior on $\xi_j^2$ (random walks of $\omega_j$); `Bx` controls how fast inclusion probabilities can change | 2, 5 |
| `k0`         | initial states: $b_{j,0} \sim N(0, k_0 \eta_j^2)$, same for $\omega_{j,0}$, $h_0$ | 100 |
| `smIt`       | iterations before smoothing is switched on                               | 50 |

Other arguments of `bg_dvs()`:

* `drop_tol` (default 0.1): a predictor whose inclusion probability is below
  `drop_tol` at all times is removed during the iterations (Proposition 6).
  Use `0` to keep all predictors.
* `Tol_Par` (default 1e-3): stopping tolerance on the variance parameters,
  the inclusion probabilities and the coefficients.
* `maxIter` (default 1000).
* `smooth_df`: number of B-spline functions for smoothing (default `n / 10`).
  A custom basis can be passed as `hyper$W`.
* `scale_y`: see above.

## Output

`bg_dvs()` returns an object of class `"bgdvs"`. All time-varying quantities
are `p x n` matrices:

* `mu_q_beta`, `sigma2_q_beta`: mean and variance of $\beta_{j,t} = \gamma_{j,t} b_{j,t}$;
* `mu_q_gamma`: inclusion probabilities;
* `mu_q_b`, `mu_q_om`: latent states;
* `mu_q_s2`, `mu_q_h`: error variance and log-volatility;
* `active`: predictors not dropped;
* `lowerBound`, `lowerBoundIter`: evidence lower bound;
* `convergence` (1 if the tolerance was met), `iterations`.

## Citation

```r
citation("BGdvs")
```

## Issues and contact

Please open an issue on GitHub, or write to *nicolas.bianco@kit.edu*.
