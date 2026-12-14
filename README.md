# BGdvs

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

## Installation

```r
install.packages("remotes")
remotes::install_github("whitenoise8/BGdvs")
```

## Issues and contact

Please open an issue on GitHub, or write to *nicolas.bianco@kit.edu*.
