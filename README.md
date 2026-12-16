# gofmetric <img src="man/figures/logo.png" align="right" height="175" alt="gofmetric logo"/>

[![License:
GPLv3](https://img.shields.io/badge/license-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![R build
status](https://github.com/dieseor/gofmetric/workflows/R-CMD-check/badge.svg)](https://github.com/dieseor/gofmetric/actions)
[![R build
status](https://github.com/dieseor/gofmetric/workflows/test-coverage/badge.svg)](https://github.com/dieseor/gofmetric/actions)
[![](https://codecov.io/gh/dieseor/gofmetric/branch/main/graph/badge.svg)](https://app.codecov.io/gh/dieseor/gofmetric)
[![](https://img.shields.io/badge/doi-10.48550/arXiv.2609.38158-blue.svg)](https://doi.org/10.48550/arXiv.2609.38158)

## Overview

Companion package for the article *Goodness-of-fit for distributions on
metric spaces* (Serrano et al., 2026). It implements distance-profile
Kolmogorov–Smirnov and Cramér–von Mises goodness-of-fit tests for
distributions on Euclidean, spherical, hyperbolic, compositional, and
product spaces, calibrated by multiplier bootstrap.

## Installation

``` r
# Install it from GitHub
# install.packages("pak")
pak::pak("dieseor/gofmetric")
library(gofmetric)
```

## Usage

### Multivariate normal

``` r
# A sample from a trivariate normal distribution
set.seed(42)
x <- matrix(rnorm(100 * 3), ncol = 3)

# Composite null: mean and covariance are estimated
fit <- gof_test(data = x, h0 = "mvnormal", B = 999, seed = 1)
fit
#> Distance-profile goodness-of-fit test
#> 
#> Model: mvnormal_euclidean (composite null)
#> Sample size: 100
#> Bootstrap: fast (B = 999)
#> 
#> KS: statistic = 1.067, p-value = 0.491
#> CvM: statistic = 0.08441, p-value = 0.367
fit$inference$ks$p_value
#> [1] 0.491

# Simple null N_3(0, I): supply theta
gof_test(data = x, h0 = "mvnormal",
         theta = list(mu = rep(0, 3), Sigma = diag(3)), B = 999, seed = 1)
#> Distance-profile goodness-of-fit test
#> 
#> Model: mvnormal_euclidean (simple null)
#> Sample size: 100
#> Bootstrap: simple null (B = 999)
#> 
#> KS: statistic = 1.318, p-value = 0.541
#> CvM: statistic = 0.1434, p-value = 0.548
```

Use `fixed = list(Sigma = diag(3))` to estimate only the mean. Supply
either `theta` or `fixed`, or omit both to estimate all parameters.
Gaussian covariances must be positive definite, including in bootstrap refits.

The fast bootstrap uses quadrature for both von Mises–Fisher models and
the hyperbolic von Mises–Fisher model, and score Monte Carlo otherwise.

### von Mises–Fisher

``` r
# A von Mises--Fisher sample on the two-dimensional sphere
set.seed(42)
x <- rotasym::r_vMF(n = 100, mu = c(0, 0, 1), kappa = 3)
gof_test(data = x, h0 = "vmf", B = 999, seed = 1)
#> Distance-profile goodness-of-fit test
#> 
#> Model: vmf_chordal (composite null)
#> Sample size: 100
#> Bootstrap: fast (B = 999)
#> 
#> KS: statistic = 1.139, p-value = 0.303
#> CvM: statistic = 0.1071, p-value = 0.186
```

See `?gof_test` for the supported models and options.

## Replicability

The code and materials to reproduce the numerical experiments and real
data applications in the paper and its Supplementary Material are
available in
[replicability_gofmetric](https://github.com/dieseor/replicability_gofmetric). Follow
the pinned R environment in that repository to rerun the published
analyses.

## References

Serrano, D., García-Portugués, E., and Van Keilegom, I. (2026).
Goodness-of-fit for distributions on metric spaces. *arXiv:2609.38158*.
[doi:10.48550/arXiv.2609.38158](https://doi.org/10.48550/arXiv.2609.38158).
