
# gofmetric

<img src="man/figures/logo.png" alt="gofmetric logo" align="right" width="160" style="padding: 0 15px; float: right;"/>

[![R CI](https://github.com/dieseor/gofmetric/actions/workflows/ci.yml/badge.svg)](https://github.com/dieseor/gofmetric/actions/workflows/ci.yml) [![R 3.5 compatibility](https://github.com/dieseor/gofmetric/actions/workflows/r35-compat.yml/badge.svg)](https://github.com/dieseor/gofmetric/actions/workflows/r35-compat.yml) [![Coverage](https://codecov.io/gh/dieseor/gofmetric/branch/main/graph/badge.svg)](https://app.codecov.io/gh/dieseor/gofmetric)<br clear="right"/>

## Overview

`gofmetric` implements distance-profile Kolmogorov–Smirnov and Cramér–von Mises goodness-of-fit tests for distributions on metric spaces. It accompanies [*Goodness-of-fit for distributions on metric spaces*](https://arxiv.org/abs/2609.38158).

## Install

Install from GitHub:

``` r
install.packages("remotes")
remotes::install_github("dieseor/gofmetric")
```

## Examples

A 3-dimensional multivariate normal sample:

``` r
library(gofmetric)
set.seed(1)
x <- matrix(rnorm(100 * 3), ncol = 3)
fit <- gof_test(x, h0 = "mvnormal", B = 999, seed = 1, n_cores = 3)
fit$inference$ks$p_value
fit$inference$cvm$p_value
```

Omitting `theta` defines a composite null; supplying `theta` defines a simple null with fixed parameters.

For the same sample, test the simple null N₃(0, I):

``` r
fit_simple <- gof_test(x, h0 = "mvnormal", theta = list(mu = rep(0, 3), Sigma = diag(3)),
                       B = 999, seed = 1, n_cores = 3)
```

A von Mises–Fisher sample on the two-dimensional sphere:

``` r
set.seed(1)
x <- rotasym::r_vMF(100, mu = c(0, 0, 1), kappa = 3)
fit <- gof_test(x, h0 = "vmf", B = 999, seed = 1, n_cores = 3)
fit$inference$ks$p_value
fit$inference$cvm$p_value
```

See `?gof_test` for supported models and options.

## Replicability

The code and materials to reproduce the numerical experiments and real-data applications in the paper and its Supplementary Material are available in [goodness_of_fit_metric_spaces](https://github.com/dieseor/goodness_of_fit_metric_spaces).

## Citation

Run `citation("gofmetric")` to cite the software and article. Licensed under MIT.
