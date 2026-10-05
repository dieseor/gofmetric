
# gofmetric

[![R CI](https://github.com/dieseor/gofmetric/actions/workflows/ci.yml/badge.svg)](https://github.com/dieseor/gofmetric/actions/workflows/ci.yml) [![R 3.5 compatibility](https://github.com/dieseor/gofmetric/actions/workflows/r35-compat.yml/badge.svg)](https://github.com/dieseor/gofmetric/actions/workflows/r35-compat.yml) [![Coverage](https://codecov.io/gh/dieseor/gofmetric/branch/main/graph/badge.svg)](https://app.codecov.io/gh/dieseor/gofmetric)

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

A von Mises–Fisher sample on the two-dimensional sphere:

``` r
set.seed(1)
x <- rotasym::r_vMF(100, mu = c(0, 0, 1), kappa = 3)
fit <- gof_test(x, h0 = "vmf", B = 999, seed = 1, n_cores = 3)
fit$inference$ks$p_value
fit$inference$cvm$p_value
```

See `?gof_test` for supported models and options.

## Paper reproducibility

Simulation code, real-data analyses, figure and table generation, and saved
results are being separated from this package. They will live in
[goodness_of_fit_metric_spaces](https://github.com/dieseor/goodness_of_fit_metric_spaces).
Until that repository is published, the historical URL redirects to this package.

The reproducibility repository will record the final CRAN-accepted gofmetric
0.1.0 release tag and its exact commit SHA. The paper environment and research
scripts are not required to install or check gofmetric.

## Citation

Run `citation("gofmetric")` to cite the software and article. Licensed under MIT.
