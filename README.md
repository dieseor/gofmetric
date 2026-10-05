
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

`n_cores` sets the number of parallel workers; use `n_cores = 1` to run serially.

See `?gof_test` for supported models and options.

## Reproduce the paper

From the repository root, restore the paper environment in [`renv.lock`](renv.lock) and run:

``` sh
Rscript -e 'renv::restore()'
R CMD INSTALL .
bash paper/run_simulations.sh   # long cluster campaign
bash paper/run_real_data.sh
sh paper/rebuild_figures.sh paper/rendered
```

The simulation campaign is computationally expensive. For exact package versions, consult each saved run’s `sessionInfo.txt`.

## Citation

Run `citation("gofmetric")` to cite the software and article. Licensed under MIT.
