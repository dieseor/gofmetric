
# gofmetric

[![R CI](https://github.com/dieseor/gofmetric/actions/workflows/ci.yml/badge.svg)](https://github.com/dieseor/gofmetric/actions/workflows/ci.yml) [![R 3.5 compatibility](https://github.com/dieseor/gofmetric/actions/workflows/r35-compat.yml/badge.svg)](https://github.com/dieseor/gofmetric/actions/workflows/r35-compat.yml) [![Coverage](https://codecov.io/gh/dieseor/gofmetric/branch/main/graph/badge.svg)](https://app.codecov.io/gh/dieseor/gofmetric)

`gofmetric` implements distance-profile Kolmogorov–Smirnov and Cramér–von Mises goodness-of-fit tests for distributions on metric spaces. It accompanies [*Goodness-of-fit for distributions on metric spaces*](https://arxiv.org/abs/2609.38158).

## Install

The package declares R 3.5.0 or newer. CI installs and smoke-tests it with R 3.5.3 on Linux, and separately compiles and smoke-tests the C++ backend on Windows with archived `Rcpp` 1.0.11. It checks R 4.4.0 and 4.4.2 on Windows, macOS, and Linux with the dependencies in [`renv.lock`](renv.lock). Full installation on Windows or macOS with R 3.5 and versions R 3.6–4.3 have not been tested.

For a fresh install, use a supported R version with available binary or source builds of the package’s current CRAN dependencies. The installed package no longer requires `sphunif` or its indirect `gsl` dependency. An ordinary install does not restore historical dependencies. Install the development version from GitHub:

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

A von Mises–Fisher sample on S² (unit vectors in R³):

``` r
set.seed(1)
x <- rotasym::r_vMF(100, mu = c(0, 0, 1), kappa = 3)
fit <- gof_test(x, h0 = "vmf", B = 999, seed = 1, n_cores = 3)
fit$inference$ks$p_value
fit$inference$cvm$p_value
```

`n_cores` sets the number of parallel workers; use `n_cores = 1` to run serially.

The `h0` argument chooses among twelve distribution families and the joint sunspots time-and-location model. See `?gof_test` for their names and each wrapper’s help page for its data format and parameters. For `mvnormal`, pass a matrix even for one-dimensional data: `matrix(x, ncol = 1)`. The joint sunspots model accepts a list with `x` (unit-sphere positions) and `s` (times in `(0, 1)`), or a four-column matrix. It currently supports a fitted composite null with the fast bootstrap.

## Reproduce the paper

The historical project environment is recorded in [`renv.lock`](renv.lock) and is kept separate from the current-dependency installation checks. It uses R 4.4.2. Individual saved runs can have different package versions: for example, the [sunspots run’s `sessionInfo.txt`](real_data/reruns/paper_main_realdata_B1000_3cores_20260831_113532/sunspots/sessionInfo.txt) records `sphunif` 1.4.3, while the lockfile records 1.4.2. Consult each run’s session information when checking its exact provenance. After restoring the lockfile environment, run the scripts from the repository root:

``` sh
Rscript -e 'renv::restore()'
R CMD INSTALL .
bash paper/run_simulations.sh   # long cluster campaign
bash paper/run_real_data.sh
sh paper/rebuild_figures.sh paper/rendered
```

The repository also contains data processing and figure generation code. The simulation campaign is computationally expensive.

## Citation

Run `citation("gofmetric")` for the versioned software citation and the three-author article citation. The package is distributed under the MIT license.
