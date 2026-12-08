test_that("bootstrap scalars are checked before coercion and fitting", {
  bad_numbers <- list(numeric(), c(1, 2), NA_real_, NaN, Inf, "2", TRUE, 2 + 1i)
  bad_integers <- c(bad_numbers, list(2.8, .Machine$integer.max + 1))
  for (arg in c("B", "n_cores", "seed", "alpha")) {
    invalid <- if (arg == "alpha") c(bad_numbers, list(0, 1)) else bad_integers
    if (arg != "alpha" && arg != "seed") {
      invalid <- c(invalid, list(0, -1, NULL))
    }
    for (value in invalid) {
      args <- setNames(list(value), arg)
      expect_error(do.call(gof_test, c(list(data = NULL, h0 = "normal"), args)),
                   paste0("`", arg, "`"), fixed = TRUE)
    }
  }
  for (family in gof_test_families()) {
    args <- list(data = NULL, h0 = family, bootstrap = "fast", B = 2.8)
    if (family == "cardioid") args$k <- 2L
    if (family == "vmf_fixed_kappa") args$kappa <- 2
    expect_error(do.call(gof_test, args), "`B`", fixed = TRUE)
  }
})

test_that("model orders, fixed concentration and multiplier moments are numeric scalars", {
  for (k in list("2", TRUE, 2 + 1i, 2.8, .Machine$integer.max + 1)) {
    expect_error(gof_test(NULL, "cardioid", k = k), "`k`", fixed = TRUE)
  }
  for (kappa in list("2", TRUE, 2 + 1i, numeric(), c(1, 2), Inf, 0)) {
    expect_error(gof_test(NULL, "vmf_fixed_kappa", kappa = kappa), "`kappa`",
                 fixed = TRUE)
  }
  x <- c(-1, 0, 1)
  multipliers <- list(generator = rexp, mean = 1, sd = 1)
  for (arg in c("mean", "sd")) {
    for (value in list("1", TRUE, 1 + 1i, c(1, 2), NA_real_, 0)) {
      multipliers[[arg]] <- value
      expect_error(gof_test(x, "normal", multipliers = multipliers),
                   paste0("`multipliers$", arg, "`"), fixed = TRUE)
    }
    multipliers[[arg]] <- 1
  }
})

test_that("invalid KS grids name the offending component", {
  run <- function(grid) gof_test(c(-1, 0, 1), "normal", statistics = "ks",
                                 B = 1L, ks_grid = grid)
  expect_error(run(1), "`ks_grid`", fixed = TRUE)
  for (radii in list(NULL, numeric(), c(0, NA_real_), NaN, -Inf, -1, "1", TRUE,
                     1 + 1i)) {
    expect_error(run(list(omega_grid = 0, t_grid = radii)), "`ks_grid$t_grid`",
                 fixed = TRUE)
  }
  for (centers in list(NULL, numeric(), c(0, NA_real_), Inf, "1", 1 + 1i,
                       matrix(numeric(), 0, 2), list(
                         c(.2, .8), c(.2, .3, .5)))) {
    expect_error(run(list(omega_grid = centers, t_grid = 0)),
                 "`ks_grid$omega_grid`", fixed = TRUE)
  }
  expect_error(gof_test(
    cbind(c(-1, 0, 1), c(1, 1, 1)), "mvnormal", statistics = "ks", B = 1L,
    ks_grid = list(omega_grid = matrix(0, 1, 3), t_grid = 0)
  ), paste0("Could not compute distances for the fixed KS grid: ",
            "`data` and `omega` have incompatible ambient dimensions."), fixed = TRUE)
})

test_that("integer-valued doubles and valid KS grid boundaries retain their meaning", {
  x <- c(-1.2, -0.8, 0, 0.4, 1.9)
  run <- function(grid, B = 1, n_cores = 1, seed = 0) {
    gof_test(x, "normal", theta = list(mu = 0, sigma = 1), statistics = "ks",
             ks_grid = grid, B = B, n_cores = n_cores, seed = seed)
  }
  grid <- list(omega_grid = c(-1, 0), t_grid = c(Inf, 0, 1, 0))
  fit <- run(grid)
  expect_identical(fit$grid, grid)
  expect_identical(fit$inference, run(grid, 1L, 1L, 0L)$inference)
  expect_identical(fit$inference,
                   run(grid, n_cores = .Machine$integer.max)$inference)
  expect_identical(fit$inference, run(list(omega_grid = matrix(grid$omega_grid,
                                                               ncol = 1),
                                            t_grid = grid$t_grid))$inference)
  expect_identical(
    run(NULL, seed = -1)$inference,
    run(list(mode = "SAMPLE_POINTS_UNIQUE_DISTANCES"), seed = -1L)$inference)
  expect_error(
    gof_test(x, "normal", statistics = "cvm", B = 1L, ks_grid = grid),
    "`ks_grid` requires the KS statistic.", fixed = TRUE)
  expect_null(gof_test(x, "normal", statistics = "cvm", B = 1L)$grid)
})
