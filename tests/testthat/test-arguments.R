# One assertion per class of user-facing argument error
x <- c(-2, -1, 0, 1, 2)
theta <- list(mu = 0, sigma = 1)

test_that("gof_test checks h0 and the names in its list arguments", {
  expect_error(gof_test(x, h0 = "not_a_model"), "must be one of")
  expect_error(gof_test(x, "normal", kappa = 3), "Unknown name kappa")
  expect_error(gof_test(x, "normal", keep = list(), keep = NULL),
               "keep at most once")
  expect_error(gof_test(x, "normal", NULL, "fast", 2L, "ks", 7L, 1L, TRUE),
               "arguments must be named")
  expect_error(gof_test(x, "normal", control = FALSE),
               "control must be a named list")
  expect_error(gof_test(x, "normal", control = list(derivative_mc_szie = NULL)),
               "Unknown name derivative_mc_szie")
  expect_error(gof_test(x, "normal", null = list(types = "composite")),
               "Unknown name types")
  expect_error(gof_test(x, "normal",
                        null = list(type = "composite", fixed = list(sigm = 1))),
               "Unknown name sigm in null\\$fixed")
  expect_error(gof_test(x, "normal", keep = FALSE), "keep must be a named list")
  expect_error(gof_test(x, "normal", keep = list(observed_profile = TRUE)),
               "Unknown name observed_profile")
  expect_error(gof_test(x, "normal", keep = list(observed_profiles = 1L)),
               "observed_profiles.*must be TRUE or FALSE")
  expect_error(gof_test(x, "normal", statistics = "ks",
                        ks_grid = list(omega_grid = 0, t_grid = .5, t_grdi = .5)),
               "Unknown name.*t_grdi")
})

test_that("gof_test checks scalar and multiplier arguments", {
  expect_error(gof_test(NULL, "normal", B = 2.8), "B must be")
  expect_error(gof_test(NULL, "normal", n_cores = 0), "n_cores must be")
  expect_error(gof_test(NULL, "normal", seed = NA_real_), "seed must be")
  expect_error(gof_test(NULL, "normal", alpha = 1), "alpha must be")
  expect_error(gof_test(NULL, "cardioid", k = 2.8), "k must be")
  expect_error(gof_test(NULL, "vmf_fixed_kappa", kappa = 0),
               "strictly positive")
  expect_error(gof_test(NULL, "vmf_fixed_kappa", theta = list(mu = c(1, 0, 0))),
               "Supply kappa through")
  expect_error(gof_test(x, "normal",
                        multipliers = list(generator = rexp, mean = "1", sd = 1)),
               "multipliers$mean", fixed = TRUE)
  expect_error(gof_test(x, "normal",
                        multipliers = list(generator = rexp, mean = 1, sd = 0)),
               "multipliers$sd", fixed = TRUE)
  run <- function(value, mean = 1, sd = 1) gof_test(x, "normal", theta = theta,
    B = 2L, multipliers = list(generator = function(n) value, mean = mean, sd = sd))
  expect_error(run(as.character(x)), "must return n finite nonnegative numbers")
  expect_error(run(rep(TRUE, 5), 1e300, 1e-300), "positive and finite")
})

test_that("gof_test checks the KS grid", {
  run <- function(grid, data = c(-1, 0, 1), h0 = "normal")
    gof_test(data, h0, statistics = "ks", B = 1L, ks_grid = grid)
  expect_error(run(1), "ks_grid", fixed = TRUE)
  expect_error(run(list(omega_grid = 0, t_grid = -1)), "ks_grid$t_grid",
               fixed = TRUE)
  expect_error(run(list(omega_grid = c(0, NA_real_), t_grid = 0)),
               "ks_grid$omega_grid", fixed = TRUE)
  expect_error(run(list(omega_grid = matrix(0, 1, 3), t_grid = 0),
                   cbind(c(-1, 0, 1), c(1, 1, 1)), "mvnormal"),
               "ks_grid$omega_grid and the data have incompatible ambient dimensions.",
               fixed = TRUE)
  expect_error(gof_test(x, "normal", statistics = "cvm", B = 1L,
                        ks_grid = list(omega_grid = 0, t_grid = 1)),
               "ks_grid requires the KS statistic.", fixed = TRUE)
})

test_that("gof_test checks control values", {
  expect_error(gof_test(x, "normal", control = list(derivative_mc_size = 42.9)),
               "derivative_mc_size")
  expect_error(gof_test(x, "normal", control = list(derivative_method = "wrong")),
               "derivative_method")
  expect_error(gof_test(x, "normal", control = list(progress_bar = 1L)),
               "TRUE or FALSE")
  expect_error(gof_test(cbind(x, x^2), "mvnormal", control = list(
                          derivative_method = "quadrature",
                          gaussian_quadrature_abs_tol = c(1, 2))),
               "gaussian_quadrature_abs_tol must be positive and finite")
  expect_error(gof_test(NULL, "vmf", control = list(derivative_grid_size = 32L)),
               "odd")
  expect_error(gof_test(NULL, "spherical_time_mixture",
                        control = list(time_quad_n = 1L)), "time_quad_n.*between 2")
  expect_error(gof_test(NULL, "cardioid", k = 2L, bootstrap = "reestimated",
                        control = list(optim_control = list(
                          observed = list(maxit = 1.5)))),
               "observed\\$maxit.*integer")
  expect_error(gof_test(cbind(x, x^2), "mvnormal",
                        control = list(quadform_control = list(mc_batch_size = .5))),
               "mc_batch_size")
})

test_that("gof_test checks the null hypothesis", {
  expect_error(gof_test(x, "normal", theta = theta,
                        null = list(type = "simple", theta = theta)),
               "either.*theta.*null")
  expect_error(gof_test(x, "normal", null = list(type = c("simple", "composite"))),
               "null\\$type")
  expect_error(gof_test(x, "normal", null = list(type = "composite", theta = theta)),
               "null\\$theta.*simple")
  expect_error(gof_test(x, "normal",
                        null = list(type = "simple", theta = theta, fixed = theta)),
               "null\\$fixed.*composite")
  expect_error(gof_test(x, "normal", null = list(type = "composite", fixed = theta)),
               "fix both.*simple null")
  expect_error(gof_test(x, "vmf",
                        null = list(type = "composite", fixed = list(kappa = 3))),
               "null\\$fixed.*not supported")
  expect_error(gof_test(x, "normal", theta = theta, bootstrap = "fast"),
               "only implemented for composite nulls")
  s <- cbind(rbind(c(0, 0, 1), c(0, 1, 0), c(1, 0, 0)), c(.2, .5, .8))
  expect_error(gof_test(s, "spherical_time_mixture", bootstrap = "reestimated"),
               "only.*fast")
  expect_error(gof_test(s, "spherical_time_mixture", theta = list()),
               "requires.*composite")
})

test_that("valid argument forms keep their meaning", {
  x <- c(-1.2, -0.8, 0, 0.4, 1.9)
  run <- function(grid, B = 1, n_cores = 1, seed = 0) {
    gof_test(x, "normal", theta = list(mu = 0, sigma = 1), statistics = "ks",
             ks_grid = grid, B = B, n_cores = n_cores, seed = seed)
  }
  grid <- list(omega_grid = c(-1, 0), t_grid = c(Inf, 0, 1, 0))
  fit <- run(grid)
  expect_identical(fit$grid, grid)
  expect_identical(fit$inference, run(grid, 1L, 1L, 0L)$inference)
  expect_identical(fit$inference, run(list(omega_grid = matrix(grid$omega_grid, ncol = 1),
                                           t_grid = grid$t_grid))$inference)
  expect_null(gof_test(x, "normal", statistics = "cvm", B = 1L)$grid)
})

test_that("explicit control options must apply to the requested procedure", {
  x <- c(-2, -1, .3, 1, 1.8)
  mc <- list(quadform_control = list(mc_batch_size = 16L))
  quad <- list(derivative_method = "quadrature",
               gaussian_quadrature_abs_tol = 1e-7)
  expect_silent(gof_test(cbind(x, x^2), "mvnormal", control = c(mc, quad),
                         B = 2L, seed = 41L))
  expect_silent(gof_test(matrix(x), "mvnormal", control = quad["derivative_method"],
                         B = 2L, seed = 41L))
  expect_error(gof_test(x, "normal", control = list(time_quad_n = 3L)),
               "time_quad_n.*requires spherical time")
  expect_error(gof_test(cbind(x, x^2), "mvnormal", bootstrap = "reestimated",
                        control = quad), "derivative_method.*requires a fast")
  expect_error(gof_test(NULL, "vmf", control = list(derivative_mc_size = 5L)),
               "derivative_mc_size.*requires a fast score Monte Carlo")
  expect_error(gof_test(matrix(x), "mvnormal", control = mc),
               "quadform_control.*requires at least two Gaussian coordinates")
  expect_error(gof_test(NULL, "small_circle", control = list(optim_control =
                          list(refit = list(optim = list(maxit = 5L))))),
               "refit.*requires a route that can refit")
  expect_error(gof_test(NULL, "small_circle", control = list(optim_control =
                          list(observed = list(factr = 1)))), "Unknown name factr")
  expect_error(gof_test(NULL, "uniform_beta_mixture", bootstrap = "reestimated",
                        control = list(optim_control = list(refit = list(
                          theta_start = list(mu = c(0, 0, 1)))))),
               "Unknown name theta_start.*refit")
})
