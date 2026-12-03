test_that("simple hypotheses reject explicit fitting options", {
  x <- c(-2, -1, 0, 1, 2)
  theta <- list(mu = 0, sigma = 1)
  expect_error(gof_test(x, "normal", theta, unknown_param = "mu"), "unknown_param.*null\\$fixed")
  expect_error(gof_test(x, "normal", theta, control = list(optim_control = list())),
               "optim_control.*composite")
  expect_error(gof_test(NULL, "cardioid", k = 2,
    null = list(type = "simple", theta = list(mu = c(1, 0, 0), rho = .2),
                theta_start = list(mu = c(1, 0, 0), rho = .2))),
    "theta_start.*control\\$theta_start")
})

test_that("numeric controls and selectors reject malformed explicit values", {
  x <- c(-2, -1, 0, 1, 2)
  expect_error(gof_test(x, "normal", distance_profile_backend = c("r", "wrong")),
               "distance_profile_backend")
  expect_error(gof_test(x, "normal", control = list(derivative_mc_size = 42.9)),
               "derivative_mc_size")
  expect_error(gof_test(x, "normal", control = list(derivative_mc_seed = "12")),
               "derivative_mc_seed")
  expect_error(gof_test(x, "normal", control = list(derivative_method = "wrong")),
               "derivative_method")
  expect_error(gof_test(x, "normal",
    ks_grid = list(mode = "smaple", omega_grid = 0, t_grid = .3)), "ks_grid.*mode")
  expect_error(gaussian_quadrature_settings(list(gaussian_quadrature_abs_tol = c(1, 2))),
               "gaussian_quadrature_abs_tol")
  expect_error(mvnormal_quadform_settings(list(mvnormal_quadform_method = c("auto", "imhof"))),
               "mvnormal_quadform_method")
  expect_error(mvnormal_quadform_settings(list(mvnormal_quadform_mc_conf_level = 1)),
               "mvnormal_quadform_mc_conf_level")
  expect_error(mvnormal_quadform_settings(list(logistic_gaussian_quadform_eps = -1)),
               "mvnormal_quadform_eps")
})

test_that("an invalid derivative selector gives model-specific advice", {
  for (family in c("mvnormal", "logistic_gaussian")) {
    expect_error(gof_test(NULL, family, control = list(derivative_method = "Deterministic")),
                 "deterministic.*Use 'score_mc'")
  }
  for (family in c("vmf", "hvmf", "vmf_fixed_kappa")) {
    # `vmf_fixed_kappa` needs its known concentration before the selector is checked.
    args <- list(NULL, family, control = list(derivative_method = "deterministic"))
    if (family == "vmf_fixed_kappa") args$kappa <- 3
    expect_error(do.call(gof_test, args), "deterministic.*Use 'quadrature'")
  }
  expect_error(gof_test(NULL, "normal", control = list(derivative_method = "deterministic")),
               "deterministic.*Omit `control\\$derivative_method`")
})

test_that("multiplier generators validate vector type and scale before coercion", {
  x <- c(-2, -1, 0, 1, 2)
  run <- function(value, mean = 1, sd = 1) {
    gof_test(x, "normal", theta = list(mu = 0, sigma = 1), B = 2L,
      multipliers = list(generator = function(n) value, mean = mean, sd = sd))
  }
  for (value in list(as.character(x), x + 1i, matrix(x), as.list(x))) {
    expect_error(run(value), "real numeric or logical vector")
  }
  expect_error(run(rep(TRUE, 5), 1e300, 1e-300), "positive and finite")
  expect_error(run(rep(TRUE, 5), 1e-300, 1e300), "positive and finite")
  for (value in c(FALSE, TRUE)) {
    logical_draw <- run(rep(value, 5))
    real_draw <- run(rep(as.numeric(value), 5))
    expect_identical(logical_draw$inference, real_draw$inference)
    expect_identical(logical_draw$bootstrap$statistics, real_draw$bootstrap$statistics)
  }
})
