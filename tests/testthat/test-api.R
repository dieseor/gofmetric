x <- c(-2, -1, 0, 1, 2)
theta <- list(mu = 0, sigma = 1)
set.seed(41)
y <- rnorm(30)

# One assertion per class of user-facing argument error
test_that("gof_test checks h0 and the names in its list arguments", {
  expect_error(gof_test(x, h0 = "not_a_model"), "must be one of")
  expect_error(gof_test(x, "normal", kappa = 3), "Unknown name kappa")
  expect_error(gof_test(x, "normal", NULL, "fast", 2L, "ks", 7L, 1L, TRUE),
               "of \\.\\.\\. must be named")
  expect_error(gof_test(x, "normal", control = FALSE),
               "control must be a named list")
  expect_error(gof_test(x, "normal", control = list(derivative_mc_szie = NULL)),
               "Unknown name derivative_mc_szie")
  expect_error(gof_test(x, "normal", fixed = list(sigm = 1)),
               "Unknown name sigm in fixed")
})

test_that("gof_test checks scalar arguments", {
  expect_error(gof_test(NULL, "normal", B = 2.8), "B must be")
  expect_error(gof_test(NULL, "normal", n_cores = 0), "n_cores must be")
  expect_error(gof_test(NULL, "normal", alpha = 1), "alpha must be")
  expect_error(gof_test(NULL, "vmf_fixed_kappa"), "kappa must be")
  expect_error(gof_test(NULL, "vmf_fixed_kappa", kappa = 0), "kappa must be")
})

test_that("gof_test checks control values", {
  expect_error(gof_test(x, "normal", control = list(derivative_method = "wrong")),
               "derivative_method")
  expect_error(gof_test(NULL, "cardioid", k = 1, control = list(
    optim_control = list(observed = list(fnscale = -1)))), "Unknown name fnscale")
  expect_error(gof_test(NULL, "vmf", control = list(derivative_grid_size = 32L)),
               "odd")
  expect_error(gof_test(NULL, "spherical_time_mixture",
                        control = list(time_quad_n = 1L)), "time_quad_n.*between 2")
  expect_error(gof_test(x, "normal", keep = list(bootstrap_thetas = TRUE)),
               "Unknown name bootstrap_thetas")
  expect_error(gof_test(matrix(x), "mvnormal", control = list(quadform_control = list())),
               "Unknown name quadform_control")
})

test_that("gof_test checks the null hypothesis", {
  expect_error(gof_test(x, "normal", null = list()), "Unknown name null")
  expect_error(gof_test(x, "normal", theta, fixed = list(mu = 0)), "either theta or fixed")
  expect_error(gof_test(x, "vmf", fixed = list(kappa = 3)), "fixed.*not supported")
  expect_error(gof_test(diag(2), "vmf", 1:2), "must be a list")
  s <- cbind(rbind(c(0, 0, 1), c(0, 1, 0), c(1, 0, 0)), c(.2, .5, .8))
  expect_error(gof_test(s, "spherical_time_mixture", bootstrap = "reestimated"),
               "requires.*fast")
  expect_error(gof_test(s, "spherical_time_mixture", theta = list()),
               "requires.*composite")
  v <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(.6, .8, 0))
  expect_error(gof_test(v, "vmf", theta = list(mu = c(0, 0, 0, 1), kappa = 3),
                        B = 2L),
               "mu must be a vector of length 3")
  singular <- list(Sigma = diag(c(1, 1, 0)))
  expect_error(gof_test(cbind(x, x^2, x^3), "mvnormal", fixed = singular, B = 2L),
               "positive definite")
})

test_that("gof_test checks that the data fit the model", {
  expect_error(gof_test(matrix(1, 2L, 2L), "cardioid", k = 2L),
               "S^2 sample with three columns", fixed = TRUE)
  # A singular observed covariance under a composite null
  line <- rbind(c(-1, 0), c(1, 0))
  expect_error(gof_test(line, "mvnormal", B = 2L),
               "covariance Sigma must be positive definite")
})

test_that("explicit control options must apply to the requested procedure", {
  expect_error(gof_test(NULL, "vmf", control = list(derivative_mc_size = 100L)),
               "derivative_mc_size does not apply")
  expect_error(gof_test(NULL, "mvnormal", control = list(derivative_grid_size = 17L)),
               "derivative_grid_size does not apply")
  expect_error(gof_test(NULL, "small_circle", control = list(optim_control =
                          list(refit = list(optim = list(maxit = 5L))))),
               "refit requires a bootstrap that can refit")
})

test_that("a simple null runs the same multiplier bootstrap for any method", {
  run <- function(...) gof_test(y, "normal", theta = theta, B = 19, seed = 3, ...)
  base <- expect_silent(run())
  expect_identical(expect_silent(run(bootstrap = NULL)), base)
  for (method in c("fast", "reestimated")) {
    expect_message(fit <- run(bootstrap = method), "only under a composite null")
    expect_identical(fit, base)
  }
  expect_identical(base$bootstrap[c("requested", "used", "fallback")],
                   list(requested = "simple null", used = "simple null",
                        fallback = FALSE))
  expect_output(print(base), "Bootstrap: simple null (B = 19)", fixed = TRUE)
  # Control options are checked against the procedure actually run
  expect_error(suppressMessages(run(bootstrap = "fast", control = list(
    derivative_mc_size = 10L))), "derivative_mc_size does not apply")
})

test_that("retaining observed profiles or discarding bootstrap statistics preserves inference", {
  set.seed(5701)
  data <- dget(test_path("fixtures", "statistical-regression.R"))$sample$hvmf
  run <- function(keep = NULL) {
    gof_test(data, "hvmf", bootstrap = "reestimated", B = 3L, seed = 17L,
             keep = keep)
  }
  rng <- .Random.seed
  base <- run()
  retained <- run(list(observed_profiles = TRUE, bootstrap_statistics = FALSE))
  expect_identical(.Random.seed, rng)
  expect_null(retained$bootstrap$statistics)
  expect_identical(retained$inference, base$inference)
  expect_named(base$observed, "theta_hat")
  for (stat in names(retained$inference)) {
    profiles <- retained$observed[[stat]]
    process <- sqrt(nrow(data)) *
      (profiles$empirical_profile - profiles$theoretical_profile)
    statistic <- if (stat == "ks") max(abs(process)) else mean(process^2)
    expect_equal(statistic, retained$inference[[stat]]$observed, tolerance = 1e-14)
  }
})

test_that("valid partial estimation and consistent restrictions are preserved", {
  x <- c(-2, -.4, .5, 1, 1.5)
  cases <- list(
    normal = list(data = x, mu = 0, sigma = 2),
    mvnormal = list(data = matrix(x), mu = 0, Sigma = matrix(2)),
    logistic_gaussian = list(data = cbind(plogis(x), plogis(-x)), mu_ilr = 0,
                             Sigma_ilr = matrix(2))
  )
  for (family in names(cases)) {
    args <- cases[[family]]
    for (unknown in c("mu", "sigma")) {
      fixed <- args[if (unknown == "mu") 3L else 2L]
      fit <- gof_test(args$data, family, bootstrap = "reestimated",
                      fixed = fixed, B = 2L,
                      seed = 7L)
      expect_identical(fit$observed$theta_hat[names(fixed)], fixed)
      # The free normal parameter is its closed-form MLE given the fixed one
      if (family == "normal") {
        expect_equal(fit$observed$theta_hat[[unknown]],
                     if (unknown == "mu") mean(x) else sqrt(mean(x^2)))
      }
    }
  }
})

test_that("actual fallbacks reproduce direct re-estimation", {
  set.seed(1)
  cases <- list(
    cardioid = list(
      data = rbind(diag(3), -diag(3)),
      k = 1L,
      statistics = c("ks", "cvm")
    ),
    uniform_beta_mixture = list(
      data = sample_uniform_beta_mixture(16L, c(0, 0, 1), .2, 8, .65),
      distance_type = "geodesic", statistics = "cvm",
      control = list(profile_l_max = 24L, profile_quad_n = 24L)
    )
  )
  reasons <- c(cardioid = "cardioid_rho_zero_nonidentification",
               uniform_beta_mixture = "uniform_beta_mixture_shape_nonregular")
  for (family in names(cases)) {
    run <- function(method) {
      do.call(gof_test, c(cases[[family]], list(
        h0 = family, bootstrap = method, B = 3L, seed = 17L,
        keep = list(observed_profiles = TRUE))))
    }
    reason <- reasons[[family]]
    expect_warning(fallback <- run("fast"), reason)
    direct <- run("reestimated")
    cvm_profiles <- fallback$observed$cvm
    process <- sqrt(nrow(cases[[family]]$data)) *
      (cvm_profiles$empirical_profile - cvm_profiles$theoretical_profile)
    expect_equal(mean(process^2), fallback$inference$cvm$observed,
                 tolerance = 1e-14)
    expect_identical(fallback$bootstrap[c("requested", "used", "fallback",
                                          "fallback_reason")],
                     list(requested = "fast", used = "reestimated",
                          fallback = TRUE, fallback_reason = reason))
    expect_identical(fallback$observed, direct$observed)
    expect_identical(fallback$bootstrap$statistics, direct$bootstrap$statistics)
    expect_identical(fallback$inference, direct$inference)
  }
})

test_that("simple parameters have exact names and a single compatible direction", {
  expect_error(gof_test(1:4, "normal", list(mu_wrong = 0, sigma = 1)), "mu")
  x <- cbind(cosh(0:2), sinh(0:2), 0)
  for (mu in list(x, c(1, 0, 0, 0, 0))) {
    expect_error(gof_test(x, "hvmf", list(mu = mu, kappa = 2)), "one direction")
  }
})
