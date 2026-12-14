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
  expect_error(gof_test(x, "normal",
                        null = list(type = "composite", fixed = list(sigm = 1))),
               "Unknown name sigm in null\\$fixed")
})

test_that("gof_test checks scalar arguments", {
  expect_error(gof_test(NULL, "normal", B = 2.8), "B must be")
  expect_error(gof_test(NULL, "normal", n_cores = 0), "n_cores must be")
  expect_error(gof_test(NULL, "normal", alpha = 1), "alpha must be")
  expect_error(gof_test(NULL, "vmf_fixed_kappa", kappa = 0),
               "strictly positive")
})

test_that("gof_test checks control values", {
  expect_error(gof_test(x, "normal", control = list(derivative_method = "wrong")),
               "derivative_method")
  expect_error(gof_test(cbind(x, x^2), "mvnormal", control = list(
                          derivative_method = "quadrature",
                          gaussian_quadrature_abs_tol = c(1, 2))),
               "gaussian_quadrature_abs_tol must be positive and finite")
  expect_error(gof_test(NULL, "vmf", control = list(derivative_grid_size = 32L)),
               "odd")
  expect_error(gof_test(NULL, "spherical_time_mixture",
                        control = list(time_quad_n = 1L)), "time_quad_n.*between 2")
  key <- "control$quadform_control$mc_batch_size"
  expect_error(gof_test(cbind(x, x^2), "mvnormal",
                        control = list(quadform_control = list(mc_batch_size = .5))),
               paste(key, "must be a single integer"), fixed = TRUE)
})

test_that("gof_test checks the null hypothesis", {
  expect_error(gof_test(x, "normal", theta = theta,
                        null = list(type = "simple", theta = theta)),
               "either.*theta.*null")
  expect_error(gof_test(x, "normal",
                        null = list(type = "simple", theta = theta, fixed = theta)),
               "null\\$fixed.*composite")
  expect_error(gof_test(x, "vmf",
                        null = list(type = "composite", fixed = list(kappa = 3))),
               "null\\$fixed.*not supported")
  expect_error(gof_test(x, "normal", theta = theta, bootstrap = "fast"),
               paste("only implemented for composite nulls.*standard",
                     "multiplier bootstrap"))
  s <- cbind(rbind(c(0, 0, 1), c(0, 1, 0), c(1, 0, 0)), c(.2, .5, .8))
  expect_error(gof_test(s, "spherical_time_mixture", bootstrap = "reestimated"),
               "requires.*fast")
  expect_error(gof_test(s, "spherical_time_mixture", theta = list()),
               "requires.*composite")
  v <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(.6, .8, 0))
  expect_error(gof_test(v, "vmf", theta = c(0, 0, 0, 3), B = 2L),
               "incompatible dimension")
  singular <- list(type = "composite", fixed = list(Sigma = diag(c(1, 1, 0))))
  expect_error(gof_test(cbind(x, x^2, x^3), "mvnormal", null = singular, B = 2L),
               "must be positive definite in a composite null")
})

test_that("gof_test checks that the data fit the model", {
  expect_error(gof_test(matrix(1, 2L, 2L), "cardioid", k = 2L),
               "S^2 sample with three columns", fixed = TRUE)
  # A singular observed covariance under a composite null
  line <- rbind(c(-1, 0), c(1, 0))
  expect_error(gof_test(line, "mvnormal", B = 2L),
               "Multivariate normal fitted covariance Sigma must be positive definite")
})

test_that("explicit control options must apply to the requested procedure", {
  x <- c(-2, -1, .3, 1, 1.8)
  mc <- list(quadform_control = list(mc_batch_size = 16L))
  quad <- list(derivative_method = "quadrature",
               gaussian_quadrature_abs_tol = 1e-7)
  expect_silent(gof_test(cbind(x, x^2), "mvnormal", control = c(mc, quad),
                         B = 2L, seed = 41L))
  expect_error(gof_test(cbind(x, x^2), "mvnormal", bootstrap = "reestimated",
                        control = quad), "derivative_method.*requires a fast")
  expect_error(gof_test(matrix(x), "mvnormal", control = mc),
               "quadform_control.*requires at least two Gaussian coordinates")
  expect_error(gof_test(NULL, "small_circle", control = list(optim_control =
                          list(refit = list(optim = list(maxit = 5L))))),
               "refit.*requires a route that can refit")
})

test_that("simple nulls take theta directly and have no refits to retain", {
  simple <- gof_test(y, h0 = "normal", theta = theta, B = 19, seed = 3,
                     keep = list(observed_profiles = TRUE,
                                 bootstrap_thetas = TRUE))
  direct <- gof_test(y, h0 = "normal",
                     null = list(type = "simple", theta = theta), B = 19,
                     seed = 3)
  expect_identical(simple$inference, direct$inference)
  expect_identical(simple$bootstrap, direct$bootstrap)
  expect_identical(simple$bootstrap$used, "reestimated")
  expect_null(simple$bootstrap$theta_star)
})

test_that("retaining observed profiles or discarding bootstrap statistics preserves inference", {
  set.seed(5701)
  data <- rhvmf_polar(14, c(sqrt(2), 1, 0), 4)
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
                      null = list(type = "composite", fixed = fixed), B = 2L,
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

test_that("actual fallbacks retain the ordered bootstrap refits when requested", {
  op <- options(gofmetric.chunk_size = 2L)
  on.exit(options(op), add = TRUE)
  set.seed(1)
  cases <- list(
    cardioid = list(
      data = rbind(diag(3), -diag(3)),
      k = 1L,
      statistics = c("ks", "cvm")
    ),
    uniform_beta_mixture = list(
      data = r_sph_uniform_beta_mixture(16L, c(0, 0, 1), .2, 8, .65),
      distance_type = "geodesic", statistics = "cvm",
      control = list(profile_l_max = 24L, profile_quad_n = 24L)
    )
  )
  reasons <- c(cardioid = "cardioid_rho_zero_nonidentification",
               uniform_beta_mixture = "uniform_beta_mixture_shape_nonregular")
  for (family in names(cases)) {
    run <- function(method, retain = TRUE) {
      do.call(gof_test, c(cases[[family]], list(
        h0 = family, bootstrap = method, B = 3L, seed = 17L,
        keep = list(observed_profiles = TRUE, bootstrap_thetas = retain))))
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
    theta_star <- fallback$bootstrap$theta_star
    expect_identical(theta_star, direct$bootstrap$theta_star)
    expect_identical(fallback$observed, direct$observed)
    expect_identical(fallback$bootstrap$statistics, direct$bootstrap$statistics)
    expect_identical(fallback$inference, direct$inference)
    if (family == "cardioid") {
      expect_warning(discarded <- run("fast", retain = FALSE), reason)
      expect_null(discarded$bootstrap$theta_star)
    }
  }
})

test_that("simple parameters have exact names and a single compatible direction", {
  expect_error(gof_test(1:4, "normal", list(mu_wrong = 0, sigma = 1)), "mu")
  x <- cbind(cosh(0:2), sinh(0:2), 0)
  for (mu in list(x, c(1, 0, 0, 0, 0))) {
    expect_error(gof_test(x, "hvmf", list(mu = mu, kappa = 2)), "one direction")
  }
})
