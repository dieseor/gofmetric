test_that("both Monte Carlo batch controls require a representable positive integer", {
  generic <- "mvnormal_quadform_mc_batch_size"
  alias <- "logistic_gaussian_quadform_mc_batch_size"
  expect_identical(mvnormal_quadform_settings()$mc_batch_size, 1000000L)
  for (key in c(generic, alias)) {
    for (value in list(0, -1, .5, 1.5, 2^31 - .5, 2^31, 1e30, Inf, NA, "8", c(1, 2))) {
      expect_error(mvnormal_quadform_settings(setNames(list(value), key)),
                   paste0("`", key, "` must be a single integer"))
    }
    for (value in c(1, 8, .Machine$integer.max)) {
      expect_identical(mvnormal_quadform_settings(setNames(list(value), key))$mc_batch_size,
                       as.integer(value))
    }
  }
  expect_identical(mvnormal_quadform_settings(setNames(list(8, 16), c(generic, alias)))$mc_batch_size, 8L)
  expect_error(mvnormal_quadform_settings(setNames(list(8, .5), c(generic, alias))), alias)
})

test_that("MC diagnostics report the requested level and each threshold's interval", {
  local_mocked_bindings(mvnormal_quadform_one_auto = function(...) list(status = "needs_mc"))
  control <- list(mvnormal_quadform_mc_batch_size = 64L, mvnormal_quadform_mc_conf_level = .90,
                  mvnormal_quadform_mc_abs_error = .5)
  expect_message(result <- mvnormal_quadform_cdf_diagnostics(c(.5, 0, 3), c(.5, 1),
                                                             control = control), "complete.*CI90")
  p <- result$probability[c(1L, 3L)]
  expect_true(p[1L] < p[2L])
  intervals <- mvnormal_quadform_cp_interval(p * 64L, 64L, .90)
  for (j in seq_len(2L)) {
    detail <- result$details[[c(1L, 3L)[j]]]$mc
    expect_identical(detail$n, 64L)
    expect_identical(detail$interval, intervals[j, , drop = FALSE])
  }
  expect_null(result$details[[2L]]$mc)
})

test_that("cardioid density and fitting accommodate rounded unit products", {
  skip_if_not_installed("rotasym")
  u <- c(1, 1, 1) / sqrt(3)
  a <- c(1, -1, 0) / sqrt(2)
  b <- c(1, 1, -2) / sqrt(6)
  poles <- rbind(u, -u)
  expected <- rep(log(1.3 / (4 * pi)), 2L)
  expect_equal(as.numeric(d_sph_car(poles, u, .3, 2L, log = TRUE)), expected, tolerance = 1e-14)
  # Products rounded outside [-1, 1] whatever the summation order of the matrix product.
  outside <- (1 + 8 * .Machine$double.eps) * poles
  expect_true(all(abs(outside %*% u) > 1))
  expect_equal(as.numeric(d_sph_car(outside, u, .3, 2L, log = TRUE)), expected, tolerance = 1e-14)
  x <- rbind(u, .8 * u + .6 * a, .8 * u - .6 * a, .8 * u + .6 * b,
             .8 * u - .6 * b, .5 * u + sqrt(.75) * a, .5 * u - sqrt(.75) * a)
  # On this exactly symmetric sample L-BFGS-B can stop at rho = 1 with a nonzero code (52 on
  # x86_64): the objective stays finite and a nonzero code is reported, without requiring it.
  warnings <- character()
  fit <- withCallingHandlers(fit_cardioid_theta(x, 2L, null = list(type = "composite")),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(is.finite(fit$ll))
  expect_length(warnings, as.integer(fit$opt$convergence != 0L))
  expect_true(all(startsWith(warnings, sprintf("Observed cardioid fit: optim convergence code %d",
                                               fit$opt$convergence))))
  x[7L, ] <- .59 * u - sqrt(1 - .59^2) * a
  expect_no_warning(fit <- fit_cardioid_theta(x, 2L, null = list(type = "composite")))
  expect_true(is.finite(fit$ll))
})

test_that("C++ probability clipping preserves NaN like the R backend", {
  x <- matrix(c(-1, 0, 1), nrow = 1L)
  for (coefficients in list(c(1, NaN), c(1, 10))) {
    r <- with_distance_profile_backend("r",
      small_circle_projection_cdf_legendre_matrix(x, 1, coefficients))
    cpp <- cpp_dp_projection_cdf_legendre_matrix(x, 1, coefficients, TRUE)
    expect_identical(cpp, r)
  }
})

test_that("logsumexp preserves its finite arithmetic and handles extended real inputs", {
  x <- matrix(c(-1000, -10, 0, 10, 700, 1000), nrow = 2L)
  y <- c(1, -5)
  m <- pmax(x, y)
  expect_identical(rotational_logsumexp2(x, y), m + log(exp(x - m) + exp(y - m)))
  a <- c(Inf, Inf, -Inf, -Inf, Inf, -Inf, Inf)
  b <- c(1, -Inf, -Inf, 1, Inf, NaN, NA_real_)
  expected <- c(Inf, Inf, -Inf, 1, Inf, NaN, NA_real_)
  expect_identical(rotational_logsumexp2(a, b), expected)
  expect_identical(rotational_logsumexp2(b, a), expected)
})
