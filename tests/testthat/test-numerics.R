test_that("the Monte Carlo batch size must be a representable positive integer", {
  key <- "control$quadform_control$mc_batch_size"
  expect_identical(mvnormal_quadform_settings()$mc_batch_size, 1000000L)
  # gof_test() validates the control options
  x <- c(-2, -1, 0, 1, 2)
  control <- list(quadform_control = list(mc_batch_size = .5))
  expect_error(gof_test(cbind(x, x^2), "mvnormal", control = control),
               paste0(key, " must be a single integer"), fixed = TRUE)
  for (value in c(1, 8, .Machine$integer.max)) {
    expect_identical(
      mvnormal_quadform_settings(list(quadform_control = list(mc_batch_size = value)))$mc_batch_size,
      as.integer(value))
  }
})

test_that("thresholds that no method resolves fall back to Monte Carlo", {
  local_mocked_bindings(mvnormal_quadform_one_auto = function(...) NA_real_)
  control <- list(quadform_control = list(mc_batch_size = 64L, mc_abs_error = .5))
  control <- mvnormal_quadform_with_label(control, "test profile")
  expect_message(p <- mvnormal_quadform_cdf(c(.5, 0, 3), c(.5, 1), control = control),
                 "Monte Carlo evaluation of 2 quadratic-form probabilities (test profile)",
                 fixed = TRUE)
  expect_identical(p[2L], 0)
  expect_true(p[1L] < p[3L])
  expect_true(all(p * 64L == round(p * 64L)))
})

test_that("cardioid density and fitting accommodate rounded unit products", {
  u <- c(1, 1, 1) / sqrt(3)
  a <- c(1, -1, 0) / sqrt(2)
  b <- c(1, 1, -2) / sqrt(6)
  poles <- rbind(u, -u)
  expected <- rep(log(1.3 / (4 * pi)), 2L)
  expect_equal(as.numeric(d_sph_car(poles, u, .3, 2L, log = TRUE)), expected,
               tolerance = 1e-14)
  # Products rounded outside [-1, 1] whatever the summation order of the matrix
  # product.
  outside <- (1 + 8 * .Machine$double.eps) * poles
  expect_true(all(abs(outside %*% u) > 1))
  expect_equal(as.numeric(d_sph_car(outside, u, .3, 2L, log = TRUE)), expected,
               tolerance = 1e-14)
  x <- rbind(u, .8 * u + .6 * a, .8 * u - .6 * a, .8 * u + .6 * b,
             .8 * u - .6 * b, .5 * u + sqrt(.75) * a, .5 * u - sqrt(.75) * a)
  # On this exactly symmetric sample L-BFGS-B can stop at rho = 1 with a
  # nonzero code (52 on
  # x86_64): the objective stays finite and a nonzero code is reported, without
  # requiring it.
  warnings <- character()
  fit <- withCallingHandlers(fit_cardioid_theta(
    x, 2L, null = list(type = "composite")),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(is.finite(fit$ll))
  expect_length(warnings, as.integer(fit$opt$convergence != 0L))
  expect_true(all(startsWith(warnings, sprintf(
    "Observed cardioid fit: optim convergence code %d", fit$opt$convergence))))
  x[7L, ] <- .59 * u - sqrt(1 - .59^2) * a
  expect_no_warning(fit <- fit_cardioid_theta(x, 2L,
                                              null = list(type = "composite")))
  expect_true(is.finite(fit$ll))
})

test_that("logsumexp preserves its finite arithmetic and handles extended real inputs", {
  x <- matrix(c(-1000, -10, 0, 10, 700, 1000), nrow = 2L)
  y <- c(1, -5)
  m <- pmax(x, y)
  expect_identical(
    rotational_logsumexp2(x, y), m + log(exp(x - m) + exp(y - m)))
  a <- c(Inf, Inf, -Inf, -Inf, Inf, -Inf, Inf)
  b <- c(1, -Inf, -Inf, 1, Inf, NaN, NA_real_)
  expected <- c(Inf, Inf, -Inf, 1, Inf, NaN, NA_real_)
  expect_identical(rotational_logsumexp2(a, b), expected)
  expect_identical(rotational_logsumexp2(b, a), expected)
})
