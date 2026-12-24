test_that("cardioid profiles have analytical oblique Legendre cases", {
  gamma <- c(0.5, sqrt(3) / 2, 0)
  theta <- list(mu = c(1, 0, 0), rho = 0.4)
  dot <- sum(theta$mu * gamma)
  # CDF of the projection on gamma, at the thresholds x of increasing radii
  x <- seq(1, -1, length.out = 101)
  cdf <- list((x + 1) / 2 + theta$rho * dot * (x^2 - 1) / 4,
              (x + 1) / 2 - theta$rho * (3 * dot^2 - 1) / 2 * (x - x^3) / 4)
  for (k in 1:2) {
    profile <- make_cardioid_spec(k, "chordal")$profile(theta)
    expect_equal(profile(gamma, sqrt(2 * (1 - x))), 1 - cdf[[k]],
                 tolerance = 1e-13)
  }
})

test_that("cardioid rho domain depends on the parity of k", {
  even_theta <- normalize_cardioid_theta(
    list(mu = c(0, 0, 1), rho = -0.4), k = 2L
  )
  expect_equal(even_theta$rho, -0.4)

  expect_error(
    normalize_cardioid_theta(list(mu = c(0, 0, 1), rho = -0.4), k = 3L),
    "rho.*\\[0, 1\\]"
  )
})

test_that("weighted C2 MLE can select the negative rho branch", {
  set.seed(923)
  x <- sample_cardioid(n = 500L, mu = c(0, 0, 1), rho = -0.6, k = 2)
  fit <- fit_cardioid_theta(x, null = list(type = "composite"), k = 2)

  expect_lt(fit$rho, 0)
})

test_that("simple cardioid nulls use the external order", {
  set.seed(814)
  x <- sample_cardioid(12L, mu = c(0, 0, 1), rho = 0.35, k = 2L)
  run <- function(theta) gof_test(
    h0 = "cardioid", data = x, k = 2L,
    theta = theta, B = 5L, seed = 93L,
    keep = list(bootstrap_statistics = TRUE))
  theta <- list(
    mu = c(0, 0, 1),
    rho = 0.35
  )
  simple <- run(theta)
  redundant <- run(c(theta, list(k = 2)))
  expect_true(is.finite(simple$inference$ks$p_value))
  expect_identical(simple$observed, redundant$observed)
  expect_identical(simple$inference, redundant$inference)
  expect_error(run(c(theta, list(k = 3L))),
               "theta\\$k.*inconsistent.*argument k")
})

test_that("cardioid rho one uses the fast branch", {
  x_card <- sample_cardioid(12, mu = c(0, 0, 1), rho = 0.4, k = 2)
  spec_card <- make_cardioid_spec(k = 2, distance_type = "geodesic")
  fit <- spec_card$fit_theta
  spec_card$fit_theta <- function(data, weights, null, control) {
    if (is.null(weights)) {
      return(list(mu = c(0, 0, 1), rho = 1, k = 2))
    }
    fit(data, weights, null, control)
  }
  result <- multiplier_bootstrap_gof(
    data = x_card,
    spec = spec_card,
    null = list(type = "composite"),
    statistics = "ks",
    B = 3,
    alpha = 0.05,
    seed = 50,
    n_cores = 1,
    bootstrap_method = "fast",
    keep = list(observed_profiles = FALSE, bootstrap_statistics = TRUE),
    control = list(derivative_mc_size = 500L, derivative_mc_seed = 51L)
  )
  expect_identical(result$bootstrap$used, "fast")
  expect_true(all(is.finite(result$bootstrap$statistics$ks)))
})

test_that("cardioid fast score matches finite differences of the log density", {
  set.seed(3)
  x <- rotasym::r_unif_sphere(25L, p = 3L)
  mu <- c(0.3, -0.5, 0.8) / sqrt(0.98)
  basis <- orthonormal_complement(mu)
  local_mocked_bindings(prep_fast_score_model = function(data, control,
                                                         score_matrix_fn, ...) {
    list(score = score_matrix_fn)
  })
  for (k in c(1L, 2L, 6L)) {
    rho <- if (k == 2L) -0.45 else 0.45
    spec <- make_cardioid_spec(k, distance_type = "geodesic")
    prep <- spec$fast_multiplier_prepare(x, list(mu = mu, rho = rho, k = k), list())
    par0 <- c(0, 0, rho)
    loglik <- function(par) {
      u <- mu + drop(basis %*% par[1:2])
      cardioid_log_density(x, u / sqrt(sum(u^2)), par[[3L]], k)
    }
    h <- 1e-6
    numeric_score <- sapply(1:3, function(j) {
      e <- replace(numeric(3L), j, h)
      (loglik(par0 + e) - loglik(par0 - e)) / (2 * h)
    })
    expect_equal(unname(prep$score(x)), numeric_score, tolerance = 1e-7)
  }
})

test_that("the cardioid fast bootstrap supports orders above four", {
  set.seed(6)
  x <- sample_cardioid(40L, mu = c(0, 0, 1), rho = 0.6, k = 6L)
  result <- gof_test(x, "cardioid", k = 6L, B = 3L, seed = 1L,
                     control = list(derivative_mc_size = 500L))
  expect_identical(result$bootstrap$used, "fast")
  expect_true(all(is.finite(unlist(result$bootstrap$statistics))))
})

test_that("cardioid density and fitting accommodate rounded unit products", {
  u <- c(1, 1, 1) / sqrt(3)
  a <- c(1, -1, 0) / sqrt(2)
  b <- c(1, 1, -2) / sqrt(6)
  poles <- rbind(u, -u)
  expected <- rep(log(1.3 / (4 * pi)), 2L)
  expect_equal(as.numeric(cardioid_log_density(poles, u, .3, 2L)), expected,
               tolerance = 1e-14)
  # Products rounded outside [-1, 1] whatever the summation order of the matrix
  # product.
  outside <- (1 + 8 * .Machine$double.eps) * poles
  expect_true(all(abs(outside %*% u) > 1))
  expect_equal(as.numeric(cardioid_log_density(outside, u, .3, 2L)),
               expected,
               tolerance = 1e-14)
  x <- rbind(u, .8 * u + .6 * a, .8 * u - .6 * a, .8 * u + .6 * b,
             .8 * u - .6 * b, .5 * u + sqrt(.75) * a, .5 * u - sqrt(.75) * a)
  # L-BFGS-B can stop at rho = 1 with a nonzero code on this symmetric sample.
  fit <- suppressWarnings(fit_cardioid_theta(x, null = list(type = "composite"),
                                             k = 2L))
  expect_true(is.finite(fit$convergence))
  x[7L, ] <- .59 * u - sqrt(1 - .59^2) * a
  expect_no_warning(fit <- fit_cardioid_theta(x, null = list(type = "composite"),
                                              k = 2L))
  expect_true(is.finite(fit$convergence))
})
