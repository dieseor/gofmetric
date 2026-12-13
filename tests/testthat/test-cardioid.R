reference_cardioid_mle <- function(X, k, mu0, rho0, control) {
  objective <- function(par) {
    mu <- par[-1L] / sqrt(sum(par[-1L]^2))
    -sum(d_sph_car(X, mu, par[[1L]], k, log = TRUE))
  }
  fit <- optim(
    c(rho0, mu0),
    objective,
    method = "L-BFGS-B",
    lower = c(cardioid_rho_lower(k), rep(-Inf, length(mu0))),
    upper = c(1, rep(Inf, length(mu0))),
    control = control
  )
  list(rho = fit$par[[1L]], mu = fit$par[-1L] / sqrt(sum(fit$par[-1L]^2)),
       ll = -fit$value)
}

test_that("cardioid geodesic profile is the projected CDF, uniform at rho 0", {
  spec <- make_cardioid_spec(k = 2, distance_type = "geodesic")
  theta <- list(
    mu = c(0, 0, 1),
    rho = 0.35,
    k = 2
  )
  omega <- c(1, 0, 0)
  t_values <- c(0.2, 0.8, 1.4)

  expected <- 1 - p_proj_car_gamma(
    x = cos(t_values),
    rho = theta$rho,
    k = theta$k,
    p = 3,
    gamma_mu = sum(theta$mu * omega)
  )

  observed <- spec$profile_eval(omega, t_values, theta, control = list())
  expect_equal(
    observed,
    expected,
    tolerance = 1e-12
  )

  # rho = 0 recovers the S2 uniform geodesic profile
  spec <- make_cardioid_spec(k = 1, distance_type = "geodesic")
  theta <- list(
    mu = c(0, 0, 1),
    rho = 0,
    k = 1
  )
  omega <- c(1, 0, 0)
  t_values <- c(0.1, 0.7, 1.2, 2.5)

  observed <- spec$profile_eval(omega, t_values, theta, control = list())
  expected <- (1 - cos(t_values)) / 2

  expect_equal(
    observed,
    expected,
    tolerance = 1e-12
  )
})

test_that("cardioid projected CDF has analytical oblique Legendre cases", {
  mu <- c(1, 0, 0)
  gamma <- c(0.5, sqrt(3) / 2, 0)
  x <- seq(-1, 1, length.out = 101)
  rho <- 0.4
  dot <- sum(mu * gamma)
  expect_equal(p_proj_car_gamma(x, rho, 1L, 3L, dot),
               (x + 1) / 2 + rho * dot * (x^2 - 1) / 4, tolerance = 1e-13)
  expect_equal(p_proj_car_gamma(x, rho, 2L, 3L, dot),
               (x + 1) / 2 - rho * (3 * dot^2 - 1) / 2 * (x - x^3) / 4,
               tolerance = 1e-13)
  expect_equal(p_proj_car_gamma(x, 0, 3L, 3L, dot), (x + 1) / 2)
})

test_that("cardioid rho domain depends on the parity of k", {
  even_theta <- normalize_cardioid_theta(
    list(mu = c(0, 0, 1), rho = -0.4), k = 2L, ambient_dim = 3L
  )
  expect_equal(even_theta$rho, -0.4)

  expect_error(
    normalize_cardioid_theta(list(mu = c(0, 0, 1), rho = -0.4), k = 3L,
                             ambient_dim = 3L),
    "rho.*\\[0, 1\\]"
  )
})

test_that("weighted C2 MLE can select the negative rho branch", {
  set.seed(923)
  x <- r_sph_car(n = 500L, mu = c(0, 0, 1), rho = -0.6, k = 2)
  fit <- cardioid_mle_weighted(x, k = 2)

  expect_lt(fit$rho, 0)
})

test_that("odd-order cardioid sampler has the stated Gegenbauer moment", {
  set.seed(847)
  rho <- 0.4

  for (k in c(1L, 3L)) {
    x <- r_sph_car(n = 40000L, mu = c(0, 0, 1), rho = rho, k = k)
    z <- x[, 3L]
    qk <- drop(Gegen_polyn(theta = acos(z), k = k, p = 3)) /
      drop(Gegen_polyn(theta = 0, k = k, p = 3))

    expect_lt(abs(mean(qk) - rho / (2 * k + 1)), 0.012)
  }
})

test_that("cardioid profiles respect geodesic and chordal boundaries", {
  theta <- list(
    mu = c(0, 0, 1),
    rho = 0.25,
    k = 2
  )
  omega <- c(0, 1, 0)

  spec_geo <- make_cardioid_spec(k = 2, distance_type = "geodesic")
  geo_values <- spec_geo$profile_eval(omega, c(-0.1, 0, pi / 2, pi, pi + 0.1),
                                      theta, control = list())
  expect_equal(geo_values[[1]], 0, tolerance = 1e-12)
  expect_equal(geo_values[[2]], 0, tolerance = 1e-12)
  expect_equal(geo_values[[4]], 1, tolerance = 1e-12)
  expect_equal(geo_values[[5]], 1, tolerance = 1e-12)

  spec_chordal <- make_cardioid_spec(k = 2, distance_type = "chordal")
  chordal_values <- spec_chordal$profile_eval(omega,
                                              c(-0.1, 0, sqrt(2), 2, 2.1),
                                              theta, control = list())
  expect_equal(chordal_values[[1]], 0, tolerance = 1e-12)
  expect_equal(chordal_values[[2]], 0, tolerance = 1e-12)
  expect_equal(chordal_values[[4]], 1, tolerance = 1e-12)
  expect_equal(
    chordal_values[[5]],
    1,
    tolerance = 1e-12
  )
})

test_that("integer-weight cardioid MLE matches the replicated-sample MLE", {
  X <- normalize_s2_data(rbind(
    c(0.0, 0.0, 1.0),
    c(0.1, 0.0, 1.0),
    c(0.0, 0.1, 1.0),
    c(-0.1, 0.0, 1.0)
  ), common_radius = FALSE)
  weights <- c(2, 1, 3, 2)
  expanded_X <- X[rep(seq_len(nrow(X)), times = weights), , drop = FALSE]
  common_start <- list(mu = c(0, 0, 1), rho = 0.25, k = 1)

  fit_weighted <- cardioid_mle_weighted(
    X = X,
    k = 1,
    weights = weights,
    control = list(theta_start = common_start, optim = list(maxit = 1000))
  )
  fit_replicated <- reference_cardioid_mle(
    X = expanded_X,
    k = 1,
    mu0 = common_start$mu,
    rho0 = common_start$rho,
    control = list(maxit = 1000)
  )

  expect_equal(fit_weighted$rho, fit_replicated$rho, tolerance = 1e-6)
  expect_equal(fit_weighted$mu, fit_replicated$mu, tolerance = 1e-6)
  expect_equal(fit_weighted$ll / nrow(X), fit_replicated$ll / nrow(expanded_X),
               tolerance = 1e-6)
})

test_that("simple cardioid nulls use the external order", {
  set.seed(814)
  x <- r_sph_car(12L, mu = c(0, 0, 1), rho = 0.35, k = 2L)
  run <- function(theta) gof_test(
    h0 = "cardioid", data = x, k = 2L,
    null = list(type = "simple", theta = theta), B = 5L, seed = 93L,
    keep = list(bootstrap_statistics = TRUE, bootstrap_thetas = FALSE),
    bootstrap = "reestimated")
  theta <- list(
    mu = c(0, 0, 1),
    rho = 0.35
  )
  simple <- run(theta)
  redundant <- run(c(theta, list(k = 2)))
  expect_true(is.finite(simple$inference$ks$p_value))
  expect_identical(simple$observed, redundant$observed)
  expect_identical(simple$bootstrap, redundant$bootstrap)
  expect_identical(simple$inference, redundant$inference)
  expect_error(run(c(theta, list(k = 3L))),
               "theta\\$k.*inconsistent.*argument k")
})

test_that("cardioid starting values respect the external order", {
  x <- normalize_s2_data(rbind(c(0, 0, 1), c(0.1, 0, 1), c(0, 0.1, 1)),
                         common_radius = FALSE)
  start <- list(mu = c(0, 0, 1), rho = 0.25)
  fit <- cardioid_mle_weighted(x, k = 1L, control = list(theta_start = start))
  expect_identical(fit, cardioid_mle_weighted(
    x, k = 1L, control = list(theta_start = c(start, list(k = 1)))))
  bad <- c(start, list(k = 2L))
  expect_error(cardioid_mle_weighted(x, k = 1L,
                                    control = list(theta_start = bad)),
               "theta\\$k.*inconsistent")
  spec <- make_cardioid_spec(k = 1L, distance_type = "geodesic")
  expect_identical(
    spec$fit_theta(x, null = list(type = "composite"),
                   control = list(theta_start = start)),
    fit)
  expect_error(
    spec$fit_theta(x, null = list(type = "composite"),
                   control = list(theta_start = bad)),
    "theta\\$k.*inconsistent")
})

test_that("cardioid rho one uses the fast branch", {
  x_card <- r_sph_car(12, mu = c(0, 0, 1), rho = 0.4, k = 2)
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
    keep = list(observed_profiles = FALSE, bootstrap_statistics = TRUE,
                bootstrap_thetas = FALSE),
    control = list(derivative_mc_size = 500L, derivative_mc_seed = 51L)
  )
  expect_identical(result$bootstrap$used, "fast")
  expect_false(result$bootstrap$fallback)
  expect_true(is.na(result$bootstrap$fallback_reason))
  expect_length(result$bootstrap$statistics$ks, 3L)
  expect_true(all(is.finite(result$bootstrap$statistics$ks)))
})

test_that("the cardioid FAST guard keeps its inclusive absolute boundary", {
  x <- diag(3)
  spec <- make_cardioid_spec(k = 2, distance_type = "geodesic")
  theta <- list(
    mu = c(0, 0, 1),
    rho = -1e-8
  )
  reason <- "cardioid_rho_zero_nonidentification"
  expect_identical(spec$fast_multiplier_fallback(theta), reason)
  theta$rho <- 2e-8
  expect_null(spec$fast_multiplier_fallback(theta))
})

test_that("cardioid fast score matches finite differences of the log density", {
  set.seed(3)
  x <- rotasym::r_unif_sphere(25L, p = 3L)
  mu <- c(0.3, -0.5, 0.8) / sqrt(0.98)
  local_mocked_bindings(prep_fast_score_model = function(data, control,
                                                         score_matrix_fn, ...) {
    list(score = score_matrix_fn)
  })
  for (k in 1:6) {
    for (rho in if (k %% 2L == 0L) c(-0.45, 0.45) else 0.45) {
      spec <- make_cardioid_spec(k, distance_type = "geodesic")
      prep <- spec$fast_multiplier_prepare(x, list(mu = mu, rho = rho, k = k),
                                           list())
      # Tangent coordinates of mu and rho
      par0 <- c(0, 0, rho)
      # mu moves along the tangent basis and is projected back to the sphere
      basis <- orthonormal_complement(mu)
      loglik <- function(par) {
        u <- mu + drop(basis %*% par[1:2])
        d_sph_car(x, u / sqrt(sum(u^2)), par[[3L]], k, log = TRUE)
      }
      h <- 1e-6
      numeric_score <- sapply(1:3, function(j) {
        e <- replace(numeric(3L), j, h)
        (loglik(par0 + e) - loglik(par0 - e)) / (2 * h)
      })
      expect_equal(unname(prep$score(x)), numeric_score,
                   tolerance = 1e-7)
    }
  }
})

test_that("the cardioid fast bootstrap supports orders above four", {
  for (k in 5:6) {
    set.seed(k)
    x <- r_sph_car(40L, mu = c(0, 0, 1), rho = 0.6, k = k)
    result <- gof_test(x, "cardioid", k = k, B = 3L, seed = 1L,
                       control = list(derivative_mc_size = 500L))
    expect_identical(result$bootstrap$used, "fast")
    expect_true(all(is.finite(unlist(result$bootstrap$statistics))))
  }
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
  expect_equal(as.numeric(d_sph_car(outside, u, .3, 2L, log = TRUE)),
               expected,
               tolerance = 1e-14)
  x <- rbind(u, .8 * u + .6 * a, .8 * u - .6 * a, .8 * u + .6 * b,
             .8 * u - .6 * b, .5 * u + sqrt(.75) * a, .5 * u - sqrt(.75) * a)
  # On this exactly symmetric sample L-BFGS-B can stop at rho = 1 with a
  # nonzero code (52 on
  # x86_64): the objective stays finite and a nonzero code is reported, without
  # requiring it.
  warnings <- capture_warnings(
    fit <- fit_cardioid_theta(x, 2L, null = list(type = "composite")))
  expect_true(is.finite(fit$ll))
  expect_length(warnings, as.integer(fit$opt$convergence != 0L))
  expect_true(all(startsWith(warnings, sprintf(
    "Observed cardioid fit: optim convergence code %d", fit$opt$convergence))))
  x[7L, ] <- .59 * u - sqrt(1 - .59^2) * a
  expect_no_warning(fit <- fit_cardioid_theta(x, 2L,
                                              null = list(type = "composite")))
  expect_true(is.finite(fit$ll))
})
