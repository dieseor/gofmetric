reference_cardioid_mle <- function(X, k, mu0, rho0, control) {
  bounds <- cardioid_rho_bounds(k)
  objective <- function(par) {
    mu <- par[-1L] / sqrt(sum(par[-1L]^2))
    -sum(d_sph_car(X, mu, par[[1L]], k, log = TRUE))
  }
  fit <- optim(
    c(rho0, mu0),
    objective,
    method = "L-BFGS-B",
    lower = c(bounds[["lower"]], rep(-Inf, length(mu0))),
    upper = c(bounds[["upper"]], rep(Inf, length(mu0))),
    control = control
  )
  list(rho = fit$par[[1L]], mu = fit$par[-1L] / sqrt(sum(fit$par[-1L]^2)),
       ll = -fit$value)
}

test_that("cardioid geodesic profile matches projected CDF complement", {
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
    mu = theta$mu,
    gamma = omega
  )

  observed <- spec$profile_eval(omega, t_values, theta, control = list())
  expect_equal(
    observed,
    expected,
    tolerance = 1e-12
  )
})

test_that("cardioid rho zero recovers the S2 uniform geodesic profile", {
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

test_that("cardioid rho domain depends on the parity of k", {
  even_theta <- normalize_cardioid_theta(
    list(mu = c(0, 0, 1), rho = -0.4, k = 2)
  )
  expect_equal(even_theta$rho, -0.4)

  expect_error(
    normalize_cardioid_theta(list(mu = c(0, 0, 1), rho = -0.4, k = 3)),
    "rho.*\\[0, 1\\]"
  )
})

test_that("weighted C2 MLE can select the negative rho branch", {
  set.seed(923)
  x <- r_sph_car(n = 500L, mu = c(0, 0, 1), rho = -0.6, k = 2)
  fit <- mle_sph_car_weighted(x, k = 2)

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

test_that("weighted cardioid MLE matches the unweighted MLE for equal weights", {
  X <- normalize_cardioid_data(rbind(
    c(0.0, 0.1, 1.0),
    c(0.1, 0.0, 1.0),
    c(-0.1, 0.05, 1.0),
    c(0.05, -0.1, 1.0)
  ))

  common_start <- list(mu = c(0, 0, 1), rho = 0.2, k = 1)
  fit_weighted <- mle_sph_car_weighted(
    X = X,
    k = 1,
    weights = rep(1, nrow(X)),
    theta_start = common_start,
    control = list(optim = list(maxit = 1000))
  )
  fit_unweighted <- reference_cardioid_mle(
    X = X,
    k = 1,
    mu0 = common_start$mu,
    rho0 = common_start$rho,
    control = list(maxit = 1000)
  )

  expect_equal(fit_weighted$rho, fit_unweighted$rho, tolerance = 1e-6)
  expect_equal(fit_weighted$mu, fit_unweighted$mu, tolerance = 1e-6)
  expect_equal(fit_weighted$ll, fit_unweighted$ll, tolerance = 1e-6)
})

test_that("integer-weight cardioid MLE matches the replicated-sample MLE", {
  X <- normalize_cardioid_data(rbind(
    c(0.0, 0.0, 1.0),
    c(0.1, 0.0, 1.0),
    c(0.0, 0.1, 1.0),
    c(-0.1, 0.0, 1.0)
  ))
  weights <- c(2, 1, 3, 2)
  expanded_X <- X[rep(seq_len(nrow(X)), times = weights), , drop = FALSE]
  common_start <- list(mu = c(0, 0, 1), rho = 0.25, k = 1)

  fit_weighted <- mle_sph_car_weighted(
    X = X,
    k = 1,
    weights = weights,
    theta_start = common_start,
    control = list(optim = list(maxit = 1000))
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

test_that("cardioid composite bootstrap stores varying theta stars", {
  set.seed(321)
  X <- r_sph_car(
    n = 18,
    mu = c(0, 0, 1),
    rho = 0.45,
    k = 2
  )

  result <- multiplier_bootstrap_gof(
    data = X,
    spec = make_cardioid_spec(k = 2, distance_type = "geodesic"),
    null = list(type = "composite"),
    statistics = "cvm",
    B = 8,
    seed = 99,
    n_cores = 1,
    keep = list(
      bootstrap_statistics = TRUE,
      bootstrap_thetas = TRUE
    ),
    control = list(optim = list(maxit = 1000))
  )

  theta_star <- result$bootstrap$theta_star
  rho_star <- vapply(theta_star, `[[`, numeric(1), "rho")
  mu_star_1 <- vapply(theta_star, function(theta) theta$mu[[1]], numeric(1))

  expect_length(theta_star, 8)
  expect_true(diff(range(rho_star)) > 0)
  expect_true(diff(range(mu_star_1)) > 0)
})


test_that("joint fast KS and CvM use the shared fused C++ path", {
  set.seed(813)
  X <- r_sph_car(n = 12L, mu = c(0, 0, 1), rho = 0.35, k = 2L)

  calls <- 0L
  fused <- fast_sample_ks_cvm_stats_cpp
  local_mocked_bindings(fast_sample_ks_cvm_stats_cpp = function(...) {
    calls <<- calls + 1L
    fused(...)
  }, .package = "gofmetric")

  multiplier_bootstrap_gof(
    data = X,
    spec = make_cardioid_spec(k = 2L, distance_type = "geodesic"),
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 3L,
    seed = 92L,
    n_cores = 1L,
    bootstrap_method = "fast_multiplier",
    keep = list(bootstrap_statistics = TRUE,
                bootstrap_thetas = FALSE),
    control = list(derivative_mc_size = 50L)
  )

  expect_gt(calls, 0L)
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
  x <- normalize_cardioid_data(rbind(c(0, 0, 1), c(0.1, 0, 1), c(0, 0.1, 1)))
  start <- list(mu = c(0, 0, 1), rho = 0.25)
  fit <- mle_sph_car_weighted(x, k = 1L, theta_start = start)
  expect_identical(
    fit, mle_sph_car_weighted(x, k = 1L, theta_start = c(start, list(k = 1))))
  bad <- c(start, list(k = 2L))
  expect_error(mle_sph_car_weighted(x, k = 1L, theta_start = bad),
               "theta\\$k.*inconsistent")
  spec <- make_cardioid_spec(k = 1L)
  expect_identical(
    spec$fit_theta(x, null = list(type = "composite"),
                   control = list(theta_start = start)),
    fit)
  expect_error(
    spec$fit_theta(x, null = list(type = "composite"),
                   control = list(theta_start = bad)),
    "theta\\$k.*inconsistent")
  expect_error(spec$fit_theta(x, null = list(type = "composite"),
                              control = list(theta_start = bad)),
               "theta\\$k.*inconsistent")
})

test_that("cardioid wrapper validates k without truncating it", {
  set.seed(1)
  x <- r_sph_car(6L, mu = c(0, 0, 1), rho = 0.25, k = 2L)
  run <- function(k) gof_test(
    h0 = "cardioid", data = x, k = k,
    null = list(type = "simple", theta = list(mu = c(0, 0, 1), rho = 0.25)),
    statistics = "ks", B = 1L, seed = 1L, bootstrap = "reestimated")

  expect_no_error(run(2))
  expect_no_error(run(2L))
  expect_error(run(2.7),
               "k must be a single integer between 1 and 2147483647.",
               fixed = TRUE)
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
    ks_grid = list(
      omega_grid = sphere_lattice(3),
      t_grid = c(0.4, 0.8)
    ),
    B = 3,
    seed = 50,
    n_cores = 1,
    bootstrap_method = "fast_multiplier",
    keep = list(bootstrap_statistics = TRUE),
    control = list(derivative_mc_size = 500L, derivative_mc_seed = 51L)
  )
  expect_identical(
    result$diagnostics$effective_bootstrap_method,
    "fast_multiplier"
  )
  expect_false(isTRUE(result$diagnostics$fallback_to_reestimated))
  expect_true(is.na(result$diagnostics$fallback_reason))
  expect_length(result$bootstrap$statistics$ks, 3L)
  expect_true(all(is.finite(result$bootstrap$statistics$ks)))
})

test_that("the cardioid FAST guard keeps its inclusive absolute boundary", {
  x <- diag(3)
  spec <- make_cardioid_spec(k = 2)
  theta <- list(
    mu = c(0, 0, 1),
    rho = -1e-8
  )
  reason <- "cardioid_rho_zero_nonidentification"
  expect_identical(spec$fast_multiplier_fallback(x, theta, list()), reason)
  theta$rho <- 2e-8
  expect_null(spec$fast_multiplier_fallback(x, theta, list()))
})

test_that("cardioid rho near zero uses the recorded slow fallback", {
  x_card <- r_sph_car(12, mu = c(0, 0, 1), rho = 0.3, k = 2)
  spec_card <- make_cardioid_spec(k = 2, distance_type = "geodesic")
  fit <- spec_card$fit_theta
  spec_card$fit_theta <- function(data, weights, null, control) {
    if (is.null(weights)) {
      return(list(mu = c(0, 0, 1), rho = 0, k = 2))
    }
    fit(data, weights, null, control)
  }
  result <- multiplier_bootstrap_gof(
    data = x_card,
    spec = spec_card,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = list(
      omega_grid = sphere_lattice(3),
      t_grid = c(0.4, 0.8)
    ),
    B = 3,
    seed = 60,
    n_cores = 1,
    bootstrap_method = "fast_multiplier",
    keep = list(bootstrap_statistics = TRUE),
    control = list(derivative_mc_size = 500L, derivative_mc_seed = 61L)
  )
  expect_identical(
    result$diagnostics$effective_bootstrap_method,
    "reestimated"
  )
  expect_true(isTRUE(result$diagnostics$fallback_to_reestimated))
  expect_identical(
    result$diagnostics$fallback_reason,
    "cardioid_rho_zero_nonidentification"
  )
})

test_that("cardioid even-order negative rho uses the fast branch", {
  x_card <- r_sph_car(12, mu = c(0, 0, 1), rho = -0.3, k = 2)
  spec_card <- make_cardioid_spec(k = 2, distance_type = "geodesic")
  fit <- spec_card$fit_theta
  spec_card$fit_theta <- function(data, weights, null, control) {
    if (is.null(weights)) {
      return(list(mu = c(0, 0, 1), rho = -0.3, k = 2))
    }
    fit(data, weights, null, control)
  }
  result <- multiplier_bootstrap_gof(
    data = x_card,
    spec = spec_card,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = list(
      omega_grid = sphere_lattice(3),
      t_grid = c(0.4, 0.8)
    ),
    B = 3,
    seed = 62,
    n_cores = 1,
    bootstrap_method = "fast_multiplier",
    keep = list(bootstrap_statistics = TRUE),
    control = list(derivative_mc_size = 500L, derivative_mc_seed = 63L)
  )
  expect_identical(
    result$diagnostics$effective_bootstrap_method,
    "fast_multiplier"
  )
  expect_false(isTRUE(result$diagnostics$fallback_to_reestimated))
})

test_that("cardioid fast score matches finite differences of the log density", {
  set.seed(3)
  x <- rotasym::r_unif_sphere(25L, p = 3L)
  mu <- c(0.3, -0.5, 0.8) / sqrt(0.98)
  local_mocked_bindings(prep_fast_score_model = function(par0, score_matrix_fn, ...) {
    list(par0 = par0, score = score_matrix_fn)
  })
  for (k in 1:6) {
    for (rho in if (k %% 2L == 0L) c(-0.45, 0.45) else 0.45) {
      prep <- prep_cardioid_fast(NULL, x, list(mu = mu, rho = rho), k = k)
      chart <- sphere_chart(mu)
      loglik <- function(par) {
        d_sph_car(x, sphere_chart_map(chart, par[1:2])$mu, par[[3L]], k,
                  log = TRUE)
      }
      h <- 1e-6
      numeric_score <- sapply(1:3, function(j) {
        e <- replace(numeric(3L), j, h)
        (loglik(prep$par0 + e) - loglik(prep$par0 - e)) / (2 * h)
      })
      expect_equal(unname(prep$score(x, prep$par0)), numeric_score,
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

test_that("cardioid data must lie on S^2", {
  set.seed(4)
  for (p in c(2L, 4L)) {
    x <- rotasym::r_unif_sphere(10L, p = p)
    mu <- c(1, rep(0, p - 1L))
    for (bootstrap in c("fast", "reestimated")) {
      expect_error(gof_test(x, "cardioid", k = 2L, B = 2L, bootstrap = bootstrap),
                   "S^2 sample with three columns", fixed = TRUE)
    }
    expect_error(gof_test(x, "cardioid", k = 2L, B = 2L,
                          theta = list(mu = mu, rho = 0.3)),
                 "S^2 sample with three columns", fixed = TRUE)
  }
})
