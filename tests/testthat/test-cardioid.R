reference_cardioid_mle <- function(X, k, mu0, rho0, control) {
  bounds <- cardioid_rho_bounds(k)
  objective <- function(par) {
    mu <- par[-1L] / sqrt(sum(par[-1L]^2))
    -sum(d_sph_car(X, mu, par[[1L]], k, log = TRUE))
  }
  fit <- optim(
    c(rho0, mu0), objective, method = "L-BFGS-B",
    lower = c(bounds[["lower"]], rep(-Inf, length(mu0))),
    upper = c(bounds[["upper"]], rep(Inf, length(mu0))),
    control = control
  )
  list(rho = fit$par[[1L]], mu = fit$par[-1L] / sqrt(sum(fit$par[-1L]^2)),
       ll = -fit$value)
}

test_that("cardioid wrapper validates k without truncating it", {
  set.seed(1)
  x <- r_sph_car(6L, mu = c(0, 0, 1), rho = 0.25, k = 2L)
  run <- function(k) multiplier_bootstrap_cardioid(
    x,
    k = k,
    null = list(type = "simple", theta = list(mu = c(0, 0, 1), rho = 0.25)),
    statistics = "ks",
    B = 1L,
    seed = 1L
  )

  expect_no_error(run(2))
  expect_no_error(run(2L))
  expect_no_error(run(2.0))
  expect_error(run(2.7), "`k` must be a positive integer")
})

test_that("cardioid geodesic profile matches projected CDF complement", {
  spec <- make_cardioid_spec(k = 2, distance_type = "geodesic")
  theta <- list(mu = c(0, 0, 1), rho = 0.35, k = 2)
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
  expect_equal(observed, expected, tolerance = 1e-12)
})

test_that("cardioid rho zero recovers the S2 uniform geodesic profile", {
  spec <- make_cardioid_spec(k = 1, distance_type = "geodesic")
  theta <- list(mu = c(0, 0, 1), rho = 0, k = 1)
  omega <- c(1, 0, 0)
  t_values <- c(0.1, 0.7, 1.2, 2.5)

  observed <- spec$profile_eval(omega, t_values, theta, control = list())
  expected <- (1 - cos(t_values)) / 2

  expect_equal(observed, expected, tolerance = 1e-12)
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
  theta <- list(mu = c(0, 0, 1), rho = 0.25, k = 2)
  omega <- c(0, 1, 0)

  spec_geo <- make_cardioid_spec(k = 2, distance_type = "geodesic")
  geo_values <- spec_geo$profile_eval(omega, c(-0.1, 0, pi / 2, pi, pi + 0.1), theta, control = list())
  expect_equal(geo_values[[1]], 0, tolerance = 1e-12)
  expect_equal(geo_values[[2]], 0, tolerance = 1e-12)
  expect_equal(geo_values[[4]], 1, tolerance = 1e-12)
  expect_equal(geo_values[[5]], 1, tolerance = 1e-12)

  spec_chordal <- make_cardioid_spec(k = 2, distance_type = "chordal")
  chordal_values <- spec_chordal$profile_eval(omega, c(-0.1, 0, sqrt(2), 2, 2.1), theta, control = list())
  expect_equal(chordal_values[[1]], 0, tolerance = 1e-12)
  expect_equal(chordal_values[[2]], 0, tolerance = 1e-12)
  expect_equal(chordal_values[[4]], 1, tolerance = 1e-12)
  expect_equal(chordal_values[[5]], 1, tolerance = 1e-12)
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
    control = list(cardioid_optim_control = list(maxit = 1000))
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
    control = list(cardioid_optim_control = list(maxit = 1000))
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
  expect_equal(fit_weighted$ll / nrow(X), fit_replicated$ll / nrow(expanded_X), tolerance = 1e-6)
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
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = TRUE
    ),
    control = list(
      cardioid_optim_control = list(maxit = 1000)
    )
  )

  theta_star <- result$bootstrap$theta_star
  rho_star <- vapply(theta_star, `[[`, numeric(1), "rho")
  mu_star_1 <- vapply(theta_star, function(theta) theta$mu[[1]], numeric(1))

  expect_length(theta_star, 8)
  expect_true(diff(range(rho_star)) > 0)
  expect_true(diff(range(mu_star_1)) > 0)
  expect_identical(result$diagnostics$engine, "multiplier_bootstrap_gof")
  expect_identical(result$diagnostics$method, "distance_profiles")
  expect_true(isTRUE(result$diagnostics$weighted_mle))
})

test_that("joint fast KS and CvM refuse an unshared dense evaluation", {
  set.seed(812)
  X <- r_sph_car(n = 12L, mu = c(0, 0, 1), rho = 0.35, k = 2L)

  expect_error(
    multiplier_bootstrap_gof(
      data = X,
      spec = make_cardioid_spec(k = 2L, distance_type = "geodesic"),
      null = list(type = "composite"),
      statistics = c("ks", "cvm"),
      ks_grid = make_sample_unique_distance_ks_grid(),
      B = 2L,
      seed = 91L,
      n_cores = 1L,
      bootstrap_method = "fast_multiplier",
      keep = list(
        observed_process = TRUE,
        bootstrap_statistics = TRUE,
        bootstrap_thetas = FALSE
      ),
      control = list(derivative_mc_size = 50L)
    ),
    "shared sample preparation and fused evaluation are not active",
    fixed = TRUE
  )
})

test_that("joint fast KS and CvM use the shared fused C++ path", {
  set.seed(813)
  X <- r_sph_car(n = 12L, mu = c(0, 0, 1), rho = 0.35, k = 2L)

  result <- multiplier_bootstrap_gof(
    data = X,
    spec = make_cardioid_spec(k = 2L, distance_type = "geodesic"),
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 3L,
    seed = 92L,
    n_cores = 1L,
    bootstrap_method = "fast_multiplier",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = FALSE
    ),
    control = list(
      derivative_mc_size = 50L,
      fast_multiplier_backend = "cpp",
      fast_multiplier_fuse_ks_cvm = TRUE
    )
  )

  expect_true(isTRUE(result$diagnostics$shared_sample_ks_cvm_cache))
  expect_true(isTRUE(result$diagnostics$fast_multiplier_fuse_ks_cvm_effective))
  expect_identical(result$diagnostics$fast_multiplier_backend_effective, "cpp")
  expect_identical(
    result$diagnostics$fast_cvm_mode,
    "sample_points_unique_distances_sorted_rows"
  )
})

test_that("simple cardioid nulls use the external order", {
  set.seed(814)
  x <- r_sph_car(12L, mu = c(0, 0, 1), rho = 0.35, k = 2L)
  run <- function(theta) multiplier_bootstrap_cardioid(
    x, k = 2L, null = list(type = "simple", theta = theta), B = 5L, seed = 93L,
    keep = list(observed_process = FALSE, bootstrap_statistics = TRUE, bootstrap_thetas = FALSE)
  )
  theta <- list(mu = c(0, 0, 1), rho = 0.35)
  simple <- run(theta)
  redundant <- run(c(theta, list(k = 2)))
  expect_true(is.finite(simple$inference$ks$p_value))
  expect_identical(simple$observed, redundant$observed)
  expect_identical(simple$bootstrap, redundant$bootstrap)
  expect_identical(simple$inference, redundant$inference)
  expect_error(run(c(theta, list(k = 3L))), "theta\\$k.*inconsistent.*argument `k`")
})

test_that("cardioid starting values respect the external order", {
  x <- normalize_cardioid_data(rbind(c(0, 0, 1), c(0.1, 0, 1), c(0, 0.1, 1)))
  start <- list(mu = c(0, 0, 1), rho = 0.25)
  fit <- mle_sph_car_weighted(x, k = 1L, theta_start = start)
  expect_identical(fit, mle_sph_car_weighted(x, k = 1L, theta_start = c(start, list(k = 1))))
  bad <- c(start, list(k = 2L))
  expect_error(mle_sph_car_weighted(x, k = 1L, theta_start = bad), "theta\\$k.*inconsistent")
  spec <- make_cardioid_spec(k = 1L)
  expect_identical(spec$fit_theta(x, null = list(type = "composite", theta_start = start)),
                   c(fit, list(weighted_mle = TRUE)))
  expect_error(spec$fit_theta(x, null = list(type = "composite", theta_start = bad)),
               "theta\\$k.*inconsistent")
  expect_error(spec$fit_theta(x, null = list(type = "composite"), control = list(theta_start = bad)),
               "theta\\$k.*inconsistent")
})

test_that("cardioid rho one uses the fast branch", {
  x_card <- r_sph_car(12, mu = c(0, 0, 1), rho = 0.4, k = 2)
  spec_card <- make_cardioid_spec(k = 2, distance_type = "geodesic", unknown_param = "both")
  result <- multiplier_bootstrap_gof(
    data = x_card,
    spec = spec_card,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = list(omega_grid = generate_canonical_lattice(3, dim = 3), t_grid = c(0.4, 0.8)),
    B = 3,
    seed = 50,
    n_cores = 1,
    bootstrap_method = "fast_multiplier",
    observed_theta_hat = list(mu = c(0, 0, 1), rho = 1, k = 2),
    keep = list(observed_process = FALSE, bootstrap_statistics = TRUE),
    control = list(derivative_mc_size = 500L, derivative_mc_seed = 51L)
  )
  expect_identical(result$diagnostics$bootstrap_method, "fast_multiplier")
  expect_identical(result$diagnostics$effective_bootstrap_method, "fast_multiplier")
  expect_false(isTRUE(result$diagnostics$fallback_to_reestimated))
  expect_true(is.na(result$diagnostics$fallback_reason))
  expect_length(result$bootstrap$statistics$ks, 3L)
  expect_true(all(is.finite(result$bootstrap$statistics$ks)))
})

test_that("cardioid rho near zero uses the recorded slow fallback", {
  x_card <- r_sph_car(12, mu = c(0, 0, 1), rho = 0.3, k = 2)
  spec_card <- make_cardioid_spec(k = 2, distance_type = "geodesic", unknown_param = "both")
  result <- multiplier_bootstrap_gof(
    data = x_card,
    spec = spec_card,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = list(omega_grid = generate_canonical_lattice(3, dim = 3), t_grid = c(0.4, 0.8)),
    B = 3,
    seed = 60,
    n_cores = 1,
    bootstrap_method = "fast_multiplier",
    observed_theta_hat = list(mu = c(0, 0, 1), rho = 0, k = 2),
    keep = list(observed_process = FALSE, bootstrap_statistics = TRUE),
    control = list(derivative_mc_size = 500L, derivative_mc_seed = 61L)
  )
  expect_identical(result$diagnostics$bootstrap_method, "fast_multiplier")
  expect_identical(result$diagnostics$effective_bootstrap_method, "reestimated")
  expect_true(isTRUE(result$diagnostics$fallback_to_reestimated))
  expect_identical(result$diagnostics$fallback_reason, "cardioid_rho_zero_nonidentification")
})

test_that("cardioid even-order negative rho uses the fast branch", {
  x_card <- r_sph_car(12, mu = c(0, 0, 1), rho = -0.3, k = 2)
  spec_card <- make_cardioid_spec(k = 2, distance_type = "geodesic", unknown_param = "both")
  result <- multiplier_bootstrap_gof(
    data = x_card,
    spec = spec_card,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = list(omega_grid = generate_canonical_lattice(3, dim = 3), t_grid = c(0.4, 0.8)),
    B = 3,
    seed = 62,
    n_cores = 1,
    bootstrap_method = "fast_multiplier",
    observed_theta_hat = list(mu = c(0, 0, 1), rho = -0.3, k = 2),
    keep = list(observed_process = FALSE, bootstrap_statistics = TRUE),
    control = list(derivative_mc_size = 500L, derivative_mc_seed = 63L)
  )
  expect_identical(result$diagnostics$effective_bootstrap_method, "fast_multiplier")
  expect_false(isTRUE(result$diagnostics$fallback_to_reestimated))
})

test_that("Gegenbauer polynomials satisfy trigonometric and Legendre identities", {
  theta <- c(0, pi, seq(0, pi, length.out = 101))
  k <- c(5L, 0L, 2L, 1L, 5L, 3L, 4L)
  expect_equal(Gegen_polyn(theta, k, 2L), cos(k %o% theta), tolerance = 1e-14)
  x <- cos(theta)
  legendre <- rbind(1, x, (3 * x^2 - 1) / 2, (5 * x^3 - 3 * x) / 2,
                    (35 * x^4 - 30 * x^2 + 3) / 8,
                    (63 * x^5 - 70 * x^3 + 15 * x) / 8)
  expect_equal(Gegen_polyn(theta, k, 3L), unname(legendre[k + 1L, ]), tolerance = 1e-13)
  for (p in c(3L, 4L, 8L, 20L)) {
    endpoint <- vapply(k, function(j) prod((p - 2) + seq_len(j) - 1) /
                         factorial(j), numeric(1))
    expect_equal(drop(Gegen_polyn(0, k, p)), endpoint, tolerance = 1e-13)
    expect_equal(drop(Gegen_polyn(pi, k, p)), (-1)^k * endpoint, tolerance = 1e-13)
  }
  interior <- theta[theta > 0 & theta < pi]
  expect_equal(Gegen_polyn(interior, 0:8, 4L),
               sin((1:9) %o% interior) / rep(sin(interior), each = 9L),
               tolerance = 1e-12)
})

test_that("Gegenbauer output dimensions retain scalar, matrix and array interfaces", {
  theta <- matrix(c(0, pi / 4, pi / 2, pi), 2L)
  for (p in c(2L, 3L, 8L)) {
    expect_identical(dim(Gegen_polyn(0, 0L, p)), c(1L, 1L))
    expect_identical(dim(Gegen_polyn(c(0, pi), c(2L, 0L, 2L), p)), c(3L, 2L))
    expected_dim <- if (p == 2L) c(1L, 2L, 2L) else c(2L, 2L)
    expect_identical(dim(Gegen_polyn(theta, 2L, p)), expected_dim)
    expected_dim <- if (p == 2L) c(3L, 2L, 2L) else c(3L, 4L)
    expect_identical(dim(Gegen_polyn(theta, c(2L, 0L, 2L), p)), expected_dim)
    array_theta <- array(as.numeric(theta), c(2L, 1L, 2L))
    expect_identical(dim(Gegen_polyn(array_theta, 1L, p)),
                     if (p == 2L) c(1L, 2L, 1L, 2L) else c(1L, 4L))
    named_theta <- theta
    dimnames(named_theta) <- list(c("a", "b"), c("c", "d"))
    expect_identical(dimnames(Gegen_polyn(named_theta, 1L, p)),
                     if (p == 2L) c(list(NULL), dimnames(named_theta)) else dimnames(named_theta))
  }
})

test_that("uniform projection CDF satisfies low dimensional analytical formulas", {
  x <- seq(-1, 1, length.out = 101)
  expected <- list(1 - acos(x) / pi, (x + 1) / 2,
                   0.5 + (asin(x) + x * sqrt(1 - x^2)) / pi,
                   0.5 + 3 * x / 4 - x^3 / 4)
  for (p in 2:5) {
    expect_equal(drop(p_proj_unif(x, p)), expected[[p - 1L]], tolerance = 1e-13)
  }
  for (p in c(2L, 3L, 6L, 30L)) {
    expect_equal(drop(p_proj_unif(c(-Inf, -2, -1, 0, 1, 2, Inf), p)),
                 c(0, 0, 0, 0.5, 1, 1, 1), tolerance = 1e-14)
    expect_equal(drop(p_proj_unif(x, p) + p_proj_unif(-x, p)), rep(1, length(x)))
    expect_identical(dim(p_proj_unif(numeric(), p)), c(0L, 1L))
    expect_identical(dim(p_proj_unif(matrix(x, ncol = 1L), p)), c(101L, 1L))
  }
  expect_error(p_proj_unif(0, 1), "p must be >= 2.", fixed = TRUE)
})

test_that("independent projection draws follow the symmetric beta law", {
  expect_identical(r_proj_unif(0L, 3L), numeric())
  expect_error(r_proj_unif(1L, 1L), "p must be >= 2.", fixed = TRUE)
  n <- 15000L
  for (p in c(2, 3, 4, 10, 50, 2.5)) {
    set.seed(715 + 2 * p)
    draws <- r_proj_unif(n, p)
    expect_length(draws, n)
    expect_true(all(is.finite(draws) & abs(draws) <= 1))
    cdf <- stats::pbeta((sort(draws) + 1) / 2, (p - 1) / 2, (p - 1) / 2)
    distance <- max(seq_len(n) / n - cdf, cdf - (seq_len(n) - 1) / n)
    # Dvoretzky-Kiefer-Wolfowitz bound with failure probability 1e-8 per case.
    expect_lt(distance, sqrt(log(2 / 1e-8) / (2 * n)))
    expect_lt(abs(mean(draws)), 7 / sqrt(n * p))
    second <- 1 / p
    fourth <- 3 / (p * (p + 2))
    expect_lt(abs(mean(draws^2) - second), 7 * sqrt((fourth - second^2) / n))
  }
})

test_that("cardioid projected CDF has analytical oblique Legendre cases", {
  mu <- c(1, 0, 0)
  gamma <- c(0.5, sqrt(3) / 2, 0)
  x <- seq(-1, 1, length.out = 101)
  rho <- 0.4
  dot <- sum(mu * gamma)
  expect_equal(p_proj_car_gamma(x, rho, 1L, 3L, mu, gamma),
               (x + 1) / 2 + rho * dot * (x^2 - 1) / 4, tolerance = 1e-13)
  expect_equal(p_proj_car_gamma(x, rho, 2L, 3L, mu, gamma),
               (x + 1) / 2 - rho * (3 * dot^2 - 1) / 2 * (x - x^3) / 4,
               tolerance = 1e-13)
  expect_equal(p_proj_car_gamma(x, 0, 3L, 3L, mu, gamma), (x + 1) / 2)
})
