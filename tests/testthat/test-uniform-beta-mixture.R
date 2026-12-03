test_that("rotational uniform-beta-mixture coefficients and special profiles are correct", {
  theta <- uniform_beta_mixture_normalize_theta(list(
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 10,
    beta = 3
  ))
  coeffs <- uniform_beta_mixture_legendre_coefficients(theta, l_max = 40L, quad_n = 1000L)
  expect_lt(coeffs$a0_error, 1e-10)

  t_grid <- seq(0, pi, length.out = 31)
  profile_mu <- distance_profile_uniform_beta_mixture(
    omega = theta$mu,
    t_values = t_grid,
    mu = theta$mu,
    weight_uniform = theta$weight_uniform,
    alpha = theta$alpha,
    beta = theta$beta,
    distance_type = "geodesic",
    method = "legendre",
    l_max = 120L,
    quad_n = 500L
  )
  profile_minus_mu <- distance_profile_uniform_beta_mixture(
    omega = -theta$mu,
    t_values = t_grid,
    mu = theta$mu,
    weight_uniform = theta$weight_uniform,
    alpha = theta$alpha,
    beta = theta$beta,
    distance_type = "geodesic",
    method = "legendre",
    l_max = 120L,
    quad_n = 500L
  )
  thresholds <- cos(t_grid)
  expect_equal(
    profile_mu,
    1 - uniform_beta_mixture_cdf_y(
      y = (thresholds + 1) / 2,
      weight_uniform = theta$weight_uniform,
      alpha = theta$alpha,
      beta = theta$beta
    ),
    tolerance = 1e-9
  )
  expect_equal(
    profile_minus_mu,
    uniform_beta_mixture_cdf_y(
      y = (1 - thresholds) / 2,
      weight_uniform = theta$weight_uniform,
      alpha = theta$alpha,
      beta = theta$beta
    ),
    tolerance = 1e-9
  )
  expect_equal(profile_mu[[1L]], 0, tolerance = 1e-12)
  expect_equal(profile_mu[[length(profile_mu)]], 1, tolerance = 1e-12)
  expect_true(all(diff(profile_mu) >= -1e-10))
  expect_true(all(profile_mu >= -1e-12 & profile_mu <= 1 + 1e-12))
})


test_that("rotational uniform-beta-mixture sampler and weighted MLE behave coherently", {
  set.seed(20260602)
  theta <- uniform_beta_mixture_normalize_theta(list(
    mu = jp_normalize_unit_vector(c(0.2, -0.35, 0.915), arg_name = "mu", min_length = 3L),
    weight_uniform = 0.25,
    alpha = 10,
    beta = 3
  ))
  x <- r_sph_uniform_beta_mixture(
    n = 180,
    mu = theta$mu,
    weight_uniform = theta$weight_uniform,
    alpha = theta$alpha,
    beta = theta$beta
  )
  expect_lt(max(abs(sqrt(rowSums(x^2)) - 1)), 1e-8)

  weights <- rep(c(1, 2, 3), length.out = nrow(x))
  fit_weighted <- uniform_beta_mixture_mle_s2_weighted(
    x = x,
    weights = weights,
    control = list(uniform_beta_mixture_optim_control = list(maxit = 250L, reltol = 1e-9))
  )
  x_rep <- x[rep(seq_len(nrow(x)), times = weights), , drop = FALSE]
  fit_rep <- uniform_beta_mixture_mle_s2_weighted(
    x = x_rep,
    control = list(
      uniform_beta_mixture_start_theta = fit_weighted,
      uniform_beta_mixture_optim_control = list(maxit = 250L, reltol = 1e-9)
    )
  )

  expect_true(sum(fit_weighted$mu * fit_rep$mu) > 0.95)
  expect_equal(fit_weighted$weight_uniform, fit_rep$weight_uniform, tolerance = 0.08)
  expect_equal(fit_weighted$alpha, fit_rep$alpha, tolerance = 2.0)
  expect_equal(fit_weighted$beta, fit_rep$beta, tolerance = 1.0)

  y <- (as.numeric(x %*% theta$mu) + 1) / 2
  ecdf_y <- stats::ecdf(y)
  grid <- seq(0.05, 0.95, length.out = 41)
  fitted_cdf <- uniform_beta_mixture_cdf_y(
    y = grid,
    weight_uniform = theta$weight_uniform,
    alpha = theta$alpha,
    beta = theta$beta
  )
  expect_lt(max(abs(ecdf_y(grid) - fitted_cdf)), 0.12)
})


test_that("rotational uniform-beta-mixture density is numerically stable at y endpoints", {
  log_density <- uniform_beta_mixture_density_y(
    y = c(0, 1),
    weight_uniform = 0.2,
    alpha = 0.4,
    beta = 2.5,
    log = TRUE
  )

  expect_true(all(is.finite(log_density)))

  x <- rbind(c(0, 0, 1), c(0, 0, -1))
  log_s2 <- d_sph_uniform_beta_mixture_s2(
    x = x,
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 0.4,
    beta = 2.5,
    log = TRUE
  )

  expect_true(all(is.finite(log_s2)))
})


test_that("rotational uniform-beta-mixture bootstrap supports simple and composite nulls", {
  set.seed(202606031)
  theta <- list(
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 8,
    beta = 2
  )
  x <- r_sph_uniform_beta_mixture(
    n = 12,
    mu = theta$mu,
    weight_uniform = theta$weight_uniform,
    alpha = theta$alpha,
    beta = theta$beta
  )
  ks_grid <- list(
    omega_grid = generate_canonical_lattice(3, dim = 3),
    t_grid = seq(1e-8, pi - 1e-8, length.out = 3)
  )

  result_1 <- multiplier_bootstrap_uniform_beta_mixture(
    data = x,
    null = list(type = "simple", theta = theta),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 2,
    seed = 142,
    n_cores = 1
  )
  result_2 <- multiplier_bootstrap_uniform_beta_mixture(
    data = x,
    null = list(type = "simple", theta = theta),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 2,
    seed = 142,
    n_cores = 1
  )

  expect_equal(result_1$bootstrap$statistics$ks, result_2$bootstrap$statistics$ks, tolerance = 1e-12)
  expect_equal(result_1$bootstrap$statistics$cvm, result_2$bootstrap$statistics$cvm, tolerance = 1e-12)
  expect_true(result_1$inference$ks$p_value >= 0 && result_1$inference$ks$p_value <= 1)
  expect_true(result_1$inference$cvm$p_value >= 0 && result_1$inference$cvm$p_value <= 1)
  expect_true(isTRUE(result_1$diagnostics$weighted_mle))

  composite_result <- multiplier_bootstrap_uniform_beta_mixture(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 1,
    seed = 184,
    n_cores = 1,
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = TRUE
    ),
    control = list(
      uniform_beta_mixture_n_starts = 1L,
      uniform_beta_mixture_optim_control = list(maxit = 50L, reltol = 1e-7)
    )
  )

  expect_true(composite_result$inference$ks$p_value >= 0 && composite_result$inference$ks$p_value <= 1)
  expect_true(composite_result$inference$cvm$p_value >= 0 && composite_result$inference$cvm$p_value <= 1)
  expect_length(composite_result$bootstrap$theta_star, 1)
})

test_that("the uniform-beta FAST guard keeps its inclusive shape threshold", {
  x <- diag(3)
  spec <- make_uniform_beta_mixture_spec(distance_type = "geodesic")
  theta <- list(mu = c(0, 0, 1), weight_uniform = 0.2, alpha = 1, beta = 1.4)
  reason <- "uniform_beta_mixture_shape_nonregular"
  expect_identical(spec$fast_multiplier_fallback(x, theta, list()), reason)
  theta$alpha <- 1.125
  expect_null(spec$fast_multiplier_fallback(x, theta, list()))
  control <- list(uniform_beta_mixture_fast_shape_regular_eps = 0.125)
  expect_identical(spec$fast_multiplier_fallback(x, theta, control), reason)
})

test_that("uniform_beta_mixture fallback reestimated path is stable across n_cores", {
  x <- r_sph_uniform_beta_mixture(
    n = 12,
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 12,
    beta = 0.8
  )
  spec <- make_uniform_beta_mixture_spec(distance_type = "geodesic")
  theta_hat <- list(
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 12,
    beta = 0.8
  )
  ks_grid <- list(
    omega_grid = generate_canonical_lattice(4L, dim = 3),
    t_grid = c(0.4, 0.8)
  )

  result_1 <- multiplier_bootstrap_gof(
    data = x,
    spec = spec,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = ks_grid,
    B = 6L,
    seed = 1L,
    n_cores = 1L,
    bootstrap_method = "fast_multiplier",
    control = list(uniform_beta_mixture_fast_shape_regular_eps = 0),
    observed_theta_hat = theta_hat
  )

  result_2 <- multiplier_bootstrap_gof(
    data = x,
    spec = spec,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = ks_grid,
    B = 6L,
    seed = 1L,
    n_cores = 2L,
    bootstrap_method = "fast_multiplier",
    control = list(uniform_beta_mixture_fast_shape_regular_eps = 0),
    observed_theta_hat = theta_hat
  )

  expect_identical(result_1$diagnostics$effective_bootstrap_method, "reestimated")
  expect_identical(result_2$diagnostics$effective_bootstrap_method, "reestimated")
  expect_identical(result_1$diagnostics$fallback_reason, "uniform_beta_mixture_shape_nonregular")
  expect_identical(result_2$diagnostics$fallback_reason, "uniform_beta_mixture_shape_nonregular")
  expect_equal(result_1$observed$ks$statistic, result_2$observed$ks$statistic, tolerance = 1e-12)
  expect_equal(result_1$inference$ks$p_value, result_2$inference$ks$p_value, tolerance = 1e-12)
})

test_that("uniform-beta fallback shares the direct reestimated preparation and refits", {
  set.seed(583L)
  x <- r_sph_uniform_beta_mixture(25L, c(0, 0, 1), 0.2, 8, 0.65)
  theta <- list(mu = c(0, 0, 1), weight_uniform = 0.2, alpha = 8, beta = 0.65)
  constructs <- 0L
  construct <- uniform_beta_mixture_legendre_coefficients
  local_mocked_bindings(
    uniform_beta_mixture_legendre_coefficients = function(...) {
      constructs <<- constructs + 1L
      construct(...)
    },
    spec_fast_multiplier_prepare = function(...) stop("Unexpected FAST preparation"),
    .package = "gofmetric"
  )
  run <- function(method) {
    multiplier_bootstrap_gof(
      x, make_uniform_beta_mixture_spec("geodesic"), list(type = "composite"),
      B = 3L, seed = 11L, bootstrap_method = method, observed_theta_hat = theta,
      keep = list(observed_process = FALSE, observed_profiles = TRUE, bootstrap_thetas = TRUE),
      control = list(uniform_beta_mixture_quad_n = 100L)
    )
  }
  fallback <- suppressWarnings(run("fast_multiplier"))
  expect_identical(constructs, 4L)
  direct <- suppressWarnings(run("reestimated"))
  expect_identical(constructs, 8L)
  expect_identical(fallback$observed, direct$observed)
  expect_identical(fallback$bootstrap, direct$bootstrap)
  expect_identical(fallback$inference, direct$inference)
  expect_identical(fallback$diagnostics$bootstrap_method, "fast_multiplier")
  expect_identical(fallback$diagnostics$effective_bootstrap_method, "reestimated")
  expect_true(fallback$diagnostics$fallback_to_reestimated)
  expect_identical(fallback$diagnostics$fallback_reason, "uniform_beta_mixture_shape_nonregular")
  expect_true(fallback$diagnostics$reestimated_fuse_ks_cvm_effective)
})

test_that("uniform-beta keeps the best valid candidate, retries failed warm starts, warns and fails", {
  x <- rbind(c(.2, 1, .3), c(-.4, .1, 1), c(.8, .45, -.1), c(.3, .8, .7),
             c(-.2, .7, .9), c(.9, -.2, .8), c(-.6, -.3, .8), c(.1, .8, .6))
  x <- x / sqrt(rowSums(x^2))
  weights <- seq_len(nrow(x))
  calls <- 0L
  converged_call <- 2L
  invalid <- FALSE
  # Each call reaches a lower objective than the previous one; only `converged_call` converges.
  local_mocked_bindings(optim = function(par, fn, method, control, ...) {
    calls <<- calls + 1L
    list(par = par, value = if (invalid) .Machine$double.xmax / 100 else -as.numeric(calls),
         convergence = if (calls == converged_call) 0L else 1L, counts = c(1L, 1L), message = NULL)
  }, .package = "stats")
  n_observed <- min(12L, length(uniform_beta_mixture_start_thetas_s2(x)))
  n_weighted <- min(12L, length(uniform_beta_mixture_start_thetas_s2(x, weights)))
  expect_gt(n_observed, converged_call)

  observed <- uniform_beta_mixture_mle_s2_weighted(x)
  expect_identical(calls, n_observed)
  expect_identical(observed$opt$value, -as.numeric(n_observed))
  expect_identical(observed$opt$convergence, 1L)

  calls <- 0L
  weighted <- uniform_beta_mixture_mle_s2_weighted(x, weights)
  expect_identical(weighted$opt$value, -as.numeric(n_weighted))
  expect_identical(weighted$opt$convergence, 1L)

  calls <- 0L
  converged_call <- 0L
  warm <- list(uniform_beta_mixture_start_theta = weighted, uniform_beta_mixture_warm_start_only = TRUE,
               uniform_beta_mixture_n_starts = 1L)
  n_fallback <- min(12L, length(uniform_beta_mixture_start_thetas_s2(
    x, weights, control = list(uniform_beta_mixture_start_theta = weighted))))
  refit <- uniform_beta_mixture_mle_s2_weighted(x, weights, control = warm)
  expect_identical(n_fallback, 12L)
  expect_identical(calls, 1L + n_fallback)
  expect_identical(refit$opt$value, -(1 + n_fallback))
  expect_identical(refit$opt$convergence, 1L)

  calls <- 0L
  expect_warning(
    fit_uniform_beta_mixture_theta(x, null = list(type = "composite")),
    "Observed uniform-beta fit: optim convergence code 1"
  )
  calls <- 0L
  converged_call <- n_observed
  expect_no_warning(fit_uniform_beta_mixture_theta(x, null = list(type = "composite")))

  invalid <- TRUE
  expect_error(uniform_beta_mixture_mle_s2_weighted(x), "failed for all starting values")
  calls <- 0L
  expect_error(uniform_beta_mixture_mle_s2_weighted(x, weights, control = warm),
               "failed for all starting values")
  expect_identical(calls, 1L + n_fallback)
})
