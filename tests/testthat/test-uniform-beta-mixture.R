test_that("rotational uniform-beta-mixture coefficients and special profiles are correct", {
  theta <- normalize_uniform_beta_mixture_theta(list(
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 10,
    beta = 3
  ))
  coeffs <- uniform_beta_mixture_legendre_coefs(theta, l_max = 40L, quad_n = 1000L)
  beta_part <- beta_mixture2_legendre_expectations_one_beta(
    theta$alpha, theta$beta, l_max = 40L, quad_n = 1000L)
  expect_lt(abs(beta_part[[1L]] - 1), 1e-10)
  expect_identical(coeffs[[1L]], 1)

  t_grid <- seq(0, pi, length.out = 31)
  profile_mu <- profile_uniform_beta_mixture(
    omega = theta$mu,
    t_values = t_grid,
    mu = theta$mu,
    weight_uniform = theta$weight_uniform,
    alpha = theta$alpha,
    beta = theta$beta,
    distance_type = "geodesic",
    l_max = 120L,
    quad_n = 500L
  )
  profile_minus_mu <- profile_uniform_beta_mixture(
    omega = -theta$mu,
    t_values = t_grid,
    mu = theta$mu,
    weight_uniform = theta$weight_uniform,
    alpha = theta$alpha,
    beta = theta$beta,
    distance_type = "geodesic",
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
  theta <- normalize_uniform_beta_mixture_theta(list(
    mu = jp_normalize_unit_vector(c(0.2, -0.35, 0.915), arg_name = "mu",
                                  min_length = 3L),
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
    control = list(optim = list(maxit = 250L,
                                                             reltol = 1e-9))
  )
  x_rep <- x[rep(seq_len(nrow(x)), times = weights), , drop = FALSE]
  fit_rep <- uniform_beta_mixture_mle_s2_weighted(
    x = x_rep,
    control = list(
      theta_start = fit_weighted,
      optim = list(maxit = 250L, reltol = 1e-9)
    )
  )

  expect_true(sum(fit_weighted$mu * fit_rep$mu) > 0.95)
  expect_equal(fit_weighted$weight_uniform, fit_rep$weight_uniform,
               tolerance = 0.08)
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

  result_1 <- gof_test(h0 = "uniform_beta_mixture", data = x,
                       null = list(type = "simple", theta = theta),
                       statistics = c("ks", "cvm"), B = 2,
                       seed = 142, n_cores = 1, bootstrap = "reestimated")
  result_2 <- gof_test(h0 = "uniform_beta_mixture", data = x,
                       null = list(type = "simple", theta = theta),
                       statistics = c("ks", "cvm"), B = 2,
                       seed = 142, n_cores = 1, bootstrap = "reestimated")

  expect_equal(
    result_1$bootstrap$statistics$ks,
    result_2$bootstrap$statistics$ks,
    tolerance = 1e-12
  )
  expect_equal(result_1$bootstrap$statistics$cvm,
               result_2$bootstrap$statistics$cvm, tolerance = 1e-12)
  expect_true(result_1$inference$ks$p_value >= 0 &&
              result_1$inference$ks$p_value <= 1)
  expect_true(result_1$inference$cvm$p_value >= 0 &&
              result_1$inference$cvm$p_value <= 1)

  composite_result <-
    gof_test(h0 = "uniform_beta_mixture", data = x, null = list(type = "composite"), statistics = c("ks",
    "cvm"), B = 1, seed = 184, n_cores = 1, keep = list(
      bootstrap_statistics = TRUE,
      bootstrap_thetas = TRUE
    ), control = list(optim_control = list(refit = list(optim = list(maxit = 50L,
    reltol = 1e-07)))), bootstrap = "reestimated")

  expect_true(composite_result$inference$ks$p_value >= 0 &&
              composite_result$inference$ks$p_value <= 1)
  expect_true(composite_result$inference$cvm$p_value >= 0 &&
              composite_result$inference$cvm$p_value <= 1)
  expect_length(composite_result$bootstrap$theta_star, 1)
})

test_that("the uniform-beta FAST guard keeps its inclusive shape threshold", {
  x <- diag(3)
  spec <- make_uniform_beta_mixture_spec(distance_type = "geodesic")
  theta <- list(
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 1,
    beta = 1.4
  )
  reason <- "uniform_beta_mixture_shape_nonregular"
  expect_identical(spec$fast_multiplier_fallback(x, theta, list()), reason)
  theta$alpha <- 1.125
  expect_null(spec$fast_multiplier_fallback(x, theta, list()))
})

test_that("uniform-beta chordal sample profiles match row-wise evaluation", {
  spec <- make_uniform_beta_mixture_spec("chordal")
  # Unit rows (common sphere): two poles of mu and two directions whose squares
  # sum exactly to 1.
  x <- rbind(c(0, 0, 1), c(0, 0, -1), c(0.6, 0, 0.8), c(0, 0.8, 0.6))
  distances <- spec$distance_matrix(x, x)
  control <- list(profile_l_max = 12L,
                  profile_quad_n = 16L)
  theta <- list(
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 4,
    beta = 1.8
  )
  refit <- utils::modifyList(theta, list(weight_uniform = 0.4, alpha = 2))

  scalar_rows <- function(data, distances, fit) {
    normalized <- spec$normalize_data(data, control)
    do.call(rbind, lapply(seq_len(nrow(data)), function(i) {
      omega <- spec$observation_at(normalized, i)
      spec$profile_eval(omega, distances[i, ], fit, control)
    }))
  }
  expected <- scalar_rows(x, distances, theta)
  expected_refit <- scalar_rows(x, distances, refit)

  evaluate <- function(data, distances, fit) {
    spec$sample_profile_matrix_eval(data, distances, fit, control)
  }
  expect_equal(evaluate(x, distances, theta), expected, tolerance = 1e-14)
  expect_equal(evaluate(x, distances, refit), expected_refit, tolerance = 1e-14)
})

test_that("uniform-beta pole profiles match the beta CDF for shapes below one", {
  mu <- c(0, 0, 1)
  radii <- c(0, .1, .7, pi - .001, pi)
  theta <- list(mu = mu, weight_uniform = .25, alpha = .10, beta = .15)
  spec <- make_uniform_beta_mixture_spec("geodesic")
  y <- (cos(radii) + 1) / 2
  axial <- .25 * (1 - y) + .75 * pbeta(y, .10, .15, lower.tail = FALSE)
  expect_equal(spec$profile_eval(mu, radii, theta, list(profile_quad_n = 100L)),
               axial, tolerance = 1e-14)
})
