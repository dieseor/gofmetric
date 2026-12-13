test_that("uniform-beta-mixture profiles agree with the axial CDF at both poles", {
  theta <- normalize_uniform_beta_mixture_theta(list(
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 10,
    beta = 3
  ))
  t_grid <- seq(0, pi, length.out = 31)
  spec <- make_uniform_beta_mixture_spec("geodesic")
  profile_mu <- spec$profile_eval(theta$mu, t_grid, theta)
  profile_minus_mu <- spec$profile_eval(-theta$mu, t_grid, theta)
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


test_that("uniform-beta-mixture weighted MLE agrees with replicated observations", {
  set.seed(20260602)
  theta <- normalize_uniform_beta_mixture_theta(list(
    mu = normalize_unit_vector(c(0.2, -0.35, 0.915), arg_name = "mu",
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

})

test_that("uniform-beta densities and pole profiles handle shapes below one", {
  log_density <- uniform_beta_mixture_log_density_y(
    y = c(0, 1),
    weight_uniform = 0.2,
    alpha = 0.4,
    beta = 2.5
  )

  expect_true(all(is.finite(log_density)))

  mu <- c(0, 0, 1)
  radii <- c(0, .1, .7, pi - .001, pi)
  theta <- list(mu = mu, weight_uniform = .25, alpha = .10, beta = .15)
  spec <- make_uniform_beta_mixture_spec("geodesic")
  y <- (cos(radii) + 1) / 2
  axial <- .25 * (1 - y) + .75 * pbeta(y, .10, .15, lower.tail = FALSE)
  expect_equal(spec$profile_eval(mu, radii, theta, list(profile_quad_n = 100L)),
               axial, tolerance = 1e-14)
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
  expect_identical(spec$fast_multiplier_fallback(theta), reason)
  theta$alpha <- 1.125
  expect_null(spec$fast_multiplier_fallback(theta))
})
