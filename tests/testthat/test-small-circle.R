# Profile of the small-circle spec at one center
profile_small_circle <- function(omega, t_values, theta, distance_type,
                                 control = list()) {
  make_small_circle_spec(distance_type)$profile_eval(omega, t_values, theta,
                                                     control)
}

test_that("Small Circle coefficients and profile recover the uniform case", {
  coeffs <- small_circle_legendre_coefs(kappa = 0, nu = 0.3,
                                        list(profile_l_max = 8L))
  expect_equal(coeffs[[1L]], 1, tolerance = 1e-14)
  expect_equal(coeffs[-1L], rep(0, 8), tolerance = 1e-14)

  mu <- c(0, 0, 1)
  omega <- c(1, 0, 0)
  t_grid <- seq(0, pi, length.out = 21)

  observed <- profile_small_circle(
    omega = omega,
    t_values = t_grid,
    theta = list(mu = mu, kappa = 0, nu = 0.4),
    distance_type = "geodesic"
  )

  expect_equal(
    observed,
    (1 - cos(t_grid)) / 2,
    tolerance = 1e-12
  )
})

test_that("Small Circle axial density is numerically normalized", {
  axial_integral <- integrate(
    f = function(z) exp(-12 * (z - 0.35)^2 - log(2) - small_circle_log_norm_constant(
      12, 0.35)),
    lower = -1,
    upper = 1,
    rel.tol = 1e-8,
    abs.tol = 1e-10
  )$value

  expect_equal(axial_integral, 1, tolerance = 1e-8)
})

test_that("Small Circle special cases omega = +/- mu match the axis CDF", {
  mu <- c(0, 0, 1)
  t_grid <- seq(0.15, pi - 0.15, length.out = 11)
  z_threshold <- cos(t_grid)
  # Closed-form CDF of the projection on the axis, independent of the Legendre
  # profile.
  axis_cdf <- function(z, kappa, nu) {
    r <- sqrt(kappa)
    (small_circle_erf(r * (z - nu)) + small_circle_erf(r * (1 + nu))) /
      (small_circle_erf(r * (1 - nu)) + small_circle_erf(r * (1 + nu)))
  }
  g_values <- axis_cdf(z_threshold, kappa = 5, nu = 0.3)

  profile_mu <- profile_small_circle(
    omega = mu,
    t_values = t_grid,
    theta = list(mu = mu, kappa = 5, nu = 0.3),
    distance_type = "geodesic"
  )
  profile_minus_mu <- profile_small_circle(
    omega = -mu,
    t_values = t_grid,
    theta = list(mu = mu, kappa = 5, nu = 0.3),
    distance_type = "geodesic"
  )

  expect_equal(profile_mu, 1 - g_values, tolerance = 5e-8)
  expect_equal(profile_minus_mu, axis_cdf(-z_threshold, kappa = 5, nu = 0.3),
               tolerance = 5e-8)
})

test_that("Small Circle profile is invariant to the order of t_values", {
  mu <- c(0, 0, 1)
  omega <- jp_normalize_unit_vector(c(0.3, -0.4, 0.85), arg_name = "omega",
                                    min_length = 3L)
  t_sorted <- seq(0.1, pi - 0.1, length.out = 17)
  permutation <- c(5, 1, 17, 3, 8, 2, 12, 6, 10, 14, 4, 11, 7, 15, 9, 13, 16)
  t_unsorted <- t_sorted[permutation]

  profile_sorted <- profile_small_circle(
    omega = omega,
    t_values = t_sorted,
    theta = list(mu = mu, kappa = 5, nu = 0.3),
    distance_type = "geodesic"
  )
  profile_unsorted <- profile_small_circle(
    omega = omega,
    t_values = t_unsorted,
    theta = list(mu = mu, kappa = 5, nu = 0.3),
    distance_type = "geodesic"
  )

  expect_equal(profile_unsorted, profile_sorted[permutation], tolerance = 1e-10)
})

test_that("Small Circle sample profiles match row-wise Legendre evaluation", {
  mu <- jp_normalize_unit_vector(c(0.2, -0.3, 0.93), arg_name = "mu",
                                 min_length = 3L)
  kappa <- 12
  nu <- 0.65
  set.seed(20260604)
  x <- r_sph_small_circle(
    n = 6,
    mu = mu,
    kappa = kappa,
    nu = nu
  )
  dot_products <- pmin(pmax(x %*% t(x), -1), 1)
  theta <- list(mu = mu, kappa = kappa, nu = nu)
  control <- list(profile_l_max = 80L, profile_quad_n = 250L)

  cvm_naive <- t(vapply(seq_len(nrow(x)), function(i) {
    profile_small_circle(
      omega = x[i, ],
      t_values = acos(dot_products[i, ]),
      theta = theta,
      distance_type = "geodesic",
      control = control
    )
  }, numeric(nrow(x))))
  cvm_fast <- make_small_circle_spec("geodesic")$sample_profile_matrix_eval(
    x, NULL, theta, control)
  expect_equal(
    cvm_fast,
    cvm_naive,
    tolerance = 1e-12
  )
  # The compiled projection CDF against its R reference
  coeffs <- small_circle_legendre_coefs(kappa, nu, control)
  expect_equal(
    cpp_legendre_projection_cdf(dot_products, x %*% mu, coeffs),
    legendre_projection_cdf_r(dot_products, x %*% mu, coeffs),
    tolerance = 1e-12
  )
})

test_that("Small Circle sampler returns unit vectors and MLE respects weighted replication", {
  set.seed(20260531)
  mu <- jp_normalize_unit_vector(c(0.2, -0.3, 0.93), arg_name = "mu",
                                 min_length = 3L)
  sample <- r_sph_small_circle(n = 160, mu = mu, kappa = 20, nu = 0.7)
  expect_equal(dim(sample), c(160, 3))
  expect_lt(
    max(abs(sqrt(rowSums(sample^2)) - 1)),
    1e-8
  )

  weights <- rep(c(1, 2, 3, 1), length.out = nrow(sample))
  fit_weighted <- small_circle_mle_s2_weighted(
    sample,
    weights = weights,
    control = list(optim = list(
      maxit = 200L, reltol = 1e-9))
  )
  sample_replicated <-
    sample[rep(seq_len(nrow(sample)), times = weights), , drop = FALSE]
  fit_replicated <- small_circle_mle_s2_weighted(
    sample_replicated,
    control = list(
      theta_start = fit_weighted,
      optim = list(maxit = 200L, reltol = 1e-9)
    )
  )

  expect_true(sum(fit_weighted$mu * fit_replicated$mu) > 0.98)
  expect_equal(fit_weighted$kappa, fit_replicated$kappa, tolerance = 0.5)
  expect_equal(fit_weighted$nu, fit_replicated$nu, tolerance = 0.03)
})

test_that("Small Circle bootstrap supports simple and composite nulls", {
  set.seed(20260601)
  mu <- c(0, 0, 1)
  x <- r_sph_small_circle(30, mu = mu, kappa = 8, nu = 0.4)

  result_simple <- gof_test(
    h0 = "small_circle", data = x,
    null = list(type = "simple", theta = list(mu = mu, kappa = 8, nu = 0.4)),
    statistics = c("ks", "cvm"), B = 6, seed = 42,
    n_cores = 1, distance_type = "geodesic",
    control = list(profile_l_max = 200L, profile_quad_n = 500L),
    bootstrap = "reestimated")

  result_composite <-
    gof_test(h0 = "small_circle", data = x, null = list(type = "composite"), statistics = c("ks",
    "cvm"), B = 6, seed = 24, n_cores = 1, distance_type = "geodesic", keep = list(
      bootstrap_statistics = TRUE,
      bootstrap_thetas = TRUE
    ), control = list(profile_l_max = 200L, profile_quad_n = 500L,
    optim_control = list(observed = list(maxit = 200L, reltol = 1e-09))), bootstrap = "reestimated")

  expect_equal(length(result_simple$bootstrap$statistics$ks), 6)
  expect_equal(length(result_simple$bootstrap$statistics$cvm), 6)
  expect_true(result_simple$inference$ks$p_value >= 0 &&
              result_simple$inference$ks$p_value <= 1)
  expect_true(result_composite$inference$cvm$p_value >= 0 &&
              result_composite$inference$cvm$p_value <= 1)
  expect_equal(length(result_composite$bootstrap$theta_star), 6)
  expect_true(all(vapply(result_composite$bootstrap$theta_star,
                         function(theta) theta$nu >= 0, logical(1))))
})
