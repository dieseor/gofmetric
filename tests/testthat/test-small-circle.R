# Profile of the small-circle spec at one center
profile_small_circle <- function(omega, t_values, theta, distance_type,
                                 control = list()) {
  make_small_circle_spec(distance_type)$profile_eval(omega, t_values, theta,
                                                     control)
}

test_that("Small Circle profile is exactly uniform at zero concentration", {
  control <- list(profile_l_max = 8L, profile_quad_n = 1L)

  mu <- c(0, 0, 1)
  omega <- c(1, 0, 0)
  t_grid <- seq(0, pi, length.out = 21)

  observed <- profile_small_circle(
    omega = omega,
    t_values = t_grid,
    theta = list(mu = mu, kappa = 0, nu = 0.4),
    distance_type = "geodesic", control = control
  )

  expect_equal(
    observed,
    (1 - cos(t_grid)) / 2,
    tolerance = 1e-12
  )
})

test_that("Small Circle profile at the opposite pole matches the axial CDF", {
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
  profile_minus_mu <- profile_small_circle(
    omega = -mu,
    t_values = t_grid,
    theta = list(mu = mu, kappa = 5, nu = 0.3),
    distance_type = "geodesic"
  )

  expect_equal(profile_minus_mu, axis_cdf(-z_threshold, kappa = 5, nu = 0.3),
               tolerance = 5e-8)
})

test_that("compiled Small Circle projection agrees with its R reference", {
  mu <- normalize_unit_vector(c(0.2, -0.3, 0.93), arg_name = "mu",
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
  control <- list(profile_l_max = 80L, profile_quad_n = 250L)
  # The compiled projection CDF against its R reference
  coeffs <- small_circle_legendre_coefs(kappa, nu, control)
  expect_equal(
    cpp_legendre_projection_cdf(dot_products, x %*% mu, coeffs),
    legendre_projection_cdf_r(dot_products, x %*% mu, coeffs),
    tolerance = 1e-12
  )
})

test_that("Small Circle supports both nulls and retains composite refits", {
  set.seed(20260601)
  mu <- c(0, 0, 1)
  x <- r_sph_small_circle(30, mu = mu, kappa = 8, nu = 0.4)

  control <- list(profile_l_max = 200L, profile_quad_n = 500L)
  simple <- gof_test(x, "small_circle", theta = list(mu = mu, kappa = 8, nu = 0.4),
                     B = 6L, seed = 42, control = control, bootstrap = "reestimated")
  control$optim_control <- list(observed = list(maxit = 200L, reltol = 1e-9))
  result_composite <- gof_test(x, "small_circle", B = 6L, seed = 24,
                               control = control, bootstrap = "reestimated",
                               keep = list(bootstrap_thetas = TRUE))
  p_values <- c(simple$inference$ks$p_value, result_composite$inference$cvm$p_value)
  expect_true(all(p_values >= 0 & p_values <= 1))
  expect_equal(length(result_composite$bootstrap$theta_star), 6)
  expect_true(all(vapply(result_composite$bootstrap$theta_star,
                         function(theta) theta$nu >= 0, logical(1))))
})
