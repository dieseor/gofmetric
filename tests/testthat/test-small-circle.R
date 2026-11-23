test_that("Small Circle Legendre coefficients recover the uniform case", {
  coeffs <- small_circle_legendre_coefficients(kappa = 0, nu = 0.3, l_max = 8L)
  expect_equal(coeffs$coefficients[[1L]], 1, tolerance = 1e-14)
  expect_equal(coeffs$coefficients[-1L], rep(0, 8), tolerance = 1e-14)
})

test_that("Small Circle axial density is numerically normalized", {
  axial_integral <- integrate(
    f = function(z) small_circle_axis_density(z, kappa = 12, nu = 0.35),
    lower = -1,
    upper = 1,
    rel.tol = 1e-8,
    abs.tol = 1e-10
  )$value

  expect_equal(axial_integral, 1, tolerance = 1e-8)
})

test_that("Small Circle profile recovers the uniform S2 law", {
  mu <- c(0, 0, 1)
  omega <- c(1, 0, 0)
  t_grid <- seq(0, pi, length.out = 21)

  observed <- distance_profile_small_circle(
    omega = omega,
    t_values = t_grid,
    mu = mu,
    kappa = 0,
    nu = 0.4,
    distance_type = "geodesic"
  )

  expect_equal(observed, (1 - cos(t_grid)) / 2, tolerance = 1e-12)
})

test_that("Small Circle special cases omega = +/- mu match the axis CDF", {
  mu <- c(0, 0, 1)
  t_grid <- seq(0.15, pi - 0.15, length.out = 11)
  z_threshold <- cos(t_grid)
  g_values <- small_circle_axis_cdf(z_threshold, kappa = 5, nu = 0.3)

  profile_mu <- distance_profile_small_circle(
    omega = mu,
    t_values = t_grid,
    mu = mu,
    kappa = 5,
    nu = 0.3,
    distance_type = "geodesic"
  )
  profile_minus_mu <- distance_profile_small_circle(
    omega = -mu,
    t_values = t_grid,
    mu = mu,
    kappa = 5,
    nu = 0.3,
    distance_type = "geodesic"
  )

  expect_equal(profile_mu, 1 - g_values, tolerance = 5e-8)
  expect_equal(profile_minus_mu, small_circle_axis_cdf(-z_threshold, kappa = 5, nu = 0.3), tolerance = 5e-8)
})

test_that("Small Circle profile is invariant to the order of t_values", {
  mu <- c(0, 0, 1)
  omega <- jp_normalize_unit_vector(c(0.3, -0.4, 0.85), arg_name = "omega", min_length = 3L)
  t_sorted <- seq(0.1, pi - 0.1, length.out = 17)
  permutation <- c(5, 1, 17, 3, 8, 2, 12, 6, 10, 14, 4, 11, 7, 15, 9, 13, 16)
  t_unsorted <- t_sorted[permutation]

  profile_sorted <- distance_profile_small_circle(
    omega = omega,
    t_values = t_sorted,
    mu = mu,
    kappa = 5,
    nu = 0.3,
    distance_type = "geodesic"
  )
  profile_unsorted <- distance_profile_small_circle(
    omega = omega,
    t_values = t_unsorted,
    mu = mu,
    kappa = 5,
    nu = 0.3,
    distance_type = "geodesic"
  )

  expect_equal(profile_unsorted, profile_sorted[permutation], tolerance = 1e-10)
})

test_that("Small Circle grid and CvM helpers match naive row-wise evaluation", {
  mu <- jp_normalize_unit_vector(c(0.2, -0.3, 0.93), arg_name = "mu", min_length = 3L)
  kappa <- 12
  nu <- 0.65
  omega_grid <- rbind(
    mu,
    -mu,
    jp_normalize_unit_vector(c(0.35, 0.4, 0.846), arg_name = "omega", min_length = 3L)
  )
  t_grid <- seq(0.1, pi - 0.1, length.out = 11)
  x <- r_sph_small_circle(n = 6, mu = mu, kappa = kappa, nu = nu)
  dot_products <- pmin(pmax(x %*% t(x), -1), 1)

  for (method in c("legendre", "integral")) {
    grid_naive <- t(vapply(seq_len(nrow(omega_grid)), function(i) {
      distance_profile_small_circle(
        omega = omega_grid[i, ],
        t_values = t_grid,
        mu = mu,
        kappa = kappa,
        nu = nu,
        distance_type = "geodesic",
        method = method,
        l_max = 80L,
        quad_n = 250L,
        tol = 1e-10
      )
    }, numeric(length(t_grid))))
    grid_fast <- distance_profile_small_circle_grid(
      omega_grid = omega_grid,
      mu = mu,
      kappa = kappa,
      nu = nu,
      t_grid = t_grid,
      distance_type = "geodesic",
      method = method,
      l_max = 80L,
      quad_n = 250L,
      tol = 1e-10
    )
    expect_equal(grid_fast, grid_naive, tolerance = 1e-12)

    cvm_naive <- t(vapply(seq_len(nrow(x)), function(i) {
      distance_profile_small_circle(
        omega = x[i, ],
        t_values = acos(dot_products[i, ]),
        mu = mu,
        kappa = kappa,
        nu = nu,
        distance_type = "geodesic",
        method = method,
        l_max = 80L,
        quad_n = 250L,
        tol = 1e-10
      )
    }, numeric(nrow(x))))
    cvm_fast <- distance_profile_small_circle_cvm_grid(
      X = x,
      mu = mu,
      kappa = kappa,
      nu = nu,
      method = method,
      l_max = 80L,
      quad_n = 250L,
      tol = 1e-10
    )
    expect_equal(cvm_fast, cvm_naive, tolerance = 1e-12)
  }
})

test_that("Small Circle sampler returns unit vectors and MLE respects weighted replication", {
  set.seed(20260531)
  mu <- jp_normalize_unit_vector(c(0.2, -0.3, 0.93), arg_name = "mu", min_length = 3L)
  sample <- r_sph_small_circle(n = 160, mu = mu, kappa = 20, nu = 0.7)
  expect_equal(dim(sample), c(160, 3))
  expect_lt(max(abs(sqrt(rowSums(sample^2)) - 1)), 1e-8)

  weights <- rep(c(1, 2, 3, 1), length.out = nrow(sample))
  fit_weighted <- small_circle_mle_s2_weighted(
    sample,
    weights = weights,
    control = list(small_circle_optim_control = list(maxit = 200L, reltol = 1e-9))
  )
  sample_replicated <- sample[rep(seq_len(nrow(sample)), times = weights), , drop = FALSE]
  fit_replicated <- small_circle_mle_s2_weighted(
    sample_replicated,
    control = list(
      small_circle_mle_start_theta = fit_weighted,
      small_circle_optim_control = list(maxit = 200L, reltol = 1e-9)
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
  ks_grid <- list(
    omega_grid = generate_canonical_lattice(5, dim = 3),
    t_grid = seq(1e-8, pi - 1e-8, length.out = 5)
  )

  result_simple <- multiplier_bootstrap_small_circle(
    data = x,
    null = list(type = "simple", theta = list(mu = mu, kappa = 8, nu = 0.4)),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 6,
    seed = 42,
    n_cores = 1,
    distance_type = "geodesic",
    control = list(small_circle_L_max = 200L, small_circle_quad_n = 500L)
  )

  result_composite <- multiplier_bootstrap_small_circle(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 6,
    seed = 24,
    n_cores = 1,
    distance_type = "geodesic",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = TRUE
    ),
    control = list(
      small_circle_L_max = 200L,
      small_circle_quad_n = 500L,
      small_circle_optim_control = list(maxit = 200L, reltol = 1e-9)
    )
  )

  expect_equal(length(result_simple$bootstrap$statistics$ks), 6)
  expect_equal(length(result_simple$bootstrap$statistics$cvm), 6)
  expect_true(result_simple$inference$ks$p_value >= 0 && result_simple$inference$ks$p_value <= 1)
  expect_true(result_composite$inference$cvm$p_value >= 0 && result_composite$inference$cvm$p_value <= 1)
  expect_equal(length(result_composite$bootstrap$theta_star), 6)
  expect_true(all(vapply(result_composite$bootstrap$theta_star, function(theta) theta$nu >= 0, logical(1))))
})
