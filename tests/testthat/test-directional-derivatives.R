det_unit <- function(x) x / sqrt(sum(x^2))

det_vmf_strict_F <- function(xi, omega, t, distance_type = "geodesic") {
  threshold <- if (identical(distance_type, "geodesic")) cos(t) else 1 - t^2 / 2
  if (threshold <= -1) return(1)
  if (threshold >= 1) return(0)
  stats::integrate(
    function(s) vmf_projected_density_canonical(
        s, vmf_projected_density_canonical_state(xi, omega))$density,
    lower = threshold,
    upper = 1,
    rel.tol = 1e-11,
    abs.tol = 1e-12,
    subdivisions = 2000L
  )$value
}

det_hvmf_strict_F <- function(xi, omega, t) {
  kappa <- sqrt(-hvmf_minkowski_inner_product(xi, xi))
  a <- hvmf_minkowski_inner_product(xi, omega)
  b_sq <- profile_deriv_nonnegative_square(
    a^2 - kappa^2,
    max(a^2, kappa^2),
    "test HvMF b^2"
  )
  chi <- asinh(sqrt(b_sq) / kappa)
  stats::integrate(
    function(r) hvmf_radial_density(
      r,
      q = length(xi) - 1L,
      kappa = kappa,
      chi = chi
    ),
    lower = 0,
    upper = t,
    rel.tol = 2e-10,
    abs.tol = 1e-12,
    subdivisions = 2000L
  )$value
}

test_that("vMF deterministic canonical derivative matches strict finite differences", {
  xi <- c(2.4, -0.7, 1.1)
  omega <- det_unit(c(0.2, 0.8, -0.3))
  for (configuration in list(
    list(t = 1.2, distance = "geodesic"),
    list(t = 1.0, distance = "chordal")
  )) {
    analytic <- vmf_profile_and_deriv_xi(
      omega,
      xi,
      configuration$t,
      configuration$distance,
      grid_size = 16385L
    )$derivative[1L, ]
    numerical <- central_difference(
      function(value) det_vmf_strict_F(
        value,
        omega,
        configuration$t,
        configuration$distance
      ),
      xi
    )
    expect_equal(analytic, numerical, tolerance = 3e-7)
  }
})

test_that("HvMF deterministic canonical derivative matches strict finite differences", {
  mu <- hyperboloid_point(0.6, 0.4)
  xi <- 8 * mu
  omega <- hyperboloid_point(0.9, -0.3)
  analytic <- hvmf_profile_and_deriv_xi(
    omega,
    xi,
    1.1,
    grid_size = 16385L
  )$derivative[1L, ]
  numerical <- central_difference(
    function(value) det_hvmf_strict_F(value, omega, 1.1),
    xi,
    relative_step = 2e-6
  )
  expect_equal(analytic, numerical, tolerance = 4e-7)
})

test_that("HvMF code score is the Euclidean-coordinate score for canonical xi", {
  q <- 2L
  xi <- 6 * hyperboloid_point(0.55, 0.3)
  x <- hyperboloid_point(0.8, -0.2)
  log_density <- function(value) {
    kappa <- sqrt(-hvmf_minkowski_inner_product(value, value))
    hvmf_log_normalizing_constant(q, kappa) +
      hvmf_minkowski_inner_product(x, value)
  }
  numerical_score <- central_difference(
    log_density,
    xi,
    relative_step = 2e-6
  )
  analytic_score <- drop(hvmf_canonical_score_matrix(
    matrix(x, nrow = 1L),
    xi
  ))
  expect_equal(analytic_score, numerical_score, tolerance = 2e-8)

  numerical_score_jacobian <- vapply(seq_along(xi), function(j) {
    step <- 2e-6 * max(1, abs(xi[[j]]))
    plus <- minus <- xi
    plus[[j]] <- plus[[j]] + step
    minus[[j]] <- minus[[j]] - step
    (
      drop(hvmf_canonical_score_matrix(
        matrix(x, nrow = 1L),
        plus
      )) -
        drop(hvmf_canonical_score_matrix(
          matrix(x, nrow = 1L),
          minus
        ))
    ) / (2 * step)
  }, numeric(length(xi)))
  expect_equal(
    hvmf_canonical_information(xi),
    -numerical_score_jacobian,
    tolerance = 2e-8
  )
})

test_that("HvMF Fisher information equals the negative Hessian in H2", {
  skip_if_not_installed("numDeriv")
  xi <- 20 * hyperboloid_point(0.45, -0.25)
  log_normalizer <- function(value) {
    kappa <- sqrt(value[1L]^2 - sum(value[-1L]^2))
    kappa + log(kappa) - log(2 * pi)
  }
  expect_equal(-numDeriv::hessian(log_normalizer, xi),
               hvmf_canonical_information(xi), tolerance = 1e-8)
})

test_that("vMF b=0, parallel and antiparallel centers are stable", {
  mu <- det_unit(c(1, 2, -1))
  xi <- 5 * mu
  for (omega in list(mu, -mu)) {
    result <- vmf_profile_and_deriv_xi(
      omega,
      xi,
      c(0.4, 1.3),
      "geodesic",
      8193L
    )
    expect_equal(vmf_projected_density_canonical_state(xi, omega)$b, 0,
                 tolerance = 2e-7)
    expect_true(all(is.finite(result$derivative)))
    numerical <- central_difference(
      function(value) det_vmf_strict_F(
        value,
        omega,
        1.3
      ),
      xi
    )
    expect_lt(max(abs(result$derivative[2L, ] - numerical)), 1e-6)
  }
  expect_equal(
    vmf_profile_and_deriv_xi(mu, xi, c(pi, pi + 1), "geodesic")$derivative,
    matrix(0, 2L, 3L)
  )
  expect_equal(
    vmf_profile_and_deriv_xi(mu, xi, c(2, 2.1), "chordal")$derivative,
    matrix(0, 2L, 3L)
  )
})

test_that("H2 omega=mu has the exact radial profile and radial derivative", {
  kappa <- 5
  mu <- hyperboloid_point(0.7, -0.2)
  xi <- kappa * mu
  t <- c(0.2, 0.7, 1.2)
  result <- hvmf_profile_and_deriv_xi(mu, xi, t, grid_size = 16385L)
  h <- cosh(t) - 1
  exact_F <- 1 - exp(-kappa * h)
  exact_radial_derivative <- h * exp(-kappa * h)

  expect_equal(result$F, exact_F, tolerance = 8e-7)
  expect_equal(
    drop(result$derivative %*% mu),
    exact_radial_derivative,
    tolerance = 2e-6
  )
  J_mu <- c(-mu[[1L]], mu[-1L])
  orthogonal_residual <- result$derivative -
    outer(drop(result$derivative %*% mu) / sum(J_mu * mu), J_mu)
  expect_lt(max(abs(orthogonal_residual)), 2e-8)
})

test_that("HvMF omega=mu and very small rho use the continuous b=0 limit", {
  mu <- hyperboloid_point(0.45, 0.1)
  xi <- 20 * mu
  exact <- hvmf_profile_and_deriv_xi(mu, xi, c(0.3, 0.8), 8193L)
  near <- hvmf_profile_and_deriv_xi(
    hyperboloid_point(0.45 + 1e-8, 0.1),
    xi,
    c(0.3, 0.8),
    8193L
  )
  expect_true(all(is.finite(exact$derivative)))
  expect_true(all(is.finite(near$derivative)))
  expect_lt(
    max(abs(exact$F - near$F)),
    2e-6
  )
  expect_lt(max(abs(exact$derivative - near$derivative)), 3e-5)
})

test_that("continuous A(u)/u extension is accurate at and near zero", {
  for (q in c(2L, 3L, 9L, 10L)) {
    u <- c(0, 1e-10, 1e-6, 1e-3, 1e-2)
    values <- bessel_ratio_over_u(u, q)
    expect_equal(values[[1L]], 1 / q, tolerance = 0)
    expect_lt(abs(values[[2L]] - 1 / q), 1e-14)
    direct <- besselI(1e-2, q / 2, expon.scaled = TRUE) /
      besselI(1e-2, q / 2 - 1, expon.scaled = TRUE) / 1e-2
    expect_equal(values[[5L]], direct, tolerance = 1e-12)
    expect_lt(max(abs(diff(values[1:4]))), 1e-7)
  }
})

test_that("directional quadrature stays finite in high dimension and concentration", {
  vmf <- vmf_profile_and_deriv_xi(
    det_unit(c(0.8, 0.6, numeric(8))), c(10, numeric(9)),
    c(0.3, 0.8, 1.4), "geodesic", 4097L
  )
  expect_true(all(is.finite(c(vmf$F, vmf$derivative))))

  hvmf <- hvmf_profile_and_deriv_xi(
    hyperboloid_point(0.6, 0.2), c(200, 0, 0), c(0.3, 0.7, 1.1), 4097L
  )
  expect_true(all(is.finite(c(hvmf$F, hvmf$derivative))))
  expect_true(all(hvmf$F >= 0 & hvmf$F <= 1))
})

test_that("fast multiplier keeps score_mc and supports quadrature end to end", {
  set.seed(731)
  x <- rotasym::r_vMF(
    14,
    mu = c(1, 0, 0),
    kappa = 3
  )
  theta_hat <- fit_vmf_theta(x, null = list(type = "composite"))
  default_prep <- prep_vmf_fast(
    data = x,
    theta_hat = theta_hat,
    control = list(),
    distance_type = "geodesic"
  )
  # Quadrature gives the derivative itself
  expect_true(is.function(default_prep$derivative))
  expect_null(default_prep$aux_sample)
  run <- function(control) {
    gof_test(x, "vmf", B = 3L, seed = 732L, distance_type = "geodesic",
             control = control)
  }
  deterministic <- run(list(derivative_method = "quadrature"))
  monte_carlo <- run(list(derivative_method = "score_mc",
                          derivative_mc_size = 200L, derivative_mc_seed = 733L))
  expect_null(deterministic$diagnostics$derivative_mc_size)
  expect_identical(monte_carlo$diagnostics$derivative_mc_size, 200L)
  expect_true(all(is.finite(c(
    deterministic$inference$ks$p_value,
    deterministic$inference$cvm$p_value,
    monte_carlo$inference$ks$p_value,
    monte_carlo$inference$cvm$p_value
  ))))

  h_mu <- hyperboloid_point(0.5, 0.1)
  h_data <- rhvmf_polar(14, h_mu, 8)
  h_theta_hat <- normalize_hvmf_theta(hvmf_mle_hq(h_data))
  h_default_prep <- prep_hvmf_fast(
    data = h_data,
    theta_hat = h_theta_hat,
    control = list()
  )
  expect_true(is.function(h_default_prep$derivative))
  expect_null(h_default_prep$aux_sample)
  h_result <- gof_test(h_data, "hvmf", B = 3L, seed = 734L)
  expect_null(h_result$diagnostics$derivative_mc_size)
})
