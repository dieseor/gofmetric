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
  analytic <- vmf_profile_and_deriv_xi(
    omega, xi, 1.2, "geodesic", grid_size = 16385L
  )$derivative[1L, ]
  numerical <- central_difference(
    function(value) det_vmf_strict_F(value, omega, 1.2, "geodesic"),
    xi
  )
  expect_equal(analytic, numerical, tolerance = 3e-7)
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

test_that("vMF supports score Monte Carlo through gof_test", {
  set.seed(731)
  x <- rotasym::r_vMF(14L, mu = c(1, 0, 0), kappa = 3)
  fit <- gof_test(x, "vmf", B = 3L, seed = 732L, distance_type = "geodesic",
                  control = list(derivative_method = "score_mc",
                                 derivative_mc_size = 200L, derivative_mc_seed = 733L))
  expect_identical(fit$bootstrap$used, "fast")
  expect_identical(fit$diagnostics$derivative_mc_size, 200L)
  p <- vapply(fit$inference, function(test) test$p_value, numeric(1L))
  expect_true(all(p >= 0 & p <= 1))
})
