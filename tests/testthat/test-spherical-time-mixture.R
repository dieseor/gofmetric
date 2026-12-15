spherical_time_temporal_density <- function(s, eta) exp(spherical_time_temporal_log_density(
  s, eta))

joint_test_beta <- function() {
  spherical_time_temporal_canonicalize_beta(list(
    w = 0.42,
    alpha1 = 3.5,
    beta1 = 8.5,
    alpha2 = 8,
    beta2 = 3.2
  ))
}

joint_test_gamma <- function() {
  list(a = 0.59, b = -0.21, kappa = 16)
}

# Analytic scores of the two-beta time law against central differences of its
# log density at the times s
expect_temporal_scores <- function(s, eta) {
  par <- spherical_time_temporal_pack_beta(eta)
  analytic <- spherical_time_temporal_score_matrix(s, par)
  step <- 1e-6
  numeric <- vapply(seq_along(par), function(index) {
    plus <- par
    minus <- par
    plus[[index]] <- plus[[index]] + step
    minus[[index]] <- minus[[index]] - step
    (spherical_time_temporal_log_density(s, spherical_time_temporal_unpack_beta(plus)) -
       spherical_time_temporal_log_density(s, spherical_time_temporal_unpack_beta(minus))) / (2 * step)
  }, numeric(length(s)))
  expect_equal(
    as.numeric(analytic),
    as.numeric(numeric),
    tolerance = 1e-5
  )
}

test_that("the temporal beta mixture is normalized and has analytic scores for shapes below one", {
  eta <- spherical_time_temporal_canonicalize_beta(list(
    w = 0.4,
    alpha1 = 0.7,
    beta1 = 2.5,
    alpha2 = 3.0,
    beta2 = 0.8
  ))

  normalization <- stats::integrate(
    function(s) spherical_time_temporal_density(s, eta),
    lower = 0,
    upper = 1,
    subdivisions = 4000L,
    rel.tol = 1e-10,
    abs.tol = 1e-12
  )$value
  expect_equal(normalization, 1, tolerance = 1e-8)

  set.seed(20260806)
  expect_temporal_scores(sample_spherical_time_temporal_beta_mixture2(80L, eta),
                         eta)
})

test_that("multistart selection keeps the valid fit with the highest likelihood", {
  fits <- list(
    list(value = 1, convergence = 1L, par = rep(0, 5L),
         message = "iteration limit"),
    list(value = 2, convergence = 0L, par = rep(0, 5L), message = "converged"),
    list(value = 0, convergence = 0L, par = c(NaN, rep(0, 4L))),
    list(
      value = .Machine$double.xmax / 100, convergence = 0L, par = rep(0, 5L)),
    list(value = Inf, convergence = 0L, par = rep(0, 5L)),
    structure("Error in optim", class = "try-error")
  )

  expect_identical(select_optim_candidate(fits), fits[[1L]])

  expect_null(select_optim_candidate(fits[3:6]))
})

test_that("the compiled joint profile matches the R reference", {
  eta <- joint_test_beta()
  theta <- joint_test_gamma()
  quadrature <- spherical_time_temporal_quadrature(eta, n_nodes = 18L)
  coefficients <- spherical_time_conditional_legendre_coefs(
    theta,
    quadrature$nodes,
    l_max = 40L,
    quad_n = 180L
  )
  set.seed(331)
  radii <- matrix(runif(35L), nrow = 5L)
  rho <- runif(5L, -1, 1)
  center_s <- runif(5L)
  # The compiled kernel takes the radii of each row in increasing order
  radii <- t(apply(radii, 1L, sort))
  reference <- spherical_time_profile_block_r(
    radii, rho, center_s, quadrature$nodes, quadrature$weights, coefficients
  )
  compiled <- cpp_spherical_time_profile_block_sorted(
    radii,
    rho,
    center_s,
    quadrature$nodes,
    quadrature$weights,
    coefficients
  )
  expect_equal(
    compiled,
    reference,
    tolerance = 1e-12
  )
})

test_that("spherical time mixture KS and CvM agree for list and matrix inputs", {
  set.seed(1)
  x <- matrix(rnorm(36), ncol = 3)
  x <- x / sqrt(rowSums(x * x))
  data <- list(x = x, s = seq(0.1, 0.9, length.out = 12))
  control <- list(
    profile_l_max = 4L,
    profile_quad_n = 16L,
    time_quad_n = 3L,
    derivative_mc_size = 10L,
    derivative_mc_seed = 13L
  )
  from_list <- gof_test(data, "spherical_time_mixture", B = 3L, seed = 7L,
                        control = control)
  from_matrix <- gof_test(cbind(data$x, data$s), "spherical_time_mixture",
                          B = 3L, seed = 7L, control = control)

  expect_identical(from_list$bootstrap$used, "fast")
  expect_equal(from_list$bootstrap$statistics, from_matrix$bootstrap$statistics,
               tolerance = 1e-12)
  expect_equal(from_list$inference, from_matrix$inference, tolerance = 1e-12)
})

test_that("automatic starts work with four times and a single hemisphere", {
  u <- c(.1, .2, .6, .9)
  starts <- spherical_time_temporal_start_betas(u)
  expect_true(all(is.finite(unlist(starts))))
  z <- c(.7, .6, .4, .3)
  x <- cbind(sqrt(1 - z^2), 0, z)
  north <- spherical_time_spatial_initial_gamma(x, u)
  expect_true(all(is.finite(unlist(north))))
  expect_identical(spherical_time_spatial_initial_gamma(-x, u), north)
})
