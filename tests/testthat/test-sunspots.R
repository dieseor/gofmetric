sorted_cpp_fixture <- function(n = 16L, seed = 20260805L) {
  control <- list(
    hemisphere_regression = "asymmetric",
    time_quad_n = 8L,
    profile_l_max = 20L,
    profile_quad_n = 80L,
    center_block_size = 4L,
    ks_block_size = 4L,
    cvm_block_size = 4L,
    distance_profile_backend = "cpp"
  )
  eta <- sunspots_joint_time_canonicalize_eta(
    list(
      weight1 = 0.42,
      alpha1 = 3.5,
      beta1 = 8.5,
      alpha2 = 8,
      beta2 = 3.2
    ),
    control = control
  )
  fit <- list(
    eta_hat = eta,
    theta_hat = list(
      a_N = 0.59,
      b_N = -0.21,
      a_S = 0.51,
      b_S = -0.15,
      c = 16
    )
  )
  par <- sunspots_joint_pack_par(fit, control = control)
  set.seed(seed)
  simulated <- sample_sunspots_joint_time_space(n, par, control = control)
  z <- cbind(simulated$x, simulated$s)
  spec <- make_sunspots_joint_time_space_spec("asymmetric")
  distances <- spec$distance_matrix(z, z, control)
  sorted_distances <- sort_distance_matrix_rows(
    distances
  )$sorted_distance_matrix

  list(
    control = control,
    fit = fit,
    data = simulated,
    z = z,
    spec = spec,
    sorted_distances = sorted_distances
  )
}

sunspots_joint_time_density <- function(s, eta) exp(sunspots_joint_time_log_density(s, eta))

joint_test_eta <- function() {
  sunspots_joint_time_canonicalize_eta(list(
    weight1 = 0.42, alpha1 = 3.5, beta1 = 8.5, alpha2 = 8, beta2 = 3.2
  ))
}

joint_test_theta <- function(shared = FALSE) {
  if (isTRUE(shared)) {
    return(list(a_N = 0.56, b_N = -0.18, a_S = 0.56, b_S = -0.18, c = 16))
  }
  list(a_N = 0.59, b_N = -0.21, a_S = 0.51, b_S = -0.15, c = 16)
}

test_that("the joint shared model rejects unavailable re-estimation", {
  x <- cbind(matrix(rep(c(0, 0, 1), 3), ncol = 3, byrow = TRUE),
             c(0.2, 0.5, 0.8))
  expect_error(gof_test(x, "sunspots_joint_time_space", bootstrap = "reestimated"),
               "only.*fast_multiplier")
  expect_error(multiplier_bootstrap_sunspots_joint_time_space(
    x, list(type = "composite"), control = list(hemisphere_regression = "asymmetric")),
    "requires.*shared")
  expect_error(gof_test(x, "sunspots_joint_time_space", theta = list()),
               "requires.*composite")
})

test_that("the installed joint model runs for list and matrix data", {
  set.seed(1)
  x <- matrix(rnorm(36), ncol = 3)
  x <- x / sqrt(rowSums(x * x))
  data <- list(x = x, s = seq(0.1, 0.9, length.out = 12))
  control <- list(profile_l_max = 4L, profile_quad_n = 16L,
                  time_quad_n = 3L, derivative_mc_size = 10L,
                  time_beta_n_starts = 1L,
                  time_beta_nelder_mead_control = list(maxit = 10L),
                  optim_control = list(maxit = 10L))
  a <- gof_test(data, "sunspots_joint_time_space", statistics = "ks",
                B = 1, seed = 7, control = control)
  b <- gof_test(cbind(data$x, data$s), "sunspots_joint_time_space",
                statistics = "ks", B = 1, seed = 7, control = control)
  expect_true(is.finite(a$inference$ks$p_value))
  expect_equal(a$inference$ks$p_value, b$inference$ks$p_value)
  expect_equal(a$bootstrap$used, "fast")
})

test_that("sorted joint C++ kernel matches the generic C++ and R kernels", {
  skip_if_not_installed("Rcpp")
  fixture <- sorted_cpp_fixture()
  prepared <- spec_sample_profile_sorted_prepare(
    spec = fixture$spec,
    data = fixture$z,
    sorted_distance_matrix = fixture$sorted_distances,
    theta = fixture$fit,
    control = fixture$control
  )
  rows <- 1:4
  radii <- fixture$sorted_distances[rows, , drop = FALSE]

  optimized <- sunspots_joint_profile_block_sorted(
    radii = radii,
    rho = prepared$rho[rows],
    center_s = prepared$center_s[rows],
    time_nodes = prepared$time_nodes,
    time_weights = prepared$time_weights,
    coefficients = prepared$coefficients,
    backend = "cpp"
  )
  generic_cpp <- sunspots_joint_profile_block(
    radii = radii,
    rho = prepared$rho[rows],
    center_s = prepared$center_s[rows],
    time_nodes = prepared$time_nodes,
    time_weights = prepared$time_weights,
    coefficients = prepared$coefficients,
    backend = "cpp"
  )
  reference_r <- sunspots_joint_profile_block(
    radii = radii,
    rho = prepared$rho[rows],
    center_s = prepared$center_s[rows],
    time_nodes = prepared$time_nodes,
    time_weights = prepared$time_weights,
    coefficients = prepared$coefficients,
    backend = "r"
  )

  expect_equal(optimized, generic_cpp, tolerance = 1e-12)
  expect_equal(optimized, reference_r, tolerance = 1e-12)

  unsorted <- radii
  unsorted[1L, 1:2] <- rev(unsorted[1L, 1:2])
  if (unsorted[1L, 1L] == unsorted[1L, 2L]) {
    unsorted[1L, 1L] <- unsorted[1L, 2L] + 0.1
  }
  expect_error(
    sunspots_joint_profile_block_sorted(
      radii = unsorted,
      rho = prepared$rho[rows],
      center_s = prepared$center_s[rows],
      time_nodes = prepared$time_nodes,
      time_weights = prepared$time_weights,
      coefficients = prepared$coefficients,
      backend = "cpp"
    ),
    regexp = "sorted"
  )
})

test_that("parallel lightweight observed statistics equal serial statistics", {
  skip_if_not_installed("Rcpp")
  skip_on_os("windows")

  fixture <- sorted_cpp_fixture(n = 20L, seed = 20260806L)
  serial_control <- utils::modifyList(
    fixture$control,
    list(observed_profile_n_cores = 1L)
  )
  parallel_control <- utils::modifyList(
    fixture$control,
    list(observed_profile_n_cores = 2L)
  )

  serial <- compute_sample_ks_cvm_observed_stats_light(
    spec = fixture$spec,
    normalized_data = spec_normalize_data(
      fixture$spec,
      fixture$z,
      serial_control
    ),
    sorted_distance_matrix = fixture$sorted_distances,
    theta = fixture$fit,
    control = serial_control
  )
  parallel <- compute_sample_ks_cvm_observed_stats_light(
    spec = fixture$spec,
    normalized_data = spec_normalize_data(
      fixture$spec,
      fixture$z,
      parallel_control
    ),
    sorted_distance_matrix = fixture$sorted_distances,
    theta = fixture$fit,
    control = parallel_control
  )

  expect_equal(parallel$ks, serial$ks, tolerance = 1e-12)
  expect_equal(parallel$cvm, serial$cvm, tolerance = 1e-12)
})

test_that("joint sunspots specs are certified for the generic C++ backend", {
  expect_true(distance_profile_cpp_supports_spec(
    make_sunspots_joint_time_space_spec("asymmetric")$name
  ))
  expect_true(distance_profile_cpp_supports_spec(
    make_sunspots_joint_time_space_spec("shared")$name
  ))
})

test_that("two-beta time law is normalized, canonically ordered, and has analytic scores", {
  eta <- joint_test_eta()
  quadrature <- sunspots_joint_time_quadrature(eta, n_nodes = 64L)
  expect_equal(sum(quadrature$weights), 1, tolerance = 1e-12)
  expect_lt(quadrature$mass_error, 1e-12)
  expect_lte(eta$mean1, eta$mean2)

  high_precision <- integrate(
    function(s) exp(s) * sunspots_joint_time_density(s, eta), lower = 0, upper = 1,
    subdivisions = 2000L, rel.tol = 1e-11
  )$value
  expect_equal(sum(quadrature$weights * exp(quadrature$nodes)), high_precision, tolerance = 1e-10)

  set.seed(330)
  s <- sample_sunspots_joint_time_beta_mixture2(60L, eta)
  par <- sunspots_joint_time_pack_eta(eta)
  analytic <- sunspots_joint_time_score_matrix(s, par)
  step <- 1e-6
  numeric <- vapply(seq_along(par), function(index) {
    plus <- par
    minus <- par
    plus[[index]] <- plus[[index]] + step
    minus[[index]] <- minus[[index]] - step
    (sunspots_joint_time_log_density(s, sunspots_joint_time_unpack_eta(plus)) -
       sunspots_joint_time_log_density(s, sunspots_joint_time_unpack_eta(minus))) / (2 * step)
  }, numeric(length(s)))
  expect_equal(as.numeric(analytic), as.numeric(numeric), tolerance = 1e-5)

  fit <- suppressWarnings(fit_sunspots_joint_time_beta_mixture2(
    sample_sunspots_joint_time_beta_mixture2(120L, eta),
    control = list(time_beta_n_starts = 3L, time_beta_nelder_mead_control = list(maxit = 1000L, reltol = 1e-8))
  ))
  expect_true(is.finite(fit$loglik))
  expect_gte(fit$n_successful_starts, 1L)
})

test_that("temporal beta-mixture selection only accepts converged fits", {
  fits <- list(
    list(value = 1, convergence = 1L, par = rep(0, 5L), message = "iteration limit"),
    list(value = 2, convergence = 0L, par = rep(0, 5L), message = "converged")
  )

  selected <- sunspots_joint_time_select_fit(fits)

  expect_identical(selected$fit$convergence, 0L)
  expect_equal(selected$fit$value, 2)
  expect_identical(selected$n_finite_fits, 2L)
  expect_identical(selected$n_converged_fits, 1L)
  expect_true(selected$selected_converged)
})

test_that("temporal beta-mixture selection fails if no fit converges", {
  fits <- list(
    list(value = 1, convergence = 1L, par = rep(0, 5L), message = "iteration limit"),
    list(value = 2, convergence = 52L, par = rep(0, 5L), message = "line-search failure")
  )

  expect_error(
    sunspots_joint_time_select_fit(fits),
    "No temporal two-beta-mixture optimization converged"
  )
})

test_that("the compiled joint profile agrees with the R reference by blocks", {
  skip_if_not_installed("Rcpp")
  eta <- joint_test_eta()
  theta <- joint_test_theta()
  quadrature <- sunspots_joint_time_quadrature(eta, n_nodes = 18L)
  coefficients <- sunspots_joint_conditional_legendre_coefficients(
    theta, quadrature$nodes, l_max = 40L, quad_n = 180L
  )
  set.seed(331)
  radii <- matrix(runif(35L), nrow = 5L)
  rho <- runif(5L, -1, 1)
  center_s <- runif(5L)
  reference <- sunspots_joint_profile_block(
    radii, rho, center_s, quadrature$nodes, quadrature$weights, coefficients, backend = "r"
  )
  compiled <- sunspots_joint_profile_block(
    radii, rho, center_s, quadrature$nodes, quadrature$weights, coefficients, backend = "cpp"
  )
  expect_equal(compiled, reference, tolerance = 1e-12)
})

test_that("two-beta temporal formulas support positive shapes below one", {
  eta <- sunspots_joint_time_canonicalize_eta(list(
    weight1 = 0.4,
    alpha1 = 0.7,
    beta1 = 2.5,
    alpha2 = 3.0,
    beta2 = 0.8
  ))

  normalization <- stats::integrate(
    function(s) sunspots_joint_time_density(s, eta),
    lower = 0,
    upper = 1,
    subdivisions = 4000L,
    rel.tol = 1e-10,
    abs.tol = 1e-12
  )$value
  expect_equal(normalization, 1, tolerance = 1e-8)

  quadrature <- sunspots_joint_time_quadrature(eta, n_nodes = 96L)
  expect_equal(sum(quadrature$weights), 1, tolerance = 1e-12)
  expect_lt(quadrature$mass_error, 1e-12)

  set.seed(20260806)
  s <- sample_sunspots_joint_time_beta_mixture2(80L, eta)
  par <- sunspots_joint_time_pack_eta(eta)
  analytic <- sunspots_joint_time_score_matrix(s, par)

  step <- 1e-6
  numeric <- vapply(seq_along(par), function(index) {
    plus <- par
    minus <- par
    plus[[index]] <- plus[[index]] + step
    minus[[index]] <- minus[[index]] - step
    (
      sunspots_joint_time_log_density(
        s,
        sunspots_joint_time_unpack_eta(plus)
      ) -
      sunspots_joint_time_log_density(
        s,
        sunspots_joint_time_unpack_eta(minus)
      )
    ) / (2 * step)
  }, numeric(length(s)))

  expect_equal(
    as.numeric(analytic),
    as.numeric(numeric),
    tolerance = 1e-5
  )
})
