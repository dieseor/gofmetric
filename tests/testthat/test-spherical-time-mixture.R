spherical_time_temporal_density <- function(s, eta) exp(spherical_time_temporal_log_density(
  s, eta))

joint_test_eta <- function() {
  spherical_time_temporal_canonicalize_eta(list(weight1 = 0.42, alpha1 = 3.5, beta1 = 8.5,
                                 alpha2 = 8, beta2 = 3.2))
}

joint_test_theta <- function(shared = FALSE) {
  if (isTRUE(shared)) {
    return(list(a_N = 0.56, b_N = -0.18, a_S = 0.56, b_S = -0.18, c = 16))
  }
  list(a_N = 0.59, b_N = -0.21, a_S = 0.51, b_S = -0.15, c = 16)
}

joint_test_fit <- function(shared = FALSE) {
  list(eta_hat = joint_test_eta(), theta_hat = joint_test_theta(shared))
}

test_that("two-beta time law is normalized, canonically ordered, and has analytic scores", {
  eta <- joint_test_eta()
  quadrature <- spherical_time_temporal_quadrature(eta, n_nodes = 64L)
  expect_equal(sum(quadrature$weights), 1, tolerance = 1e-12)
  expect_lt(quadrature$mass_error, 1e-12)
  expect_lte(eta$mean1, eta$mean2)

  high_precision <- integrate(
    function(s) exp(s) *
      spherical_time_temporal_density(s, eta), lower = 0, upper = 1,
    subdivisions = 2000L, rel.tol = 1e-11
  )$value
  expect_equal(sum(quadrature$weights * exp(quadrature$nodes)), high_precision,
               tolerance = 1e-10)

  set.seed(330)
  s <- sample_spherical_time_temporal_beta_mixture2(60L, eta)
  par <- spherical_time_temporal_pack_eta(eta)
  analytic <- spherical_time_temporal_score_matrix(s, par)
  step <- 1e-6
  numeric <- vapply(seq_along(par), function(index) {
    plus <- par
    minus <- par
    plus[[index]] <- plus[[index]] + step
    minus[[index]] <- minus[[index]] - step
    (spherical_time_temporal_log_density(s, spherical_time_temporal_unpack_eta(plus)) -
       spherical_time_temporal_log_density(s, spherical_time_temporal_unpack_eta(minus))) / (2 * step)
  }, numeric(length(s)))
  expect_equal(as.numeric(analytic), as.numeric(numeric), tolerance = 1e-5)

  fit <- suppressWarnings(fit_spherical_time_temporal_beta_mixture2(
    sample_spherical_time_temporal_beta_mixture2(120L, eta),
    control = list(
      time_beta_n_starts = 3L,
      time_beta_nelder_mead_control = list(maxit = 1000L, reltol = 1e-8))
  ))
  expect_true(is.finite(fit$loglik))
  expect_gte(fit$n_successful_starts, 1L)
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

  selected <- select_optim_candidate(fits)
  expect_identical(selected$index, 1L)
  expect_identical(selected$fit$value, 1)
  expect_identical(selected$n_valid, 2L)
  expect_identical(selected$n_converged, 1L)
  expect_false(selected$selected_converged)

  fits[[1L]]$value <- 3
  selected <- select_optim_candidate(fits)
  expect_identical(selected$index, 2L)
  expect_true(selected$selected_converged)
  expect_null(select_optim_candidate(fits[3:6]))
  expect_null(select_optim_candidate(list()))
})

test_that("the temporal fit keeps the best valid candidate, warns if it did not converge and fails without one", {
  set.seed(330)
  s <- sample_spherical_time_temporal_beta_mixture2(60L, joint_test_eta())
  control <- list()
  # Each start gives two L-BFGS-B runs; the last reaches the lowest objective
  # and only its code varies.
  n_runs <- 2L * length(spherical_time_temporal_start_etas(s))
  code <- 1L
  invalid <- FALSE
  k <- 0L
  local_mocked_bindings(optim = function(par, fn, method, ...) {
    if (method != "L-BFGS-B") {
      return(list(par = par, value = fn(par), convergence = 0L))
    }
    k <<- k + 1L
    list(par = par,
         value = if (invalid) .Machine$double.xmax / 100 else -as.numeric(k),
         convergence = if (k == n_runs) code else 0L, counts = c(1L, 1L),
         message = NULL)
  }, .package = "stats")
  catch <- function(expr) {
    warnings <- character()
    value <- withCallingHandlers(expr, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    list(value = value, warnings = warnings)
  }

  out <- catch(fit_spherical_time_temporal_beta_mixture2(s, control))
  expect_identical(k, n_runs)
  expect_identical(out$value$opt$value, -as.numeric(n_runs))
  expect_identical(out$value$n_successful_starts, n_runs)
  expect_identical(out$value$n_converged_starts, n_runs - 1L)
  expect_false(out$value$selected_converged)
  expect_true("Observed spherical mixture temporal fit: optim convergence code 1: iteration limit reached" %in%
                out$warnings)

  k <- 0L
  code <- 0L
  out <- catch(fit_spherical_time_temporal_beta_mixture2(s, control))
  expect_identical(out$value$opt$value, -as.numeric(n_runs))
  expect_true(out$value$selected_converged)
  expect_false(any(grepl("optim convergence", out$warnings)))

  k <- 0L
  invalid <- TRUE
  expect_error(suppressWarnings(fit_spherical_time_temporal_beta_mixture2(s, control)),
               "All temporal two-beta-mixture optimizations failed")
})

test_that("the compiled joint profile agrees with the R reference by blocks", {
  skip_if_not_installed("Rcpp")
  eta <- joint_test_eta()
  theta <- joint_test_theta()
  quadrature <- spherical_time_temporal_quadrature(eta, n_nodes = 18L)
  coefficients <- spherical_time_conditional_legendre_coefficients(theta, quadrature$nodes,
                                                l_max = 40L, quad_n = 180L)
  set.seed(331)
  radii <- matrix(runif(35L), nrow = 5L)
  rho <- runif(5L, -1, 1)
  center_s <- runif(5L)
  reference <- spherical_time_profile_block_r(
    radii, rho, center_s, quadrature$nodes, quadrature$weights, coefficients
  )
  compiled <- spherical_time_profile_block(radii, rho, center_s, quadrature$nodes,
                                quadrature$weights, coefficients)
  expect_equal(compiled, reference, tolerance = 1e-12)
})

test_that("two-beta temporal formulas support positive shapes below one", {
  eta <- spherical_time_temporal_canonicalize_eta(list(weight1 = 0.4, alpha1 = 0.7,
                                        beta1 = 2.5, alpha2 = 3.0, beta2 = 0.8))

  normalization <- stats::integrate(
    function(s) spherical_time_temporal_density(s, eta),
    lower = 0,
    upper = 1,
    subdivisions = 4000L,
    rel.tol = 1e-10,
    abs.tol = 1e-12
  )$value
  expect_equal(normalization, 1, tolerance = 1e-8)

  quadrature <- spherical_time_temporal_quadrature(eta, n_nodes = 96L)
  expect_equal(sum(quadrature$weights), 1, tolerance = 1e-12)
  expect_lt(quadrature$mass_error, 1e-12)

  set.seed(20260806)
  s <- sample_spherical_time_temporal_beta_mixture2(80L, eta)
  par <- spherical_time_temporal_pack_eta(eta)
  analytic <- spherical_time_temporal_score_matrix(s, par)

  step <- 1e-6
  numeric <- vapply(seq_along(par), function(index) {
    plus <- par
    minus <- par
    plus[[index]] <- plus[[index]] + step
    minus[[index]] <- minus[[index]] - step
    (
      spherical_time_temporal_log_density(s, spherical_time_temporal_unpack_eta(plus)) -
      spherical_time_temporal_log_density(s, spherical_time_temporal_unpack_eta(minus))
    ) / (2 * step)
  }, numeric(length(s)))

  expect_equal(as.numeric(analytic), as.numeric(numeric), tolerance = 1e-5)
})

sorted_cpp_fixture <- function(n = 16L, seed = 20260805L) {
  control <- list(hemisphere_regression = "asymmetric", time_quad_n = 8L,
                  profile_l_max = 20L, profile_quad_n = 80L,
                  center_block_size = 4L, ks_block_size = 4L,
                  cvm_block_size = 4L)
  eta <- spherical_time_temporal_canonicalize_eta(
    list(weight1 = 0.42, alpha1 = 3.5, beta1 = 8.5, alpha2 = 8, beta2 = 3.2),
    control = control
  )
  fit <- list(
    eta_hat = eta,
    theta_hat = list(a_N = 0.59, b_N = -0.21, a_S = 0.51, b_S = -0.15, c = 16)
  )
  par <- spherical_time_pack_par(fit, control = control)
  set.seed(seed)
  simulated <- sample_spherical_time_mixture(n, par, control = control)
  z <- cbind(simulated$x, simulated$s)
  spec <- make_spherical_time_mixture_spec("asymmetric")
  distances <- spec$distance_matrix(z, z, control)
  sorted_distances <- sort_distance_matrix_rows(
    distances
  )$sorted_distance_matrix

  list(control = control, fit = fit, data = simulated, z = z, spec = spec,
       sorted_distances = sorted_distances)
}

test_that("sorted joint C++ kernel matches the generic C++ and R kernels", {
  skip_if_not_installed("Rcpp")
  fixture <- sorted_cpp_fixture()
  prepared <- spec_sample_profile_sorted_prepare(
    spec = fixture$spec,
    data = spec_normalize_data(fixture$spec, fixture$z, fixture$control),
    sorted_distance_matrix = fixture$sorted_distances,
    theta = fixture$fit,
    control = fixture$control
  )
  rows <- 1:4
  radii <- fixture$sorted_distances[rows, , drop = FALSE]

  optimized <- spherical_time_profile_block_sorted(radii = radii, rho = prepared$rho[rows],
                                        center_s = prepared$center_s[rows],
                                        time_nodes = prepared$time_nodes,
                                        time_weights = prepared$time_weights,
                                        coefficients = prepared$coefficients)
  generic_cpp <- spherical_time_profile_block(radii = radii, rho = prepared$rho[rows],
                                   center_s = prepared$center_s[rows],
                                   time_nodes = prepared$time_nodes,
                                   time_weights = prepared$time_weights,
                                   coefficients = prepared$coefficients)
  reference_r <- spherical_time_profile_block_r(
    radii = radii,
    rho = prepared$rho[rows],
    center_s = prepared$center_s[rows],
    time_nodes = prepared$time_nodes,
    time_weights = prepared$time_weights,
    coefficients = prepared$coefficients
  )

  expect_equal(optimized, generic_cpp, tolerance = 1e-12)
  expect_equal(optimized, reference_r, tolerance = 1e-12)

  unsorted <- radii
  unsorted[1L, 1:2] <- rev(unsorted[1L, 1:2])
  if (unsorted[1L, 1L] == unsorted[1L, 2L]) {
    unsorted[1L, 1L] <- unsorted[1L, 2L] + 0.1
  }
  expect_error(
    spherical_time_profile_block_sorted(radii = unsorted, rho = prepared$rho[rows],
                             center_s = prepared$center_s[rows],
                             time_nodes = prepared$time_nodes,
                             time_weights = prepared$time_weights,
                             coefficients = prepared$coefficients),
    regexp = "sorted"
  )
})

test_that("parallel lightweight observed statistics equal serial statistics", {
  skip_if_not_installed("Rcpp")

  fixture <- sorted_cpp_fixture(n = 20L, seed = 20260806L)
  serial_control <- utils::modifyList(fixture$control,
                                      list(observed_profile_n_cores = 1L))
  parallel_control <- utils::modifyList(fixture$control,
                                        list(observed_profile_n_cores = 2L))

  serial <- compute_sample_ks_cvm_observed_stats_light(
    spec = fixture$spec,
    normalized_data = spec_normalize_data(fixture$spec, fixture$z,
                                          serial_control),
    sorted_distance_matrix = fixture$sorted_distances,
    theta = fixture$fit,
    control = serial_control
  )
  parallel <- compute_sample_ks_cvm_observed_stats_light(
    spec = fixture$spec,
    normalized_data = spec_normalize_data(fixture$spec, fixture$z,
                                          parallel_control),
    sorted_distance_matrix = fixture$sorted_distances,
    theta = fixture$fit,
    control = parallel_control
  )

  expect_equal(parallel$ks, serial$ks, tolerance = 1e-12)
  expect_equal(parallel$cvm, serial$cvm, tolerance = 1e-12)
})


test_that("one-node Gauss-Jacobi quadrature integrates linear polynomials", {
  rule <- beta_mixture2_gauss_jacobi(1L, alpha = 1, beta = 2)
  expect_equal(rule$nodes, 1 / 5, tolerance = 1e-14)
  expect_equal(rule$weights, 4 / 3, tolerance = 1e-14)
  expect_equal(rule$total_mass, 4 / 3, tolerance = 1e-14)
})

test_that("Gauss-Jacobi quadrature rejects invalid inputs", {
  for (n in list(0L, -1L, NA_integer_, integer(), c(1L, 2L))) {
    expect_error(beta_mixture2_gauss_jacobi(n, 0, 0),
                 "`n` must be a strictly positive integer", fixed = TRUE)
  }
  for (shape in list(-1, Inf, NA_real_, numeric(), c(0, 1))) {
    expect_error(beta_mixture2_gauss_jacobi(1L, shape, 0),
                 "finite and greater than -1", fixed = TRUE)
    expect_error(beta_mixture2_gauss_jacobi(1L, 0, shape),
                 "finite and greater than -1", fixed = TRUE)
  }
})

test_that("a uniform spherical profile at the center time reduces to a spherical cap", {
  radii <- matrix(c(0, 0.125, 0.25, 0.5, 1), nrow = 1L)
  profile <- spherical_time_profile_block_r(radii, rho = 0.3, center_s = 0.5,
                                            time_nodes = 0.5, time_weights = 1,
                                            coefficients = matrix(1))
  cap_probability <- (1 - cos(pi * pmin(2 * radii, 1))) / 2
  expect_equal(profile, cap_probability, tolerance = 1e-14)
})
