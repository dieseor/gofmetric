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

test_that("two-beta time law is normalized, canonically ordered, and has analytic scores", {
  eta <- joint_test_beta()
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

  fit <- fit_spherical_time_temporal_beta_mixture2(
    sample_spherical_time_temporal_beta_mixture2(120L, eta))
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

test_that("the compiled joint profile agrees with the R reference by blocks", {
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
  reference <- spherical_time_profile_block_r(
    radii, rho, center_s, quadrature$nodes, quadrature$weights, coefficients
  )
  compiled <- spherical_time_profile_block(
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

test_that("two-beta temporal formulas support positive shapes below one", {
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

  quadrature <- spherical_time_temporal_quadrature(eta, n_nodes = 96L)
  expect_equal(sum(quadrature$weights), 1, tolerance = 1e-12)
  expect_lt(quadrature$mass_error, 1e-12)

  set.seed(20260806)
  s <- sample_spherical_time_temporal_beta_mixture2(80L, eta)
  par <- spherical_time_temporal_pack_beta(eta)
  analytic <- spherical_time_temporal_score_matrix(s, par)

  step <- 1e-6
  numeric <- vapply(seq_along(par), function(index) {
    plus <- par
    minus <- par
    plus[[index]] <- plus[[index]] + step
    minus[[index]] <- minus[[index]] - step
    (
      spherical_time_temporal_log_density(s, spherical_time_temporal_unpack_beta(plus)) -
      spherical_time_temporal_log_density(s, spherical_time_temporal_unpack_beta(minus))
    ) / (2 * step)
  }, numeric(length(s)))

  expect_equal(
    as.numeric(analytic),
    as.numeric(numeric),
    tolerance = 1e-5
  )
})

sorted_cpp_fixture <- function(n = 16L, seed = 20260805L) {
  control <- list(
    time_quad_n = 8L,
    profile_l_max = 20L,
    profile_quad_n = 80L
  )
  fit <- list(beta = joint_test_beta(), gamma = joint_test_gamma())
  par <- spherical_time_pack_par(fit)
  set.seed(seed)
  simulated <- sample_spherical_time_mixture(n, par)
  z <- cbind(simulated$x, simulated$s)
  spec <- make_spherical_time_mixture_spec()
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

test_that("sorted joint C++ kernel matches the generic C++ and R kernels", {
  fixture <- sorted_cpp_fixture()
  prepared <- fixture$spec$sample_profile_sorted_prepare(
    data = fixture$spec$normalize_data(fixture$z, fixture$control),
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
  generic_cpp <- spherical_time_profile_block(
    radii = radii,
    rho = prepared$rho[rows],
    center_s = prepared$center_s[rows],
    time_nodes = prepared$time_nodes,
    time_weights = prepared$time_weights,
    coefficients = prepared$coefficients
  )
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
})

test_that("parallel lightweight observed statistics equal serial statistics", {

  fixture <- sorted_cpp_fixture(n = 20L, seed = 20260806L)
  run <- function(n_cores) observed_stats_light(
    spec = fixture$spec,
    normalized_data = fixture$spec$normalize_data(fixture$z, fixture$control),
    sorted_distance_matrix = fixture$sorted_distances,
    theta = fixture$fit,
    control = fixture$control,
    n_cores = n_cores
  )
  serial <- run(1L)
  parallel <- run(2L)

  expect_equal(parallel$ks, serial$ks, tolerance = 1e-12)
  expect_equal(
    parallel$cvm,
    serial$cvm,
    tolerance = 1e-12
  )
})

test_that("Gauss-Jacobi integrates beta moments at a removable singularity", {
  x <- rbind(
    c(1, 0, 0),
    c(0, 1, 0),
    c(0, 0, 1),
    c(.6, 0, .8),
    c(0, .8, .6)
  )
  for (shape in c(.6, .6 + .Machine$double.eps / 2, .6 - .Machine$double.eps)) {
    rule <- beta_mixture2_gauss_jacobi(8L, shape - 1, .4 - 1)
    y <- (rule$nodes + 1) / 2
    for (k in seq_len(4L)) {
      j <- seq_len(k) - 1L
      expected <- prod((.4 + j) / ((.4 + shape) + j))
      expect_equal(sum(rule$weights * y^k) / rule$total_mass, expected,
                   tolerance = 2e-14)
    }
  }
  result <- gof_test(x, "uniform_beta_mixture", B = 2L, seed = 41L,
                     theta = list(mu = c(1, 0, 0), weight_uniform = .2,
                                  alpha = .4, beta = .6),
                     control = list(profile_l_max = 12L, profile_quad_n = 8L))
  statistics <- unlist(result$bootstrap$statistics)
  expect_length(statistics, 4L)
  expect_true(all(is.finite(statistics)))

  beta <- list(w = .4, alpha1 = .4, beta1 = .6, alpha2 = 2, beta2 = 1)
  temporal <- spherical_time_temporal_quadrature(beta, n_nodes = 2L)
  expect_equal(sum(temporal$weights), 1, tolerance = 2e-14)
  expect_equal(sum(temporal$weights * temporal$nodes^2),
               .4 * (.4 * 1.4 / 2) + .6 * (2 * 3 / (3 * 4)), tolerance = 2e-14)
})

test_that("one-node Gauss-Jacobi quadrature integrates linear polynomials", {
  rule <- beta_mixture2_gauss_jacobi(1L, alpha = 1, beta = 2)
  expect_equal(rule$nodes, 1 / 5, tolerance = 1e-14)
  expect_equal(rule$weights, 4 / 3, tolerance = 1e-14)
  expect_equal(rule$total_mass, 4 / 3, tolerance = 1e-14)
})

test_that("Gauss-Jacobi quadrature rejects invalid shapes", {
  for (shape in list(-1, Inf, NA_real_, numeric(), c(0, 1))) {
    expect_error(beta_mixture2_gauss_jacobi(1L, shape, 0),
                 "finite and greater than -1", fixed = TRUE)
    expect_error(beta_mixture2_gauss_jacobi(1L, 0, shape),
                 "finite and greater than -1", fixed = TRUE)
  }
})

test_that("a uniform spherical profile at the center time reduces to a spherical cap", {
  radii <- matrix(c(0, 0.125, 0.25, 0.5, 1), nrow = 1L)
  profile <- spherical_time_profile_block(
    radii,
    rho = 0.3,
    center_s = 0.5,
    time_nodes = 0.5,
    time_weights = 1,
    coefficients = matrix(1)
  )
  cap_probability <- (1 - cos(pi * pmin(2 * radii, 1))) / 2
  expect_equal(profile, cap_probability, tolerance = 1e-14)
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
    derivative_mc_seed = 13L,
    optim_control = list(observed = list(maxit = 10L))
  )
  run <- function(data, ...) {
    spatial_warnings <- character()
    result <- withCallingHandlers(
      gof_test(data, "spherical_time_mixture", B = 3L, seed = 7L,
               control = control, ...),
      warning = function(w) {
        message <- conditionMessage(w)
        if (startsWith(message, "Observed spherical mixture spatial fit:")) {
          spatial_warnings <<- c(spatial_warnings, message)
          invokeRestart("muffleWarning")
        }
      }
    )
    code <- result$observed$theta_hat$gamma$opt$convergence
    expect_length(spatial_warnings, as.integer(code != 0L))
    result
  }
  from_list <- run(data)
  from_matrix <- run(cbind(data$x, data$s))

  expect_identical(from_list$bootstrap$used, "fast")
  expect_identical(from_matrix$bootstrap$used, "fast")
  for (stat in c("ks", "cvm")) {
    a <- from_list$bootstrap$statistics[[stat]]
    b <- from_matrix$bootstrap$statistics[[stat]]
    expect_length(a, 3L)
    expect_length(b, 3L)
    expect_true(all(is.finite(c(a, b))))
    expect_lt(
      max(abs(a - b)),
      1e-12
    )
    expect_lt(abs(from_list$inference[[stat]]$observed -
                  from_matrix$inference[[stat]]$observed), 1e-12)
    expect_identical(from_list$inference[[stat]]$p_value,
                     from_matrix$inference[[stat]]$p_value)
  }
})
