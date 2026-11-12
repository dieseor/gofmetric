det_vmf_strict_F <- function(xi, omega, t, distance_type = "geodesic") {
  threshold <- if (identical(distance_type, "geodesic")) cos(t) else 1 - t^2 / 2
  if (threshold <= -1) return(1)
  if (threshold >= 1) return(0)
  stats::integrate(
    function(s) vmf_projected_density_canonical(s, xi, omega)$density,
    lower = threshold,
    upper = 1,
    rel.tol = 1e-11,
    abs.tol = 1e-12,
    subdivisions = 2000L
  )$value
}

integral_profile_unit <- function(x) {
  x <- as.numeric(x)
  x / sqrt(sum(x^2))
}

legacy_vmf_direct_profile <- function(
    omega,
    mu,
    kappa,
    t_values,
    distance_type = "geodesic") {
  omega <- integral_profile_unit(omega)
  mu <- integral_profile_unit(mu)
  rho <- sum(mu * omega)
  q <- length(mu)

  vapply(t_values, function(t) {
    threshold <- if (identical(distance_type, "chordal")) {
      1 - t^2 / 2
    } else {
      cos(t)
    }

    density_T <- function(s) {
      log_c_q <- rotasym::c_vMF(
        p = q,
        kappa = kappa,
        log = TRUE
      )
      log_exp_term <- kappa * rho * s
      log_power_term <- ((q - 3) / 2) * log(1 - s^2)
      log_numerator <- log_c_q + log_exp_term + log_power_term
      kappa_term <- kappa * sqrt(
        (1 - s^2) * (1 - rho^2)
      )
      log_denominator <- rotasym::c_vMF(
        p = q - 1,
        kappa = kappa_term,
        log = TRUE
      )

      exp(log_numerator - log_denominator)
    }

    1 - stats::integrate(
      density_T,
      lower = -1 + 1e-8,
      upper = threshold,
      rel.tol = 1e-8,
      abs.tol = 1e-10
    )$value
  }, numeric(1))
}

test_that("vMF deterministic canonical derivative matches strict finite differences", {
  xi <- c(2.4, -0.7, 1.1)
  omega <- det_unit(c(0.2, 0.8, -0.3))
  for (configuration in list(
    list(t = 1.2, distance = "geodesic"),
    list(t = 1.0, distance = "chordal")
  )) {
    analytic <- vmf_profile_and_derivative_xi(
      omega,
      xi,
      configuration$t,
      configuration$distance,
      grid_size = 16385L
    )$derivative[1L, ]
    numerical <- det_componentwise_difference(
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

test_that("vMF b=0, parallel and antiparallel centers are stable", {
  mu <- det_unit(c(1, 2, -1))
  xi <- 5 * mu
  for (omega in list(mu, -mu)) {
    result <- vmf_profile_and_derivative_xi(
      omega,
      xi,
      c(0.4, 1.3),
      "geodesic",
      8193L
    )
    expect_equal(result$table$b, 0, tolerance = 2e-7)
    expect_true(all(is.finite(result$derivative)))
    numerical <- det_componentwise_difference(
      function(value) det_vmf_strict_F(value, omega, 1.3),
      xi
    )
    expect_lt(max(abs(result$derivative[2L, ] - numerical)), 1e-6)
  }
  expect_equal(
    vmf_profile_and_derivative_xi(mu, xi, c(pi, pi + 1), "geodesic")$derivative,
    matrix(0, 2L, 3L)
  )
  expect_equal(
    vmf_profile_and_derivative_xi(mu, xi, c(2, 2.1), "chordal")$derivative,
    matrix(0, 2L, 3L)
  )
})

test_that("vMF derivatives are rotation equivariant", {
  angle <- 0.7
  R <- matrix(c(
    cos(angle), -sin(angle), 0,
    sin(angle), cos(angle), 0,
    0, 0, 1
  ), 3L, 3L, byrow = TRUE)
  xi <- c(2.3, -0.4, 0.8)
  omega <- det_unit(c(0.2, 0.7, -0.1))
  original <- vmf_profile_and_derivative_xi(omega, xi, 1.1, "geodesic", 8193L)
  rotated <- vmf_profile_and_derivative_xi(
    drop(R %*% omega),
    drop(R %*% xi),
    1.1,
    "geodesic",
    8193L
  )
  expect_equal(rotated$F, original$F, tolerance = 2e-10)
  expect_equal(
    rotated$derivative[1L, ],
    drop(R %*% original$derivative[1L, ]),
    tolerance = 4e-8
  )
})

test_that("chordal half-width covers boundaries and clamps to the diameter", {
  expect_equal(s1_chordal_half_width(0), 0)
  expect_equal(s1_chordal_half_width(1), pi / 3)
  expect_equal(s1_chordal_half_width(2), pi)
  expect_equal(s1_chordal_half_width(c(-1, 3)), c(0, pi))
})

test_that("chordal events cover empty, full and intermediate circle arcs", {
  expect_identical(
    s1_event_segments_chordal(c(1, 0), 0),
    matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("start", "end")))
  )
  expect_equal(
    s1_event_segments_chordal(c(1, 0), 2),
    matrix(c(0, 2 * pi), ncol = 2, dimnames = list(NULL, c("start", "end")))
  )
  # Chord length 1 gives half-width pi/3 about angle pi/2.
  expect_equal(
    s1_event_segments_chordal(c(0, 1), 1),
    matrix(c(pi / 6, 5 * pi / 6), ncol = 2,
           dimnames = list(NULL, c("start", "end")))
  )
  # The same arc about angle 0 crosses the angular origin.
  expect_equal(
    s1_event_segments_chordal(c(1, 0), 1),
    rbind(c(0, pi / 3), c(5 * pi / 3, 2 * pi))
  )
})

test_that("shared vMF log normalizer agrees with rotasym", {
  for (q in c(2L, 5L)) {
    for (kappa in c(0.5, 2, 10)) {
      expect_equal(
        vmf_log_normalizing_constant_intrinsic(q, kappa),
        rotasym::c_vMF(p = q + 1L, kappa = kappa, log = TRUE),
        tolerance = 2e-12
      )
    }
  }
})

test_that("general vMF direct integral preserves the old S5 values", {
  mu <- integral_profile_unit(c(1, -0.4, 0.7, 0.2, -0.5, 0.9))
  omega <- integral_profile_unit(c(-0.3, 0.8, 0.1, -0.6, 0.4, 1.1))
  radii <- c(0.35, 0.9, 1.4, 2.1)

  for (kappa in c(2, 10)) {
    legacy <- legacy_vmf_direct_profile(
      omega = omega,
      mu = mu,
      kappa = kappa,
      t_values = radii,
      distance_type = "geodesic"
    )
    current <- theoretical_distance_profile_vmf(
      omega = omega,
      mu = mu,
      kappa = kappa,
      t_values = radii,
      distance_type = "geodesic"
    )

    expect_equal(current, legacy, tolerance = 2e-9)
  }
})

test_that("vMF S2 defaults to integral while tabulation remains explicit", {
  x <- rbind(
    integral_profile_unit(c(1, 0.2, -0.1)),
    integral_profile_unit(c(0.5, 0.8, 0.1)),
    integral_profile_unit(c(-0.2, 0.4, 1))
  )
  theta <- list(
    mu = integral_profile_unit(c(1, 0.3, -0.2)),
    kappa = 2
  )
  spec <- make_vmf_spec(distance_type = "geodesic")
  distances <- spec$distance_matrix(x, x, control = list())

  expect_null(spec$sample_profile_matrix_eval(
    data = x,
    distance_matrix = distances,
    theta = theta,
    control = list()
  ))

  expect_true(is.matrix(spec$sample_profile_matrix_eval(
    data = x,
    distance_matrix = distances,
    theta = theta,
    control = list(
      vmf_profile_method = "tabulated",
      vmf_profile_n_u = 257L
    )
  )))

  radii <- c(0.3, 0.8, 1.5)
  expect_equal(
    spec$profile_eval(x[1, ], radii, theta, control = list()),
    spec$profile_eval(
      x[1, ],
      radii,
      theta,
      control = list(vmf_profile_method = "integral")
    ),
    tolerance = 0
  )
})

test_that("weighted vMF estimator satisfies the resultant equation", {
  x <- rbind(
    c(1, 0, 0),
    c(1, 0, 0),
    c(0, 1, 0),
    c(0, 0, 1)
  )
  weights <- c(2, 1, 1, 1)

  spec <- make_vmf_spec(distance_type = "chordal", unknown_param = "xi")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = weights,
    null = list(type = "composite"),
    control = list()
  )

  prob_weights <- normalize_probability_weights(weights, n_expected = nrow(x))
  x_normalized <- normalize_vmf_data(x)
  resultant <- colSums(x_normalized * prob_weights)
  r_bar <- sqrt(sum(resultant^2))

  expect_equal(sum(theta_hat$mu^2), 1, tolerance = 1e-10)
  expect_true(is.finite(theta_hat$kappa))
  expect_equal(theta_hat$xi, theta_hat$kappa * theta_hat$mu, tolerance = 1e-10)
  expect_equal(A_q(theta_hat$kappa, q = 2), r_bar, tolerance = 1e-8)

  theta_simple <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "simple", theta = list(mu = c(1, 0, 0), kappa = 2)),
    control = list()
  )
  expect_equal(theta_simple$kappa, 2, tolerance = 1e-12)
  expect_equal(theta_simple$mu, c(1, 0, 0), tolerance = 1e-12)
})

test_that("vMF simple and composite wrappers run with both statistics", {
  set.seed(123)
  x <- rotasym::r_vMF(10, mu = c(1, 0, 0), kappa = 3)
  ks_grid <- list(
    omega_grid = generate_canonical_lattice(3, dim = 3),
    t_grid = c(0.35, 0.8)
  )

  result_simple <- multiplier_bootstrap_vmf(
    data = x,
    null = list(type = "simple", theta = list(mu = c(1, 0, 0), kappa = 3)),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 4,
    seed = 21,
    n_cores = 1,
    distance_type = "chordal"
  )

  expect_true(is.finite(result_simple$observed$theta_hat$kappa))
  expect_equal(length(result_simple$bootstrap$statistics$ks), 4)
  expect_equal(length(result_simple$bootstrap$statistics$cvm), 4)

  result_composite <- multiplier_bootstrap_vmf(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 4,
    seed = 22,
    n_cores = 1,
    distance_type = "chordal",
    unknown_param = "xi"
  )

  expect_true(is.finite(result_composite$observed$theta_hat$kappa))
  expect_equal(sum(result_composite$observed$theta_hat$mu^2), 1, tolerance = 1e-8)
  expect_equal(length(result_composite$bootstrap$statistics$ks), 4)
  expect_equal(length(result_composite$bootstrap$statistics$cvm), 4)
})

test_that("tabulated S2 vMF profile stays close to the exact integral", {
  validation <- validate_vmf_s2_grid_profile(
    n_checks = 30,
    kappa_values = c(0.5, 2),
    n_u = 4097L,
    distance_type = "geodesic",
    seed = 1
  )

  expect_true(validation[["max_error"]] < 5e-4)
  expect_true(validation[["q95_error"]] < 2e-4)
})

test_that("tabulated S2 vMF CvM matrix matches the exact row-wise profile closely", {
  set.seed(99)
  x <- rotasym::r_vMF(8, mu = c(1, 0, 0), kappa = 2)
  x <- normalize_vmf_data(x)
  theta <- list(mu = c(1, 0, 0), kappa = 2)
  distance_matrix <- acos(pmax(pmin(x %*% t(x), 1), -1))

  exact_matrix <- compute_theoretical_sample_profile_matrix(
    spec = make_vmf_spec(distance_type = "geodesic", unknown_param = "xi"),
    data = x,
    distance_matrix = distance_matrix,
    theta = theta,
    control = list(vmf_profile_method = "exact")
  )
  fast_matrix <- compute_theoretical_sample_profile_matrix(
    spec = make_vmf_spec(distance_type = "geodesic", unknown_param = "xi"),
    data = x,
    distance_matrix = distance_matrix,
    theta = theta,
    control = list(vmf_profile_method = "tabulated", vmf_profile_n_u = 4097L)
  )

  expect_true(max(abs(exact_matrix - fast_matrix)) < 5e-4)
})

test_that("vMF fast multiplier bootstrap runs and matches the observed statistic", {
  set.seed(777)
  x <- rotasym::r_vMF(12, mu = c(1, 0, 0), kappa = 2)
  ks_grid <- make_sample_unique_distance_ks_grid()

  result_old <- multiplier_bootstrap_vmf(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 4,
    seed = 901,
    n_cores = 1,
    distance_type = "geodesic",
    unknown_param = "xi",
    bootstrap_method = "reestimated",
    keep = list(observed_process = FALSE)
  )
  result_fast <- multiplier_bootstrap_vmf(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 4,
    seed = 901,
    n_cores = 1,
    distance_type = "geodesic",
    unknown_param = "xi",
    bootstrap_method = "fast_multiplier",
    keep = list(observed_process = FALSE),
    control = list(
      derivative_method = "score_mc",
      derivative_mc_size = 4000L,
      derivative_mc_seed = 902,
      fast_multiplier_cvm_block_size = 12L
    )
  )

  expect_equal(result_fast$observed$ks$statistic, result_old$observed$ks$statistic, tolerance = 1e-7)
  expect_equal(result_fast$observed$cvm$statistic, result_old$observed$cvm$statistic, tolerance = 1e-10)
  expect_equal(length(result_fast$bootstrap$statistics$ks), 4)
  expect_equal(length(result_fast$bootstrap$statistics$cvm), 4)
  expect_true(all(is.finite(result_fast$bootstrap$statistics$ks)))
  expect_true(all(is.finite(result_fast$bootstrap$statistics$cvm)))
  expect_identical(result_fast$diagnostics$bootstrap_method, "fast_multiplier")
  expect_identical(result_fast$diagnostics$derivative_method, "score_mc")
  expect_equal(result_fast$diagnostics$derivative_mc_size, 4000L)
})

test_that("vMF fast multiplier preparation has the expected dimensions and sign convention", {
  set.seed(778)
  x <- normalize_vmf_data(rotasym::r_vMF(9, mu = c(1, 0, 0), kappa = 2))
  theta_hat <- fit_vmf_theta(x, weights = NULL, null = list(type = "composite"))
  ks_grid <- list(
    omega_grid = generate_canonical_lattice(3, dim = 3),
    t_grid = c(0.4, 0.8)
  )
  ks_prep <- prepare_ks_observed_data(x, make_vmf_spec("geodesic", "xi"), theta_hat, ks_grid)
  cvm_prep <- prepare_cvm_observed_data(x, make_vmf_spec("geodesic", "xi"), theta_hat, control = list(vmf_profile_method = "tabulated"))
  prep <- spec_fast_multiplier_prepare(
    spec = make_vmf_spec("geodesic", "xi"),
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = list(
      derivative_method = "quadrature",
      derivative_mc_size = 3000L,
      derivative_mc_seed = 123L,
      fast_multiplier_store_paper_quantities = TRUE
    )
  )

  expect_equal(dim(prep$S_obs), c(nrow(x), 3))
  expect_equal(dim(prep$Vhat), c(3, 3))
  expect_equal(dim(prep$D_ks), c(nrow(ks_grid$omega_grid) * length(ks_grid$t_grid), 3))
  expect_equal(dim(prep$D_cvm), c(nrow(x) * nrow(x), 3))

  q <- length(theta_hat$mu) - 1L
  A_q_kappa <- A_q(theta_hat$kappa, q)
  scalar_coef <- 1 - A_q_kappa^2 - ((q + 1) * A_q_kappa / theta_hat$kappa)
  var_X <- (A_q_kappa / theta_hat$kappa) * diag(q + 1) + scalar_coef * outer(theta_hat$mu, theta_hat$mu)
  expect_equal(prep$Vhat, var_X, tolerance = 1e-8)
  expect_identical(prep$correction_representation, "score")
  expect_identical(prep$paper_Vhat_method, "analytic_expected_score_jacobian")
  expect_equal(prep$paper_Vhat, -prep$Vhat, tolerance = 1e-12)
  expect_equal(
    -prep$paper_score_obs %*% t(solve(prep$paper_Vhat)),
    prep$S_obs %*% solve(prep$Vhat),
    tolerance = 1e-12
  )

  correction_v <- prep$S_obs %*% solve(prep$Vhat) %*% t(prep$D_ks)
  correction_a <- -prep$S_obs %*% solve(dot_psi_xi(theta_hat$xi, q)) %*% t(prep$D_ks)
  expect_equal(correction_v, correction_a, tolerance = 1e-8)
})

test_that("vMF score-MC derivative sign agrees with a finite-difference sanity check", {
  theta_hat <- normalize_vmf_theta(list(mu = c(1, 0, 0), kappa = 2))
  ks_grid <- list(
    omega_grid = rbind(c(1, 0, 0)),
    t_grid = c(0.5)
  )
  x <- normalize_vmf_data(rotasym::r_vMF(8, mu = theta_hat$mu, kappa = theta_hat$kappa))
  ks_prep <- prepare_ks_observed_data(x, make_vmf_spec("geodesic", "xi"), theta_hat, ks_grid)
  prep <- spec_fast_multiplier_prepare(
    spec = make_vmf_spec("geodesic", "xi"),
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = NULL,
    control = list(
      derivative_method = "score_mc",
      derivative_mc_size = 30000L,
      derivative_mc_seed = 456L
    )
  )

  eps <- 1e-4
  for (j in 1:2) {
    xi_plus <- theta_hat$xi
    xi_minus <- theta_hat$xi
    xi_plus[j] <- xi_plus[j] + eps
    xi_minus[j] <- xi_minus[j] - eps
    theta_plus <- normalize_vmf_theta(xi_plus)
    theta_minus <- normalize_vmf_theta(xi_minus)
    fd_value <- (
      theoretical_distance_profile_vmf_s2_fast(ks_grid$omega_grid[1, ], theta_plus$mu, theta_plus$kappa, ks_grid$t_grid[1], "geodesic") -
        theoretical_distance_profile_vmf_s2_fast(ks_grid$omega_grid[1, ], theta_minus$mu, theta_minus$kappa, ks_grid$t_grid[1], "geodesic")
    ) / (2 * eps)
    expect_lt(abs(prep$D_ks[1, j] - fd_value), 0.08)
  }
})

test_that("the Legendre cutoff respects uniform and capped cases", {
  expect_identical(select_vmf_s2_legendre_l_max(0, min_l = 3L,
                                                max_l = 8L), 3L)
  expect_identical(select_vmf_s2_legendre_l_max(10, min_l = 1L,
                                                max_l = 2L,
                                                tail_tol = 1e-30), 2L)
  expect_error(select_vmf_s2_legendre_l_max(-1), "nonnegative")
})

test_that("S1 uniform angular CDF matches exact values", {
  cdf <- build_vmf_s1_cdf(c(1, 0), kappa = 0, n_grid = 101L)
  expect_equal(cdf$cdf, seq(0, 1, length.out = 101L), tolerance = 1e-12)
  expect_equal(evaluate_vmf_s1_cdf(pi, cdf), 0.5, tolerance = 1e-12)
})

test_that("fixed-kappa vMF MLE fits only the resultant direction", {
  set.seed(1401)
  x <- rotasym::r_vMF(80L, mu = c(1, 0, 0), kappa = 2)
  theta <- fit_vmf_fixed_kappa_theta(x, null = list(type = "composite", kappa = 2))
  expect_equal(theta$kappa, 2)
  expect_equal(sqrt(sum(theta$mu^2)), 1, tolerance = 1e-14)
  expect_equal(theta$mu, colSums(x) / sqrt(sum(colSums(x)^2)), tolerance = 1e-12)
  score <- vmf_fixed_kappa_score_matrix(x, theta)
  expect_identical(dim(score), c(80L, 2L))
  expect_lt(max(abs(colSums(score))), 1e-10)
})

test_that("fixed-kappa vMF tangent score has the stated Fisher information", {
  theta <- list(mu = c(1, 0, 0, 0, 0, 0), kappa = 1)
  basis <- vmf_fixed_kappa_tangent_basis(theta$mu)
  expect_equal(crossprod(basis), diag(5L), tolerance = 1e-12)
  expect_equal(drop(crossprod(theta$mu, basis)), rep(0, 5L), tolerance = 1e-12)
  information <- vmf_fixed_kappa_information(theta)
  expect_identical(dim(information), c(5L, 5L))
  expect_true(all(eigen(information, symmetric = TRUE, only.values = TRUE)$values > 0))
})

test_that("fixed-kappa vMF fast multiplier stays on the requested fused C++ path", {
  set.seed(1402)
  x <- rotasym::r_vMF(18L, mu = c(1, 0, 0), kappa = 1)
  fit <- multiplier_bootstrap_vmf_fixed_kappa(
    data = x, kappa = 1, null = list(type = "composite"),
    statistics = c("ks", "cvm"), ks_grid = make_sample_unique_distance_ks_grid(),
    B = 7L, seed = 1403L, n_cores = 1L, bootstrap_method = "fast_multiplier",
    keep = list(observed_process = FALSE, bootstrap_statistics = FALSE, bootstrap_thetas = FALSE),
    control = list(
      fast_multiplier_cvm_block_size = 5L,
      fast_multiplier_backend = "cpp", fast_multiplier_cpp_kernel = "contiguous_double",
      fast_multiplier_fuse_ks_cvm = TRUE, vmf_profile_method = "tabulated",
      vmf_profile_n_u = 257L
    ),
    distance_type = "geodesic", distance_profile_backend = "r",
    fast_multiplier_backend = "cpp", fast_multiplier_cpp_kernel = "contiguous_double",
    fuse_ks_cvm = TRUE
  )
  expect_identical(fit$diagnostics$effective_bootstrap_method, "fast_multiplier")
  expect_identical(fit$diagnostics$derivative_method, "quadrature")
  expect_identical(fit$diagnostics$fast_multiplier_backend_effective, "cpp")
  expect_identical(fit$diagnostics$fast_multiplier_cpp_kernel_effective, "contiguous_double")
  expect_true(isTRUE(fit$diagnostics$fast_multiplier_fuse_ks_cvm_effective))
})

test_that("simple fixed-kappa vMF uses the external concentration", {
  set.seed(1404)
  x <- rotasym::r_vMF(12L, mu = c(1, 0, 0), kappa = 2)
  run <- function(theta) multiplier_bootstrap_vmf_fixed_kappa(
    x, kappa = 2, null = list(type = "simple", theta = theta),
    B = 5L, seed = 1405L,
    keep = list(observed_process = FALSE, bootstrap_statistics = TRUE, bootstrap_thetas = FALSE)
  )
  simple <- run(list(mu = c(1, 0, 0)))
  redundant <- run(list(mu = c(1, 0, 0), kappa = 2))
  expect_equal(simple$diagnostics$fixed_kappa, 2)
  expect_identical(simple$diagnostics$effective_bootstrap_method, "reestimated")
  expect_true(is.finite(simple$inference$ks$p_value))
  expect_identical(simple$observed, redundant$observed)
  expect_identical(simple$bootstrap, redundant$bootstrap)
  expect_identical(simple$inference, redundant$inference)
  near <- run(list(mu = c(1, 0, 0), kappa = 2 + 1e-13))
  expect_identical(simple$observed, near$observed)
  expect_identical(simple$inference, near$inference)
  expect_error(run(list(mu = c(1, 0, 0), kappa = 3)),
               "theta\\$kappa.*inconsistent.*argument `kappa`")
})

test_that("vMF S2 Legendre coefficients recover the uniform case", {
  coeffs <- vmf_s2_legendre_coefficients(kappa = 0, l_max = 8L)

  expect_equal(coeffs[[1L]], 1, tolerance = 1e-15)
  expect_true(max(abs(coeffs[-1L])) < 1e-15)
})

test_that("vMF S2 Legendre scalar profile matches the exact integral closely", {
  mu <- c(0, 0, 1)
  omega <- c(sqrt(1 - 0.4^2), 0, 0.4)
  t_values <- seq(0, pi, length.out = 41)

  for (cfg in list(list(kappa = 0.5, l_max = 10L),
                   list(kappa = 2, l_max = 10L),
                   list(kappa = 10, l_max = 20L))) {
    exact <- theoretical_distance_profile_vmf_s2_fast(
      omega = omega,
      mu = mu,
      kappa = cfg$kappa,
      t_values = t_values,
      distance_type = "geodesic"
    )
    legendre <- distance_profile_vmf_s2_legendre(
      omega = omega,
      mu = mu,
      kappa = cfg$kappa,
      t_values = t_values,
      distance_type = "geodesic",
      l_max = cfg$l_max
    )

    expect_lt(max(abs(exact - legendre)), 5e-6)
  }
})

test_that("vMF S2 Legendre grid profile matches the tabulated route closely", {
  set.seed(123)
  mu <- c(0, 0, 1)
  omega_grid <- matrix(rnorm(30 * 3), ncol = 3)
  omega_grid <- omega_grid / sqrt(rowSums(omega_grid^2))
  t_grid <- seq(0, pi, length.out = 51)

  tabulated <- distance_profile_vmf_s2_grid(
    omega_grid = omega_grid,
    mu = mu,
    kappa = 10,
    t_grid = t_grid,
    distance_type = "geodesic",
    n_u = 4097L
  )
  legendre <- distance_profile_vmf_s2_legendre_grid(
    omega_grid = omega_grid,
    mu = mu,
    kappa = 10,
    t_grid = t_grid,
    distance_type = "geodesic",
    l_max = 20L
  )

  expect_lt(max(abs(tabulated - legendre)), 5e-6)
})

test_that("vMF model spec Legendre matrix evaluators agree with current routes", {
  if (!requireNamespace("rotasym", quietly = TRUE)) {
    skip("rotasym not installed")
  }

  set.seed(99)
  x <- rotasym::r_vMF(10, mu = c(1, 0, 0), kappa = 2)
  x <- normalize_vmf_data(x)
  theta <- list(mu = c(1, 0, 0), kappa = 2)
  spec <- make_vmf_spec(distance_type = "geodesic", unknown_param = "xi")
  omega_grid <- generate_canonical_lattice(8, dim = 3)
  t_grid <- seq(0.1, 2.8, length.out = 9)
  distance_matrix <- acos(pmax(pmin(x %*% t(x), 1), -1))

  tabulated_grid <- spec$profile_matrix_eval(
    omega_grid = omega_grid,
    t_grid = t_grid,
    theta = theta,
    control = list(vmf_profile_method = "tabulated", vmf_profile_n_u = 4097L)
  )
  legendre_grid <- spec$profile_matrix_eval(
    omega_grid = omega_grid,
    t_grid = t_grid,
    theta = theta,
    control = list(vmf_profile_method = "legendre", vmf_profile_l_max = 10L)
  )

  tabulated_cvm <- spec$sample_profile_matrix_eval(
    data = x,
    distance_matrix = distance_matrix,
    theta = theta,
    control = list(vmf_profile_method = "tabulated", vmf_profile_n_u = 4097L)
  )
  legendre_cvm <- spec$sample_profile_matrix_eval(
    data = x,
    distance_matrix = distance_matrix,
    theta = theta,
    control = list(vmf_profile_method = "legendre", vmf_profile_l_max = 10L)
  )

  expect_lt(max(abs(tabulated_grid - legendre_grid)), 5e-6)
  expect_lt(max(abs(tabulated_cvm - legendre_cvm)), 5e-6)
})
