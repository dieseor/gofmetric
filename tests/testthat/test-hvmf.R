det_hpoint <- function(rho, angle = 0, q = 2L) {
  spatial <- rep.int(0, q)
  spatial[[1L]] <- sinh(rho) * cos(angle)
  if (q >= 2L) spatial[[2L]] <- sinh(rho) * sin(angle)
  c(cosh(rho), spatial)
}

det_exact_hvmf_h2_sample <- function(n, mu, kappa) {
  z <- stats::rexp(n, rate = kappa)
  angle <- stats::runif(n, min = -pi, max = pi)
  base <- cbind(
    1 + z,
    sqrt(z * (z + 2)) * cos(angle),
    sqrt(z * (z + 2)) * sin(angle)
  )
  spatial <- mu[-1L]
  spatial_norm <- sqrt(sum(spatial^2))
  if (spatial_norm <= sqrt(.Machine$double.eps)) return(base)
  direction <- spatial / spatial_norm
  boost <- matrix(0, 3L, 3L)
  boost[1L, 1L] <- mu[[1L]]
  boost[1L, -1L] <- spatial
  boost[-1L, 1L] <- spatial
  boost[-1L, -1L] <- diag(2L) +
    (mu[[1L]] - 1) * tcrossprod(direction)
  base %*% t(boost)
}

det_hvmf_strict_F <- function(xi, omega, t) {
  kappa <- sqrt(-hvmf_minkowski_inner_product(xi, xi))
  a <- hvmf_minkowski_inner_product(xi, omega)
  b_sq <- profile_derivative_nonnegative_square(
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

hvmf_section6_mu <- function(q) {
  c(sqrt(2), 1, rep.int(0, q - 1L))
}

hvmf_spatial_direction <- function(x) {
  spatial <- x[, -1L, drop = FALSE]
  spatial / sqrt(rowSums(spatial^2))
}

vmf_mean_resultant_ratio <- function(lambda, q) {
  lambda <- as.numeric(lambda)
  output <- numeric(length(lambda))
  positive <- lambda > sqrt(.Machine$double.eps)
  output[positive] <- besselI(lambda[positive], nu = q / 2, expon.scaled = TRUE) /
    besselI(lambda[positive], nu = q / 2 - 1, expon.scaled = TRUE)
  output
}

hvmf_regularised_population_distance <- function(q,
                                                  kappa,
                                                  chi = asinh(1),
                                                  p_max = 0.999) {
  table <- hvmf_build_radial_quantile_table(
    q = q,
    kappa = kappa,
    chi = chi,
    p_max = p_max,
    probability_step = 0.01,
    upper = 3
  )
  probability <- seq(0, p_max, length.out = 2001L)
  interpolated_quantile <- stats::approx(
    x = table$base,
    y = table$quantile_values,
    xout = probability
  )$y
  true_cdf <- hvmf_radial_cdf(
    u = interpolated_quantile,
    q = q,
    kappa = kappa,
    chi = chi
  )

  max(abs(probability / p_max - true_cdf), 1 - p_max)
}

hvmf_hq_test_mu <- function(q) c(sqrt(2), 1, rep.int(0, q - 1L))

hvmf_hq_spatial_rotation <- function(q) {
  Q <- diag(q)
  Q[, 1L] <- 0
  Q[, 2L] <- 0
  Q[1L, 2L] <- 1
  Q[2L, 1L] <- -1
  Q
}

hvmf_hq_rotate <- function(x, Q) {
  if (is.null(dim(x))) x <- matrix(as.numeric(x), nrow = 1L)
  else x <- as.matrix(x)
  cbind(x[, 1L], x[, -1L, drop = FALSE] %*% Q)
}

hyperboloid_point <- function(chi, theta) {
  c(cosh(chi), sinh(chi) * cos(theta), sinh(chi) * sin(theta))
}

hvmf_polar_test_mu <- c(sqrt(2), 1 / sqrt(2), 1 / sqrt(2))

integral_profile_hpoint <- function(chi, angle = 0) {
  c(
    cosh(chi),
    sinh(chi) * cos(angle),
    sinh(chi) * sin(angle)
  )
}

test_that("HvMF deterministic canonical derivative matches strict finite differences", {
  mu <- det_hpoint(0.6, 0.4)
  xi <- 8 * mu
  omega <- det_hpoint(0.9, -0.3)
  analytic <- hvmf_profile_and_derivative_xi(
    omega,
    xi,
    1.1,
    grid_size = 16385L
  )$derivative[1L, ]
  numerical <- det_componentwise_difference(
    function(value) det_hvmf_strict_F(value, omega, 1.1),
    xi,
    relative_step = 2e-6
  )
  expect_equal(analytic, numerical, tolerance = 4e-7)
})

test_that("HvMF code score is the Euclidean-coordinate score for canonical xi", {
  q <- 2L
  xi <- 6 * det_hpoint(0.55, 0.3)
  x <- det_hpoint(0.8, -0.2)
  log_density <- function(value) {
    kappa <- sqrt(-hvmf_minkowski_inner_product(value, value))
    hvmf_log_normalizing_constant(q, kappa) +
      hvmf_minkowski_inner_product(x, value)
  }
  numerical_score <- det_componentwise_difference(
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
      drop(hvmf_canonical_score_matrix(matrix(x, nrow = 1L), plus)) -
        drop(hvmf_canonical_score_matrix(matrix(x, nrow = 1L), minus))
    ) / (2 * step)
  }, numeric(length(xi)))
  expect_equal(
    hvmf_canonical_information(xi),
    -numerical_score_jacobian,
    tolerance = 2e-8
  )
})

test_that("HvMF canonical score satisfies both information identities", {
  set.seed(7261)
  mu <- det_hpoint(0.45, -0.25)
  kappa <- 20
  xi <- kappa * mu
  sample <- det_exact_hvmf_h2_sample(30000L, mu = mu, kappa = kappa)
  score <- hvmf_canonical_score_matrix(sample, xi)
  information <- hvmf_canonical_information(xi)

  score_mean <- colMeans(score)
  score_mean_se <- sqrt(diag(information) / nrow(score))
  expect_true(all(abs(score_mean) <= 4.5 * score_mean_se))

  score_outer <- crossprod(score) / nrow(score)
  expect_lt(
    sqrt(sum((score_outer - information)^2)) /
      sqrt(sum(information^2)),
    0.08
  )

  score_jacobian <- fast_multiplier_numeric_jacobian(
    function(value) colMeans(hvmf_canonical_score_matrix(sample, value)),
    xi,
    step = pmax(1e-5, abs(xi) * 1e-6)
  )
  expect_equal(-score_jacobian, information, tolerance = 2e-8)

  mean_log_likelihood <- function(value) {
    value_kappa <- sqrt(-hvmf_minkowski_inner_product(value, value))
    hvmf_log_normalizing_constant(2L, value_kappa) +
      mean(sample %*% diag(c(-1, 1, 1)) %*% value)
  }
  p <- length(xi)
  step <- pmax(2e-4, abs(xi) * 2e-5)
  f0 <- mean_log_likelihood(xi)
  hessian <- matrix(0, p, p)
  for (j in seq_len(p)) {
    delta <- rep.int(0, p)
    delta[[j]] <- step[[j]]
    hessian[j, j] <- (
      mean_log_likelihood(xi + delta) - 2 * f0 +
        mean_log_likelihood(xi - delta)
    ) / step[[j]]^2
    if (j < p) {
      for (k in (j + 1L):p) {
        delta_k <- rep.int(0, p)
        delta_k[[k]] <- step[[k]]
        hessian[j, k] <- (
          mean_log_likelihood(xi + delta + delta_k) -
            mean_log_likelihood(xi + delta - delta_k) -
            mean_log_likelihood(xi - delta + delta_k) +
            mean_log_likelihood(xi - delta - delta_k)
        ) / (4 * step[[j]] * step[[k]])
        hessian[k, j] <- hessian[j, k]
      }
    }
  }
  expect_equal(-hessian, information, tolerance = 2e-5)
})

test_that("deterministic derivatives equal the integrated conditional score", {
  xi <- c(2.1, -0.4, 0.8)
  omega <- det_unit(c(0.3, 0.7, -0.2))
  t <- 1.15
  q <- length(xi) - 1L
  kappa <- sqrt(sum(xi^2))
  mu <- xi / kappa
  a <- sum(xi * omega)
  b <- sqrt(max(kappa^2 - a^2, 0))
  threshold <- cos(t)
  score_integral <- vapply(seq_along(xi), function(j) {
    stats::integrate(function(s) {
      projected <- vmf_projected_density_canonical(s, xi, omega)
      C <- projected$one_minus_s2 *
        profile_derivative_bessel_ratio_over_argument(projected$u, q)
      conditional_mean_j <- (s - a * C) * omega[[j]] + C * xi[[j]]
      projected$density *
        (conditional_mean_j - A_q(kappa, q) * mu[[j]])
    }, threshold, 1, rel.tol = 1e-10, abs.tol = 1e-12)$value
  }, numeric(1))
  deterministic <- vmf_profile_and_derivative_xi(
    omega,
    xi,
    t,
    "geodesic",
    16385L
  )$derivative[1L, ]
  expect_equal(deterministic, score_integral, tolerance = 3e-7)

  h_mu <- det_hpoint(0.55, 0.2)
  h_xi <- 7 * h_mu
  h_omega <- det_hpoint(0.8, -0.4)
  h_t <- 1.05
  h_q <- length(h_xi) - 1L
  h_kappa <- 7
  h_a <- hvmf_minkowski_inner_product(h_xi, h_omega)
  h_b <- sqrt(max(h_a^2 - h_kappa^2, 0))
  B_value <- hvmf_mean_resultant_ratio(h_q, h_kappa)
  J <- diag(c(-1, rep.int(1, h_q)))
  h_score_integral <- vapply(seq_along(h_xi), function(j) {
    stats::integrate(function(r) {
      chi <- asinh(h_b / h_kappa)
      density <- hvmf_radial_density(r, h_q, h_kappa, chi)
      u <- h_b * sinh(r)
      D <- sinh(r)^2 *
        profile_derivative_bessel_ratio_over_argument(u, h_q)
      conditional_mean_j <-
        (cosh(r) + h_a * D) * h_omega[[j]] + D * h_xi[[j]]
      sign_j <- if (j == 1L) -1 else 1
      density * sign_j * (conditional_mean_j - B_value * h_mu[[j]])
    }, 0, h_t, rel.tol = 1e-10, abs.tol = 1e-12)$value
  }, numeric(1))
  h_deterministic <- hvmf_profile_and_derivative_xi(
    h_omega,
    h_xi,
    h_t,
    16385L
  )$derivative[1L, ]
  expect_equal(h_deterministic, h_score_integral, tolerance = 4e-7)
})

test_that("H2 omega=mu has the exact radial profile and radial derivative", {
  kappa <- 5
  mu <- det_hpoint(0.7, -0.2)
  xi <- kappa * mu
  t <- c(0.2, 0.7, 1.2)
  result <- hvmf_profile_and_derivative_xi(mu, xi, t, grid_size = 16385L)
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
  mu <- det_hpoint(0.45, 0.1)
  xi <- 20 * mu
  exact <- hvmf_profile_and_derivative_xi(mu, xi, c(0.3, 0.8), 8193L)
  near <- hvmf_profile_and_derivative_xi(
    det_hpoint(0.45 + 1e-8, 0.1),
    xi,
    c(0.3, 0.8),
    8193L
  )
  expect_true(all(is.finite(exact$derivative)))
  expect_true(all(is.finite(near$derivative)))
  expect_lt(max(abs(exact$F - near$F)), 2e-6)
  expect_lt(max(abs(exact$derivative - near$derivative)), 3e-5)
})

test_that("projected densities integrate to one and complete derivatives vanish", {
  xi <- c(2.2, -0.5, 0.9)
  omega <- det_unit(c(0.1, 0.8, 0.4))
  vmf_mass <- stats::integrate(
    function(s) vmf_projected_density_canonical(s, xi, omega)$density,
    -1,
    1,
    rel.tol = 1e-10,
    abs.tol = 1e-12
  )$value
  expect_equal(vmf_mass, 1, tolerance = 2e-9)
  expect_equal(
    unname(vmf_profile_and_derivative_xi(
      omega,
      xi,
      pi,
      "geodesic"
    )$derivative),
    matrix(0, 1L, 3L)
  )

  h_mu <- det_hpoint(0.6, 0.3)
  h_omega <- det_hpoint(0.9, -0.1)
  h_kappa <- 12
  chi <- acosh(-hvmf_minkowski_inner_product(h_mu, h_omega))
  h_mass <- stats::integrate(
    function(r) hvmf_radial_density(r, 2L, h_kappa, chi),
    0,
    Inf,
    rel.tol = 2e-9,
    abs.tol = 1e-11,
    subdivisions = 2000L
  )$value
  expect_equal(h_mass, 1, tolerance = 2e-7)
  expect_equal(
    unname(hvmf_profile_and_derivative_xi(
      h_omega,
      h_kappa * h_mu,
      Inf
    )$derivative),
    matrix(0, 1L, 3L)
  )
})

test_that("HvMF derivatives are Lorentz equivariant", {
  phi <- 0.35
  L <- diag(3L)
  L[1:2, 1:2] <- matrix(c(
    cosh(phi), sinh(phi),
    sinh(phi), cosh(phi)
  ), 2L, 2L, byrow = TRUE)
  J <- diag(c(-1, 1, 1))
  expect_equal(t(L) %*% J %*% L, J, tolerance = 2e-14)

  mu <- det_hpoint(0.55, 0.4)
  omega <- det_hpoint(0.8, -0.2)
  xi <- 9 * mu
  original <- hvmf_profile_and_derivative_xi(omega, xi, 1.0, 8193L)
  transformed <- hvmf_profile_and_derivative_xi(
    drop(L %*% omega),
    drop(L %*% xi),
    1.0,
    8193L
  )
  expect_equal(transformed$F, original$F, tolerance = 3e-9)
  expect_equal(
    transformed$derivative[1L, ],
    drop(solve(t(L), original$derivative[1L, ])),
    tolerance = 7e-8
  )
})

test_that("paper-scale concentrations and dimensions remain finite", {
  vmf_cases <- list(
    list(q = 2L, kappa = 0.5),
    list(q = 2L, kappa = 5),
    list(q = 9L, kappa = 10)
  )
  for (case in vmf_cases) {
    mu <- c(1, rep.int(0, case$q))
    omega <- det_unit(c(0.8, 0.6, rep.int(0, case$q - 1L)))
    result <- vmf_profile_and_derivative_xi(
      omega,
      case$kappa * mu,
      c(0.3, 0.8, 1.4),
      "geodesic",
      4097L
    )
    expect_true(all(is.finite(c(result$F, result$derivative))))
  }

  for (case in list(
    list(q = 2L, kappa = 50),
    list(q = 2L, kappa = 200),
    list(q = 10L, kappa = 10)
  )) {
    mu <- c(1, rep.int(0, case$q))
    omega <- det_hpoint(0.6, 0.2, q = case$q)
    result <- hvmf_profile_and_derivative_xi(
      omega,
      case$kappa * mu,
      c(0.3, 0.7, 1.1),
      4097L
    )
    expect_true(all(is.finite(c(result$F, result$derivative))))
    expect_true(all(result$F >= 0 & result$F <= 1))
  }
})

test_that("fast multiplier keeps score_mc and supports quadrature end to end", {
  set.seed(731)
  x <- rotasym::r_vMF(14, mu = c(1, 0, 0), kappa = 3)
  default_prep <- prepare_vmf_fast_multiplier(
    data = x,
    theta_hat = normalize_vmf_theta(compute_mle_xi(x)),
    spec = make_vmf_spec("geodesic", "xi"),
    control = list(),
    distance_type = "geodesic"
  )
  expect_identical(default_prep$derivative_method, "quadrature")

  common <- list(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 3L,
    seed = 732L,
    bootstrap_method = "fast_multiplier",
    distance_type = "geodesic",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = FALSE
    )
  )
  deterministic <- do.call(multiplier_bootstrap_vmf, c(
    common,
    list(control = list(
      derivative_method = "quadrature",
      vmf_profile_n_u = 513L
    ))
  ))
  monte_carlo <- do.call(multiplier_bootstrap_vmf, c(
    common,
    list(control = list(
      derivative_method = "score_mc",
      derivative_mc_size = 200L,
      derivative_mc_seed = 733L
    ))
  ))
  expect_identical(deterministic$diagnostics$derivative_method, "quadrature")
  expect_identical(monte_carlo$diagnostics$derivative_method, "score_mc")
  expect_warning(
    legacy <- do.call(multiplier_bootstrap_vmf, c(
      common,
      list(control = list(
        derivative_mc_size = 200L,
        derivative_mc_seed = 733L
      ))
    )),
    "legacy.*selecting `quadrature`"
  )
  expect_identical(legacy$diagnostics$derivative_method_effective, "quadrature")
  expect_identical(
    legacy$diagnostics$derivative_method_selection_source,
    "model_default_legacy_mc_controls_ignored"
  )
  expect_identical(
    deterministic$diagnostics$fast_ks_mode,
    "sample_points_unique_distances_streamed"
  )
  expect_true(all(is.finite(c(
    deterministic$inference$ks$p_value,
    deterministic$inference$cvm$p_value,
    monte_carlo$inference$ks$p_value,
    monte_carlo$inference$cvm$p_value
  ))))

  h_mu <- det_hpoint(0.5, 0.1)
  h_data <- rhvmf_h2_polar(14, h_mu, 8)
  h_default_prep <- prepare_hvmf_fast_multiplier(
    spec = make_hvmf_spec(),
    data = h_data,
    theta_hat = hvmf_mle_h2(h_data),
    control = list()
  )
  expect_identical(h_default_prep$derivative_method, "quadrature")
  h_result <- multiplier_bootstrap_hvmf(
    data = h_data,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 3L,
    seed = 734L,
    bootstrap_method = "fast_multiplier",
    fast_multiplier_backend = "r",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = FALSE
    ),
    control = list(
      derivative_method = "quadrature",
      hvmf_profile_n_y = 513L
    )
  )
  expect_identical(h_result$diagnostics$derivative_method, "quadrature")
  expect_warning(
    h_legacy <- multiplier_bootstrap_hvmf(
      data = h_data,
      null = list(type = "composite"),
      statistics = "ks",
      ks_grid = make_sample_unique_distance_ks_grid(),
      B = 3L,
      seed = 735L,
      bootstrap_method = "fast_multiplier",
      fast_multiplier_backend = "r",
      keep = list(
        observed_process = FALSE,
        bootstrap_statistics = TRUE,
        bootstrap_thetas = FALSE
      ),
      control = list(
        derivative_mc_size = 200L,
        derivative_mc_seed = 736L
      )
    ),
    "legacy.*selecting `quadrature`"
  )
  expect_identical(h_legacy$diagnostics$derivative_method_effective, "quadrature")
  expect_identical(
    h_legacy$diagnostics$derivative_method_selection_source,
    "model_default_legacy_mc_controls_ignored"
  )
  expect_identical(
    h_result$diagnostics$fast_cvm_mode,
    "sample_points_unique_distances_sorted_rows"
  )
})

test_that("HvMF score_mc retains its historical parametrizations exactly", {
  check_case <- function(q, data_seed, derivative_seed) {
    mu <- if (q == 2L) {
      det_hpoint(0.4, 0)
    } else {
      c(sqrt(2), 1, rep.int(0, q - 1L))
    }
    kappa <- if (q == 2L) 3 else 10
    set.seed(data_seed)
    data <- rhvmf_polar(24L, mu = mu, kappa = kappa)
    spec <- make_hvmf_spec(unknown_param = "both")
    theta_hat <- fit_hvmf_theta(
      data,
      null = list(type = "composite")
    )
    prep <- prepare_hvmf_fast_multiplier(
      spec = spec,
      data = data,
      theta_hat = theta_hat,
      control = list(
        derivative_method = "score_mc",
        derivative_mc_size = 80L,
        derivative_mc_seed = derivative_seed
      )
    )

    if (q == 2L) {
      par0 <- c(theta_hat$chi, theta_hat$theta, theta_hat$kappa)
      state_from_par <- function(par) {
        normalize_hvmf_theta(list(
          mu = c(
            cosh(par[[1L]]),
            sinh(par[[1L]]) * cos(par[[2L]]),
            sinh(par[[1L]]) * sin(par[[2L]])
          ),
          kappa = par[[3L]]
        ))
      }
      historical_score <- function(sample, par) {
        state <- state_from_par(par)
        dmu_dchi <- c(
          sinh(state$chi),
          cosh(state$chi) * cos(state$theta),
          cosh(state$chi) * sin(state$theta)
        )
        dmu_dtheta <- c(
          0,
          -sinh(state$chi) * sin(state$theta),
          sinh(state$chi) * cos(state$theta)
        )
        cbind(
          state$kappa * apply(sample, 1L, function(row) {
            minkowski_inner_product(row, dmu_dchi)
          }),
          state$kappa * apply(sample, 1L, function(row) {
            minkowski_inner_product(row, dmu_dtheta)
          }),
          1 / state$kappa + 1 + apply(sample, 1L, function(row) {
            minkowski_inner_product(row, state$mu)
          })
        )
      }
      set.seed(derivative_seed)
      state <- state_from_par(par0)
      auxiliary <- rhvmf_h2_polar(
        80L,
        mu = state$mu,
        kappa = state$kappa
      )
    } else {
      par0 <- c(theta_hat$mu[-1L], log(theta_hat$kappa))
      state_from_par <- function(par) {
        hvmf_hq_theta_from_coordinates(par, q = q)
      }
      historical_score <- function(sample, par) {
        state <- state_from_par(par)
        eta <- state$mu[-1L]
        mu0 <- state$mu[[1L]]
        minkowski_mu <- -sample[, 1L] * mu0 +
          rowSums(
            sample[, -1L, drop = FALSE] *
              rep(eta, each = nrow(sample))
          )
        cbind(
          state$kappa * (
            sample[, -1L, drop = FALSE] -
              tcrossprod(sample[, 1L], eta / mu0)
          ),
          state$kappa * (
            hvmf_mean_resultant_ratio(q, state$kappa) +
              minkowski_mu
          )
        )
      }
      set.seed(derivative_seed)
      state <- state_from_par(par0)
      auxiliary <- rhvmf_polar(
        80L,
        mu = state$mu,
        kappa = state$kappa
      )
    }

    expected_observed_score <- historical_score(data, par0)
    expected_auxiliary_score <- historical_score(auxiliary, par0)
    expect_identical(
      unname(prep$S_obs),
      unname(expected_observed_score)
    )
    expect_identical(
      unname(prep$Psi_aux),
      unname(expected_auxiliary_score)
    )
    expect_identical(
      unname(prep$Vhat),
      unname(
        crossprod(expected_auxiliary_score) /
          nrow(expected_auxiliary_score)
      )
    )
  }

  check_case(q = 2L, data_seed = 88101L, derivative_seed = 88102L)
  check_case(q = 10L, data_seed = 88201L, derivative_seed = 88202L)
})

test_that("the historical HvMF null sampler does not draw unused signs", {
  global_environment <- globalenv()
  had_sample_binding <- exists(
    "sample",
    envir = global_environment,
    inherits = FALSE
  )
  if (had_sample_binding) {
    previous_sample_binding <- get(
      "sample",
      envir = global_environment,
      inherits = FALSE
    )
  }
  on.exit({
    if (had_sample_binding) {
      assign(
        "sample",
        previous_sample_binding,
        envir = global_environment
      )
    } else if (exists(
      "sample",
      envir = global_environment,
      inherits = FALSE
    )) {
      rm("sample", envir = global_environment)
    }
  }, add = TRUE)
  assign(
    "sample",
    function(...) stop("unused sign draw"),
    envir = global_environment
  )

  set.seed(88301L)
  expect_no_error(
    rhvmf_polar(
      8L,
      mu = det_hpoint(0.4, 0),
      kappa = 3
    )
  )
})

test_that("hyperbolic distance rejects invalid vector dimensions", {
  for (inputs in list(list(c(1, 0), c(1, 0, 0)),
                      list(c(1, 0, 0), c(1, 0, 0, 0)),
                      list(c(1, 0), c(1, 0, 0, 0)))) {
    expect_error(
      hyperbolic_geodesic_distance_h2(inputs[[1L]], inputs[[2L]]),
      "`x` and `y` must both have length 3.", fixed = TRUE
    )
  }
})

test_that("the default HvMF polar cutoff is 0.999", {
  expect_equal(formals(hvmf_build_radial_quantile_table)$p_max, 0.999)
  expect_equal(formals(rhvmf_polar)$p_max, 0.999)
  expect_equal(formals(rhvmf_angular_mixture)$p_max, 0.999)
})

test_that("general polar sampler returns samples on H^2 and H^10", {
  for (q in c(2L, 10L)) {
    set.seed(2100 + q)
    x <- rhvmf_polar(
      n = 40,
      mu = hvmf_section6_mu(q),
      kappa = q
    )

    expect_equal(dim(x), c(40, q + 1L))
    expect_true(all(x[, 1L] > 0))
    minkowski_norm <- -x[, 1L]^2 + rowSums(x[, -1L, drop = FALSE]^2)
    expect_lt(max(abs(minkowski_norm + 1)), 1e-8)
  }
})

test_that("H2 wrappers are exactly compatible with the general sampler", {
  mu <- c(sqrt(2), 1 / sqrt(2), 1 / sqrt(2))

  set.seed(2201)
  general_null <- rhvmf_polar(30, mu = mu, kappa = 5)
  set.seed(2201)
  legacy_null <- rhvmf_h2_polar(30, mu = mu, kappa = 5)
  expect_equal(legacy_null, general_null, tolerance = 0)

  set.seed(2202)
  general_alternative <- rhvmf_angular_mixture(
    30,
    mu = mu,
    kappa = 5,
    delta = 0.2
  )
  set.seed(2202)
  legacy_alternative <- rhvmf_h2_angular_mixture(
    30,
    mu = mu,
    kappa = 5,
    delta = 0.2
  )
  expect_equal(legacy_alternative, general_alternative, tolerance = 0)
})

test_that("zero angular displacement reproduces the general null sampler", {
  mu <- hvmf_section6_mu(10L)

  set.seed(2301)
  null_sample <- rhvmf_polar(25, mu = mu, kappa = 10)
  set.seed(2301)
  zero_displacement <- rhvmf_angular_mixture(
    25,
    mu = mu,
    kappa = 10,
    delta = 0
  )

  expect_equal(zero_displacement, null_sample, tolerance = 0)
})

test_that("general sampler validates dimension, concentration, and tangent", {
  mu10 <- hvmf_section6_mu(10L)

  expect_error(rhvmf_polar(5, mu = c(1, 0), kappa = 1), "q \\+ 1")
  expect_error(rhvmf_polar(5, mu = mu10, kappa = 0), "strictly positive")
  expect_error(
    rhvmf_polar(5, mu = c(2, rep(0, 10)), kappa = 1),
    "<x, x>_M = -1"
  )
  expect_error(
    rhvmf_angular_mixture(5, mu = mu10, kappa = 10, delta = 0.2),
    "tangent.*required"
  )
  expect_error(
    rhvmf_angular_mixture(
      5,
      mu = mu10,
      kappa = 10,
      delta = 0.2,
      tangent = c(1, rep(0, 9))
    ),
    "nonzero component orthogonal"
  )
})

test_that("general HvMF MLE and tabulated profiles work in H^10", {
  q <- 10L
  mu <- hvmf_section6_mu(q)
  set.seed(2401)
  x <- rhvmf_polar(180L, mu = mu, kappa = 10)
  fit <- hvmf_mle_hq(x)

  expect_identical(fit$q, q)
  expect_true(is.finite(fit$kappa) && fit$kappa > 0)
  expect_lt(abs(hvmf_minkowski_inner_product(fit$mu, fit$mu) + 1), 1e-8)

  radii <- seq(0, 2, length.out = 17L)
  omega <- c(1, rep.int(0, q))
  chi <- acosh(-hvmf_minkowski_inner_product(mu, omega))
  tabulated <- hvmf_distance_profile_tabulated(
    radii, q = q, kappa = 10, chi = chi, grid_size = 4097L
  )
  direct <- hvmf_radial_cdf(radii, q = q, kappa = 10, chi = chi)
  expect_lt(max(abs(tabulated - direct)), 5e-4)
})

test_that("general q=2 radial density equals the legacy closed form", {
  kappa <- 3
  chi <- asinh(1)
  u <- seq(0.05, 2.8, length.out = 100L)
  lambda <- kappa * sinh(chi) * sinh(u)
  legacy_density <-
    kappa * exp(kappa) * sinh(u) *
    exp(-kappa * cosh(chi) * cosh(u)) *
    besselI(lambda, nu = 0)

  expect_equal(
    hvmf_radial_density(u, q = 2, kappa = kappa, chi = chi),
    legacy_density,
    tolerance = 1e-11
  )
})

test_that("radial and mean-projection densities integrate to one", {
  for (configuration in list(
    list(q = 2L, kappa = 2),
    list(q = 2L, kappa = 3),
    list(q = 10L, kappa = 10),
    list(q = 10L, kappa = 15)
  )) {
    radial_mass <- stats::integrate(
      hvmf_radial_density,
      lower = 0,
      upper = Inf,
      q = configuration$q,
      kappa = configuration$kappa,
      chi = asinh(1),
      rel.tol = 1e-8
    )$value
    projection_mass <- stats::integrate(
      hvmf_mean_projection_density,
      lower = 1,
      upper = Inf,
      q = configuration$q,
      kappa = configuration$kappa,
      rel.tol = 1e-8
    )$value

    expect_equal(radial_mass, 1, tolerance = 1e-7)
    expect_equal(projection_mass, 1, tolerance = 1e-7)
  }
})

test_that("H2 mean projection density is the shifted exponential density", {
  y <- seq(1, 5, length.out = 100L)
  kappa <- 2.5

  expect_equal(
    hvmf_mean_projection_density(y, q = 2, kappa = kappa),
    kappa * exp(-kappa * (y - 1)),
    tolerance = 1e-12
  )
})

test_that("regularisation and interpolation stay within 0.015 of the true radial CDF", {
  configurations <- list(
    list(q = 2L, kappa = 2),
    list(q = 2L, kappa = 3),
    list(q = 10L, kappa = 10),
    list(q = 10L, kappa = 15)
  )

  distances <- vapply(configurations, function(configuration) {
    hvmf_regularised_population_distance(
      q = configuration$q,
      kappa = configuration$kappa
    )
  }, numeric(1))

  expect_true(all(distances <= 0.015), info = paste(distances, collapse = ", "))
})

test_that("radial quantile builder expands an insufficient initial bracket", {
  table <- hvmf_build_radial_quantile_table(
    q = 2,
    kappa = 2,
    chi = asinh(1),
    upper = 0.5
  )

  expect_gt(attr(table, "upper"), 0.5)
  expect_equal(tail(table$base, 1L), 0.999)
  expect_equal(nrow(table), 101L)
})

test_that("conditional vMF first moment is correct in H^10", {
  q <- 10L
  kappa <- 15
  mu <- hvmf_section6_mu(q)
  mean_direction <- c(1, rep.int(0, q - 1L))

  set.seed(2401)
  x <- rhvmf_polar(1800, mu = mu, kappa = kappa)
  u <- acosh(x[, 1L])
  angular <- hvmf_spatial_direction(x)
  lambda <- kappa * sinh(asinh(1)) * sinh(u)
  expected_resultant <- vmf_mean_resultant_ratio(lambda, q)

  expect_lt(
    abs(mean(angular %*% mean_direction) - mean(expected_resultant)),
    0.035
  )
  expect_lt(max(abs(colMeans(angular[, -1L, drop = FALSE]))), 0.035)
})

test_that("H10 angular mixture has the prescribed symmetric first moment", {
  q <- 10L
  kappa <- 15
  delta <- pi / 5
  mu <- hvmf_section6_mu(q)
  mean_direction <- c(1, rep.int(0, q - 1L))
  tangent <- c(0, 1, rep.int(0, q - 2L))

  set.seed(2501)
  x <- rhvmf_angular_mixture(
    2400,
    mu = mu,
    kappa = kappa,
    delta = delta,
    tangent = tangent
  )
  u <- acosh(x[, 1L])
  angular <- hvmf_spatial_direction(x)
  lambda <- kappa * sinh(asinh(1)) * sinh(u)
  expected_resultant <- vmf_mean_resultant_ratio(lambda, q)

  expect_lt(
    abs(mean(angular %*% mean_direction) -
          mean(expected_resultant * cos(delta))),
    0.035
  )
  expect_lt(abs(mean(angular %*% tangent)), 0.035)
  expect_lt(max(abs(colMeans(angular[, -(1:2), drop = FALSE]))), 0.035)
})

test_that("quantile cache is isolated across intrinsic dimensions", {
  set.seed(2601)
  x2 <- rhvmf_polar(8, mu = hvmf_section6_mu(2L), kappa = 10)
  set.seed(2602)
  x10 <- rhvmf_polar(8, mu = hvmf_section6_mu(10L), kappa = 10)

  expect_equal(ncol(x2), 3L)
  expect_equal(ncol(x10), 11L)
  expect_true(all(is.finite(x2)))
  expect_true(all(is.finite(x10)))
})

test_that("general MLE reduces exactly to the established H2 MLE", {
  set.seed(3101)
  x <- rhvmf_polar(80, mu = c(sqrt(2), 1 / sqrt(2), 1 / sqrt(2)), kappa = 3)
  legacy <- hvmf_mle_h2(x)
  general <- hvmf_mle_hq(x)

  expect_equal(general$mu, legacy$mu, tolerance = 0)
  expect_equal(general$kappa, legacy$kappa, tolerance = 0)
  expect_equal(general$R, legacy$R, tolerance = 0)
})

test_that("general HvMF MLE respects integer weights and solves all score equations", {
  q <- 10L
  set.seed(3102)
  x <- rhvmf_polar(32, mu = hvmf_hq_test_mu(q), kappa = 10)
  weights <- rep(c(1, 2), length.out = nrow(x))
  weighted <- hvmf_mle_hq(x, weights = weights)
  replicated <- hvmf_mle_hq(x[rep(seq_len(nrow(x)), weights), , drop = FALSE])

  expect_equal(weighted$mu, replicated$mu, tolerance = 1e-10)
  expect_equal(weighted$kappa, replicated$kappa, tolerance = 1e-9)

  spec <- make_hvmf_spec(unknown_param = "both")
  prep <- prepare_hvmf_hq_fast_multiplier(
    spec = spec,
    data = x,
    theta_hat = hvmf_mle_hq(x),
    control = list(
      derivative_method = "score_mc", derivative_mc_size = 80L,
      derivative_mc_seed = 3103L
    )
  )
  expect_lt(max(abs(colSums(prep$S_obs))), 2e-7)
  expect_true(all(is.finite(prep$Vhat)))
  expect_gt(rcond(prep$Vhat), 1e-12)
})

test_that("Hq distances and fitted parameters are invariant under spatial rotations", {
  q <- 10L
  Q <- hvmf_hq_spatial_rotation(q)
  set.seed(3104)
  x <- rhvmf_polar(70, mu = hvmf_hq_test_mu(q), kappa = 10)
  x_rotated <- hvmf_hq_rotate(x, Q)

  expect_equal(
    hvmf_distance_matrix_hq(x[1:15, , drop = FALSE], x[16:35, , drop = FALSE]),
    hvmf_distance_matrix_hq(x_rotated[1:15, , drop = FALSE], x_rotated[16:35, , drop = FALSE]),
    tolerance = 1e-10
  )
  fit <- hvmf_mle_hq(x)
  fit_rotated <- hvmf_mle_hq(x_rotated)
  expect_equal(fit_rotated$mu, as.numeric(hvmf_hq_rotate(fit$mu, Q)), tolerance = 1e-10)
  expect_equal(fit_rotated$kappa, fit$kappa, tolerance = 1e-10)
})

test_that("Hq geodesic distances have the defining scalar-product form", {
  q <- 10L
  set.seed(31041)
  x <- rhvmf_polar(8, mu = hvmf_hq_test_mu(q), kappa = 10)
  distances <- hvmf_distance_matrix_hq(x, x)
  manual <- outer(seq_len(nrow(x)), seq_len(nrow(x)), Vectorize(function(i, j) {
    acosh(max(-hvmf_minkowski_inner_product(x[i, ], x[j, ]), 1))
  }))

  expect_equal(distances, manual, tolerance = 5e-8)
  expect_equal(diag(distances), rep(0, nrow(x)), tolerance = 5e-8)
  expect_equal(distances, t(distances), tolerance = 5e-8)
})

test_that("general HvMF score agrees with numerical differentiation in H10", {
  q <- 10L
  set.seed(31042)
  x <- rhvmf_polar(1, mu = hvmf_hq_test_mu(q), kappa = 10)
  eta <- hvmf_hq_test_mu(q)[-1L]
  par <- c(eta, log(10))
  log_density <- function(par) {
    theta <- hvmf_hq_theta_from_coordinates(par, q)
    hvmf_log_normalizing_constant(q, theta$kappa) +
      theta$kappa * hvmf_minkowski_inner_product(x[1L, ], theta$mu)
  }
  numerical <- vapply(seq_along(par), function(j) {
    step <- 1e-6 * max(1, abs(par[[j]]))
    plus <- minus <- par
    plus[[j]] <- plus[[j]] + step
    minus[[j]] <- minus[[j]] - step
    (log_density(plus) - log_density(minus)) / (2 * step)
  }, numeric(1))
  theta <- hvmf_hq_theta_from_coordinates(par, q)
  analytic <- c(
    theta$kappa * (x[1L, -1L] - x[1L, 1L] * eta / theta$mu[[1L]]),
    theta$kappa * (hvmf_mean_resultant_ratio(q, theta$kappa) +
      hvmf_minkowski_inner_product(x[1L, ], theta$mu))
  )

  expect_equal(analytic, numerical, tolerance = 2e-6)
})

test_that("general distance profiles agree with direct radial integration", {
  radii <- seq(0, 2.5, length.out = 31L)
  for (configuration in list(
    list(q = 2L, kappa = 2),
    list(q = 2L, kappa = 3),
    list(q = 10L, kappa = 10),
    list(q = 10L, kappa = 15)
  )) {
    q <- configuration$q
    mu <- hvmf_hq_test_mu(q)
    omega <- c(1, rep.int(0, q))
    chi <- acosh(-hvmf_minkowski_inner_product(mu, omega))
    profile <- hvmf_distance_profile_hq(
      omega, mu, configuration$kappa, radii, grid_size = 4097L
    )
    direct <- hvmf_radial_cdf(radii, q, configuration$kappa, chi)

    expect_true(all(profile >= 0 & profile <= 1))
    expect_true(all(diff(profile) >= -1e-12))
    expect_lt(max(abs(profile - direct)), 5e-4)
  }
})

test_that("the H5 model adapter uses adaptive radial integration", {
  q <- 5L
  mu <- hvmf_hq_test_mu(q)
  omega <- c(1, rep.int(0, q))
  radii <- seq(0.05, 2.5, length.out = 13L)
  theta <- list(mu = mu, kappa = 5)
  spec <- make_hvmf_spec(unknown_param = "both")

  direct <- hvmf_distance_profile_hq_integral(
    omega = omega, mu = mu, kappa = theta$kappa, t_values = radii
  )
  profile_small_grid <- spec$profile_eval(
    omega, radii, theta, control = list(hvmf_profile_n_y = 17L)
  )
  profile_large_grid <- spec$profile_eval(
    omega, radii, theta, control = list(hvmf_profile_n_y = 16385L)
  )

  expect_equal(profile_small_grid, direct, tolerance = 1e-12)
  expect_equal(profile_large_grid, direct, tolerance = 1e-12)
  expect_null(spec$sample_profile_matrix_eval(
    data = rbind(mu, omega), distance_matrix = matrix(radii[1:4], nrow = 2L),
    theta = theta, control = list(hvmf_profile_n_y = 17L)
  ))
})

test_that("integral is the default profile method beyond H5", {
  q <- 10L
  mu <- hvmf_hq_test_mu(q)
  omega <- c(1, rep.int(0, q))
  radii <- seq(0.05, 2.5, length.out = 9L)
  theta <- list(mu = mu, kappa = 10)
  spec <- make_hvmf_spec(unknown_param = "both")

  direct <- hvmf_distance_profile_hq_integral(
    omega = omega,
    mu = mu,
    kappa = theta$kappa,
    t_values = radii
  )

  default_profile <- spec$profile_eval(
    omega,
    radii,
    theta,
    control = list(hvmf_profile_n_y = 17L)
  )
  explicit_integral <- spec$profile_eval(
    omega,
    radii,
    theta,
    control = list(
      hvmf_profile_method = "integral",
      hvmf_profile_n_y = 17L
    )
  )
  explicit_exact <- spec$profile_eval(
    omega,
    radii,
    theta,
    control = list(
      hvmf_profile_method = "exact",
      hvmf_profile_n_y = 17L
    )
  )

  expect_equal(default_profile, direct, tolerance = 1e-12)
  expect_equal(explicit_integral, direct, tolerance = 1e-12)
  expect_equal(explicit_exact, direct, tolerance = 1e-12)

  distance_matrix <- matrix(radii[1:4], nrow = 2L)
  data <- rbind(mu, omega)

  expect_null(spec$sample_profile_matrix_eval(
    data = data,
    distance_matrix = distance_matrix,
    theta = theta,
    control = list()
  ))

  # The old non-H5 tabulated route remains available when explicitly requested.
  expected_tabulated <- hvmf_distance_profile_hq(
    omega = omega,
    mu = mu,
    kappa = theta$kappa,
    t_values = radii,
    grid_size = 257L
  )
  actual_tabulated <- spec$profile_eval(
    omega,
    radii,
    theta,
    control = list(
      hvmf_profile_method = "tabulated",
      hvmf_profile_n_y = 257L
    )
  )
  expect_equal(actual_tabulated, expected_tabulated, tolerance = 0)

  expect_true(is.matrix(spec$sample_profile_matrix_eval(
    data = data,
    distance_matrix = distance_matrix,
    theta = theta,
    control = list(
      hvmf_profile_method = "tabulated",
      hvmf_profile_n_y = 257L
    )
  )))
})

test_that("the direct Hq profile has the general radial-density formula", {
  for (configuration in list(
    list(q = 2L, kappa = 2), list(q = 5L, kappa = 5)
  )) {
    q <- configuration$q
    mu <- hvmf_hq_test_mu(q)
    omega <- c(1, rep.int(0, q))
    chi <- acosh(-hvmf_minkowski_inner_product(mu, omega))
    radii <- seq(0.1, 2.5, length.out = 7L)
    direct <- hvmf_distance_profile_hq_integral(
      omega, mu, configuration$kappa, radii
    )
    radial <- hvmf_radial_cdf(
      radii, q = q, kappa = configuration$kappa, chi = chi
    )
    expect_equal(direct, radial, tolerance = 1e-12)
    expect_true(all(diff(direct) >= 0))
    expect_true(all(direct > 0 & direct < 1))
  }
})

test_that("the general radial profile density is normalized beyond H2", {
  for (configuration in list(
    list(q = 2L, kappa = 2, chi = asinh(1)),
    list(q = 5L, kappa = 5, chi = asinh(1)),
    list(q = 5L, kappa = 10, chi = 0.4)
  )) {
    integral <- stats::integrate(
      hvmf_radial_density, lower = 0, upper = Inf,
      q = configuration$q, kappa = configuration$kappa,
      chi = configuration$chi, rel.tol = 1e-9, abs.tol = 1e-11
    )
    expect_equal(integral$value, 1, tolerance = 2e-8)
    expect_lt(integral$abs.error, 1e-7)
  }
})

test_that("H5 integral profiles support the quadrature fast-multiplier path", {
  q <- 5L
  set.seed(31045)
  x <- rhvmf_polar(8, mu = hvmf_hq_test_mu(q), kappa = 5)
  result <- multiplier_bootstrap_hvmf(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 9L,
    n_cores = 1L,
    seed = 31046L,
    bootstrap_method = "fast_multiplier",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = FALSE,
      bootstrap_thetas = FALSE
    ),
    control = list(
      derivative_method = "quadrature",
      hvmf_profile_n_y = 1025L,
      hvmf_derivative_n_y = 1025L,
      fast_multiplier_cvm_block_size = 8L,
      fast_multiplier_backend = "cpp",
      fast_multiplier_cpp_kernel = "contiguous_double",
      fast_multiplier_fuse_ks_cvm = TRUE
    )
  )

  expect_identical(result$diagnostics$derivative_method_effective, "quadrature")
  expect_identical(result$diagnostics$fast_multiplier_backend_effective, "cpp")
  expect_true(result$diagnostics$fast_multiplier_fuse_ks_cvm_effective)
  expect_true(all(c(
    result$inference$ks$p_value,
    result$inference$cvm$p_value
  ) >= 0 & c(
    result$inference$ks$p_value,
    result$inference$cvm$p_value
  ) <= 1))
})

test_that("generic H2 profile agrees with the established exact H2 profile", {
  mu <- c(sqrt(2), 1 / sqrt(2), 1 / sqrt(2))
  omega <- c(1, 0, 0)
  radii <- seq(0.05, 2.5, length.out = 21L)
  generic <- hvmf_distance_profile_hq(
    omega, mu, kappa = 3, t_values = radii, grid_size = 8193L
  )
  established <- theoretical_distance_profile_hvmf(
    omega, mu, kappa = 3, t_values = radii
  )

  expect_equal(generic, established, tolerance = 6e-4)

  direct <- hvmf_distance_profile_hq_integral(
    omega, mu, kappa = 3, t_values = radii
  )
  expect_equal(direct, established, tolerance = 2e-6)
})

test_that("H10 fast multiplier agrees with the reestimated observed statistics", {
  q <- 10L
  set.seed(3105)
  x <- rhvmf_polar(30, mu = hvmf_hq_test_mu(q), kappa = 10)
  common <- list(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 29L,
    alpha = 0.05,
    n_cores = 1L,
    seed = 3106L,
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = FALSE,
      bootstrap_thetas = FALSE
    ),
    control = list(
      derivative_method = "score_mc", derivative_mc_size = 100L,
      derivative_mc_seed = 3107L, fast_multiplier_cvm_block_size = 25L,
      hvmf_profile_method = "tabulated", hvmf_profile_n_y = 1025L
    ),
    unknown_param = "both"
  )
  fast <- do.call(multiplier_bootstrap_hvmf, c(
    common,
    list(
      bootstrap_method = "fast_multiplier", fast_multiplier_backend = "cpp",
      fuse_ks_cvm = TRUE, cache_block_corrections = "auto"
    )
  ))
  reestimated <- do.call(multiplier_bootstrap_hvmf, c(
    common, list(bootstrap_method = "reestimated")
  ))

  expect_identical(fast$diagnostics$effective_bootstrap_method, "fast_multiplier")
  expect_identical(fast$diagnostics$fast_multiplier_backend_effective, "cpp")
  expect_true(fast$diagnostics$fast_multiplier_fuse_ks_cvm_effective)
  expect_equal(fast$inference$ks$observed, reestimated$inference$ks$observed, tolerance = 1e-10)
  expect_equal(fast$inference$cvm$observed, reestimated$inference$cvm$observed, tolerance = 1e-10)
  expect_true(all(c(
    fast$inference$ks$p_value, fast$inference$cvm$p_value,
    reestimated$inference$ks$p_value, reestimated$inference$cvm$p_value
  ) >= 0 & c(
    fast$inference$ks$p_value, fast$inference$cvm$p_value,
    reestimated$inference$ks$p_value, reestimated$inference$cvm$p_value
  ) <= 1))
})

test_that("HvMF H^2 MLE matches the closed-form unweighted formula", {
  data <- rbind(
    hyperboloid_point(0.7, 0.1),
    hyperboloid_point(0.9, 0.5),
    hyperboloid_point(1.1, -0.3),
    hyperboloid_point(0.8, 0.9)
  )

  fit <- hvmf_mle_h2(data)

  S <- colSums(data)
  R <- sqrt(-minkowski_inner_product(S, S))
  xi_hat <- S / R
  kappa_hat <- nrow(data) / (R - nrow(data))

  expect_equal(fit$xi, xi_hat, tolerance = 1e-12)
  expect_equal(fit$mu, xi_hat, tolerance = 1e-12)
  expect_equal(fit$kappa, kappa_hat, tolerance = 1e-12)
  expect_equal(fit$R, R, tolerance = 1e-12)
  expect_equal(fit$W, nrow(data), tolerance = 1e-12)
  expect_equal(fit$xi_inner, -1, tolerance = 1e-10)
  expect_true(fit$xi[1] > 0)
})

test_that("HvMF H^2 weighted MLE matches the closed-form weighted formula", {
  data <- rbind(
    hyperboloid_point(0.6, -0.2),
    hyperboloid_point(0.8, 0.4),
    hyperboloid_point(1.0, 0.7),
    hyperboloid_point(0.9, -0.5)
  )
  weights <- c(0.5, 2, 1.5, 3)

  fit <- hvmf_mle_h2(data, weights = weights)

  W <- sum(weights)
  S_w <- colSums(data * weights)
  R_w <- sqrt(-minkowski_inner_product(S_w, S_w))
  xi_hat_w <- S_w / R_w
  kappa_hat_w <- W / (R_w - W)

  expect_equal(fit$xi, xi_hat_w, tolerance = 1e-12)
  expect_equal(fit$kappa, kappa_hat_w, tolerance = 1e-12)
  expect_equal(fit$R, R_w, tolerance = 1e-12)
  expect_equal(fit$W, W, tolerance = 1e-12)
  expect_equal(fit$xi_inner, -1, tolerance = 1e-10)

  fit_rescaled <- hvmf_mle_h2(data, weights = 10 * weights)
  expect_equal(fit_rescaled$xi, fit$xi, tolerance = 1e-12)
  expect_equal(fit_rescaled$kappa, fit$kappa, tolerance = 1e-12)
})

test_that("HvMF H^2 MLE rejects degenerate and invalid inputs", {
  x <- hyperboloid_point(0.75, 0.3)
  degenerate_data <- rbind(x, x, x)

  expect_error(
    hvmf_mle_h2(degenerate_data),
    "Degenerate or near-degenerate HvMF MLE"
  )

  invalid_data <- rbind(
    hyperboloid_point(0.75, 0.3),
    c(2, 0, 0)
  )
  expect_error(
    hvmf_mle_h2(invalid_data),
    "<x, x>_M = -1"
  )

  valid_data <- rbind(
    hyperboloid_point(0.7, 0.1),
    hyperboloid_point(0.9, 0.5)
  )
  expect_error(
    hvmf_mle_h2(valid_data, weights = c(1, -1)),
    "finite and nonnegative"
  )
})

test_that("HvMF normalization and closed-form weighted fit are consistent", {
  data <- rbind(
    hyperboloid_point(0.7, 0.1),
    hyperboloid_point(0.9, 0.5),
    hyperboloid_point(1.1, -0.3),
    hyperboloid_point(0.8, 0.9)
  )
  weights <- c(0.5, 2, 1.5, 3)

  normalized_data <- normalize_hvmf_data(data)
  expect_equal(normalized_data, data, tolerance = 1e-12)

  theta <- normalize_hvmf_theta(list(mu = data[1, ], kappa = 7))
  expect_equal(theta$mu, data[1, ], tolerance = 1e-12)
  expect_equal(theta$kappa, 7, tolerance = 1e-12)
  expect_equal(minkowski_inner_product(theta$mu, theta$mu), -1, tolerance = 1e-10)

  fit <- fit_hvmf_theta(
    data = data,
    weights = weights,
    null = list(type = "composite")
  )
  manual <- hvmf_mle_h2(data, weights = weights)

  expect_equal(fit$mu, manual$mu, tolerance = 1e-12)
  expect_equal(fit$kappa, manual$kappa, tolerance = 1e-12)
  expect_equal(minkowski_inner_product(fit$mu, fit$mu), -1, tolerance = 1e-10)
})

test_that("HvMF distance helper and model spec use the hyperbolic geodesic distance", {
  omega_grid <- rbind(
    hyperboloid_point(0.6, 0.0),
    hyperboloid_point(0.8, 0.6)
  )
  data <- rbind(
    hyperboloid_point(0.7, 0.1),
    hyperboloid_point(0.9, 0.5),
    hyperboloid_point(1.0, -0.2)
  )

  helper_distances <- hvmf_distance_matrix(omega_grid, data)
  expect_equal(dim(helper_distances), c(2, 3))
  expect_equal(
    helper_distances[1, 1],
    hyperbolic_geodesic_distance_h2(omega_grid[1, ], data[1, ]),
    tolerance = 1e-12
  )

  spec <- make_hvmf_spec()
  spec_distances <- spec$distance_matrix(data, omega_grid, control = list())
  expect_equal(dim(spec_distances), c(3, 2))
  expect_equal(spec_distances, t(helper_distances), tolerance = 1e-12)
})

test_that("HvMF composite bootstrap runs through the generic infrastructure", {
  data <- rbind(
    hyperboloid_point(0.7, 0.1),
    hyperboloid_point(0.9, 0.5),
    hyperboloid_point(1.1, -0.3),
    hyperboloid_point(0.8, 0.9)
  )

  result <- multiplier_bootstrap_gof(
    data = data,
    spec = make_hvmf_spec(),
    null = list(type = "composite"),
    statistics = "cvm",
    B = 2,
    seed = 123,
    n_cores = 1,
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE
    )
  )

  expect_true(is.list(result$observed$theta_hat))
  expect_true(all(is.finite(result$observed$theta_hat$mu)))
  expect_true(is.finite(result$observed$theta_hat$kappa))
  expect_true(result$observed$theta_hat$kappa > 0)
  expect_length(result$bootstrap$statistics$cvm, 2)
  expect_true(all(is.finite(result$bootstrap$statistics$cvm)))
  expect_true(result$inference$cvm$p_value >= 0 && result$inference$cvm$p_value <= 1)
})

test_that("HvMF tabulated CvM matrix matches the exact matrix closely for kappa=50", {
  data <- rbind(
    hyperboloid_point(0.55, -0.1),
    hyperboloid_point(0.70, 0.25),
    hyperboloid_point(0.85, -0.35),
    hyperboloid_point(0.95, 0.60),
    hyperboloid_point(0.65, 1.05),
    hyperboloid_point(1.05, -0.75)
  )
  theta <- hvmf_mle_h2(data)
  theta$kappa <- 50

  spec <- make_hvmf_spec()
  distance_matrix <- spec$distance_matrix(data, data, control = list())

  exact_matrix <- compute_theoretical_sample_profile_matrix(
    spec = spec,
    data = data,
    distance_matrix = distance_matrix,
    theta = theta,
    control = list(hvmf_profile_method = "exact")
  )
  fast_matrix <- compute_theoretical_sample_profile_matrix(
    spec = spec,
    data = data,
    distance_matrix = distance_matrix,
    theta = theta,
    control = list(hvmf_profile_method = "tabulated", hvmf_profile_n_y = 4097L)
  )

  expect_true(max(abs(exact_matrix - fast_matrix)) < 1e-3)
})

test_that("HvMF tabulated CvM matrix matches the exact matrix closely for kappa=200", {
  data <- rbind(
    hyperboloid_point(0.55, -0.1),
    hyperboloid_point(0.70, 0.25),
    hyperboloid_point(0.85, -0.35),
    hyperboloid_point(0.95, 0.60),
    hyperboloid_point(0.65, 1.05),
    hyperboloid_point(1.05, -0.75)
  )
  theta <- hvmf_mle_h2(data)
  theta$kappa <- 200

  spec <- make_hvmf_spec()
  distance_matrix <- spec$distance_matrix(data, data, control = list())

  exact_matrix <- compute_theoretical_sample_profile_matrix(
    spec = spec,
    data = data,
    distance_matrix = distance_matrix,
    theta = theta,
    control = list(hvmf_profile_method = "exact")
  )
  fast_matrix <- compute_theoretical_sample_profile_matrix(
    spec = spec,
    data = data,
    distance_matrix = distance_matrix,
    theta = theta,
    control = list(hvmf_profile_method = "tabulated", hvmf_profile_n_y = 4097L)
  )

  expect_true(max(abs(exact_matrix - fast_matrix)) < 1e-3)
})

test_that("HvMF spline tabulation stays close to the legacy linear interpolation", {
  data <- rbind(
    hyperboloid_point(0.55, -0.1),
    hyperboloid_point(0.70, 0.25),
    hyperboloid_point(0.85, -0.35),
    hyperboloid_point(0.95, 0.60),
    hyperboloid_point(0.65, 1.05),
    hyperboloid_point(1.05, -0.75)
  )
  theta <- hvmf_mle_h2(data)
  theta$kappa <- 80

  spec <- make_hvmf_spec()
  distance_matrix <- spec$distance_matrix(data, data, control = list())

  spline_matrix <- hvmf_cvm_profile_matrix_tabulated(
    data = data,
    theta = theta,
    grid_size = 4097L,
    distance_matrix = distance_matrix
  )
  linear_matrix <- hvmf_cvm_profile_matrix_tabulated_linear(
    data = data,
    theta = theta,
    grid_size = 4097L,
    distance_matrix = distance_matrix
  )

  expect_lt(max(abs(spline_matrix - linear_matrix)), 2e-4)
})

test_that("polar HvMF sampler returns the requested H2 sample", {
  set.seed(1001)
  x <- rhvmf_h2_polar(25, mu = hvmf_polar_test_mu, kappa = 5)

  expect_equal(dim(x), c(25, 3))
  expect_true(all(x[, 1] > 0))
  expect_lt(max(abs(-x[, 1]^2 + rowSums(x[, -1, drop = FALSE]^2) + 1)), 1e-8)
})

test_that("delta zero reproduces the polar null sampler", {
  set.seed(1002)
  x0 <- rhvmf_h2_polar(12, mu = hvmf_polar_test_mu, kappa = 25)
  set.seed(1002)
  x_delta0 <- rhvmf_h2_angular_mixture(12, mu = hvmf_polar_test_mu, kappa = 25, delta = 0)

  expect_equal(x_delta0, x0, tolerance = 0)
})

test_that("angular mixture preserves the polar radial regularisation", {
  set.seed(1003)
  x0 <- rhvmf_h2_polar(300, mu = hvmf_polar_test_mu, kappa = 25)
  set.seed(1004)
  x1 <- rhvmf_h2_angular_mixture(300, mu = hvmf_polar_test_mu, kappa = 25, delta = 0.1)

  u0 <- acosh(x0[, 1])
  u1 <- acosh(x1[, 1])
  expect_gt(stats::ks.test(u0, u1)$p.value, 1e-4)
})

test_that("angular mixture has the prescribed first conditional moment", {
  set.seed(1005)
  kappa <- 25
  delta <- 0.1
  x <- rhvmf_h2_angular_mixture(1000, mu = hvmf_polar_test_mu, kappa = kappa, delta = delta)
  u <- acosh(x[, 1])
  phi <- atan2(x[, 3], x[, 2])
  theta <- pi / 4
  lambda <- kappa * sinh(acosh(sqrt(2))) * sinh(u)
  a1 <- besselI(lambda, nu = 1, expon.scaled = TRUE) / besselI(lambda, nu = 0, expon.scaled = TRUE)

  observed_cos <- mean(cos(phi - theta))
  expected_cos <- mean(a1 * cos(delta))
  expect_lt(abs(observed_cos - expected_cos), 0.08)
  expect_lt(abs(mean(sin(phi - theta))), 0.08)
})

test_that("polar HvMF samples yield finite MLEs", {
  set.seed(1006)
  x <- rhvmf_h2_polar(100, mu = hvmf_polar_test_mu, kappa = 5)
  fit <- hvmf_mle_h2(x)

  expect_true(all(is.finite(fit$mu)))
  expect_true(is.finite(fit$kappa) && fit$kappa > 0)
  expect_lt(abs(-fit$mu[[1]]^2 + sum(fit$mu[-1]^2) + 1), 1e-8)
})

test_that("HvMF H2 defaults to integral while tabulation remains explicit", {
  x <- rbind(
    integral_profile_hpoint(0.5, -0.2),
    integral_profile_hpoint(0.8, 0.4),
    integral_profile_hpoint(1.0, -0.5)
  )
  theta <- list(
    mu = integral_profile_hpoint(0.7, 0.1),
    kappa = 4
  )
  spec <- make_hvmf_spec(unknown_param = "both")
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
      hvmf_profile_method = "tabulated",
      hvmf_profile_n_y = 257L
    )
  )))

  radii <- c(0.2, 0.7, 1.2)
  default_profile <- spec$profile_eval(
    x[1, ],
    radii,
    theta,
    control = list()
  )
  explicit_integral <- spec$profile_eval(
    x[1, ],
    radii,
    theta,
    control = list(hvmf_profile_method = "integral")
  )

  expect_equal(default_profile, explicit_integral, tolerance = 0)
})

test_that("HvMF tabulated projection CDF brackets the supplied grid", {
  tab <- hvmf_tabulate_projection_cdf_h2(alpha = 1.2, kappa = 3,
                                          y_max = 2, grid = c(1.2, 1.6))
  expect_equal(tab$y, c(1, 1.2, 1.6, 2))
  expect_identical(tab$cdf[[1L]], 0)
  expect_true(all(diff(tab$cdf) >= 0))
  expect_true(all(tab$cdf <= 1))
})
