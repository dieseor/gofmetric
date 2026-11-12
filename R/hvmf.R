
normalize_hvmf_data <- function(data, control = list()) {
  tol <- as.numeric(control$hvmf_tol %||% 1e-10)
  normalize_hvmf_hq_data(data, tol = tol)
}


normalize_hvmf_theta <- function(theta, control = list()) {
  tol <- as.numeric(control$hvmf_tol %||% 1e-10)

  if (!is.list(theta)) {
    stop("HvMF theta must be a list containing `mu` and `kappa`.")
  }

  mu <- theta$mu
  kappa <- as.numeric(theta$kappa)

  mu_matrix <- normalize_hvmf_hq_data(mu, tol = tol)
  mu <- as.numeric(mu_matrix[1L, , drop = TRUE])
  q <- length(mu) - 1L

  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("HvMF theta requires a strictly positive finite scalar `kappa`.")
  }

  sinh_chi <- sqrt(sum(mu[-1L]^2))
  chi <- asinh(sinh_chi)
  output <- list(
    xi = kappa * mu,
    mu = mu,
    kappa = kappa,
    chi = chi,
    sinh_chi = sinh_chi,
    spatial_direction = if (sinh_chi > sqrt(.Machine$double.eps)) {
      mu[-1L] / sinh_chi
    } else {
      c(1, rep.int(0, q - 1L))
    },
    q = q
  )
  if (q == 2L) {
    theta_angle <- atan2(mu[[3L]], mu[[2L]])
    output$theta <- theta_angle
    output$theta_deg <- (theta_angle * 180 / pi) %% 360
  }
  output
}


fit_hvmf_theta <- function(data,
                           weights = NULL,
                           null,
                           unknown_param = "both",
                           control = list()) {
  x <- normalize_hvmf_data(data, control)

  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least the field `type`.")
  }

  if (identical(null$type, "simple")) {
    return(normalize_hvmf_theta(null$theta, control = control))
  }

  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }

  if (!is.null(unknown_param) && !identical(unknown_param, "both")) {
    stop("The HvMF adapter currently supports only `unknown_param = 'both'`.")
  }

  tol <- as.numeric(control$hvmf_tol %||% 1e-10)
  fit <- hvmf_mle_hq(x, weights = weights, tol = tol)

  normalize_hvmf_theta(
    list(mu = fit$mu, kappa = fit$kappa),
    control = control
  )
}


hvmf_hq_theta_from_coordinates <- function(par, q, control = list()) {
  par <- as.numeric(par)
  if (length(par) != q + 1L || any(!is.finite(par))) {
    stop("General HvMF coordinates must have length q + 1.")
  }
  eta <- par[seq_len(q)]
  kappa <- exp(par[[q + 1L]])
  mu <- c(sqrt(1 + sum(eta^2)), eta)
  normalize_hvmf_theta(list(mu = mu, kappa = kappa), control = control)
}


prepare_hvmf_hq_fast_multiplier <- function(spec,
                                             data,
                                             theta_hat,
                                             ks_prep = NULL,
                                             cvm_prep = NULL,
                                             control = list(),
                                             unknown_param = "both") {
  if (!identical(unknown_param, "both")) {
    stop("The fast HvMF multiplier bootstrap currently supports only `unknown_param = 'both'`.")
  }
  x <- normalize_hvmf_data(data, control)
  theta_hat <- normalize_hvmf_theta(theta_hat, control = control)
  q <- theta_hat$q
  eta_hat <- theta_hat$mu[-1L]
  par0 <- c(eta_hat, log(theta_hat$kappa))

  state_from_par <- function(par) {
    hvmf_hq_theta_from_coordinates(par, q = q, control = control)
  }
  score_matrix_fn <- function(sample, par) {
    theta_state <- state_from_par(par)
    sample <- normalize_hvmf_data(sample, control)
    eta <- theta_state$mu[-1L]
    mu0 <- theta_state$mu[[1L]]
    kappa <- theta_state$kappa
    minkowski_mu <- -sample[, 1L] * mu0 +
      rowSums(sample[, -1L, drop = FALSE] * rep(eta, each = nrow(sample)))
    location_score <- kappa * (
      sample[, -1L, drop = FALSE] - tcrossprod(sample[, 1L], eta / mu0)
    )
    kappa_score <- kappa * (
      hvmf_mean_resultant_ratio(q, kappa) + minkowski_mu
    )
    cbind(location_score, kappa_score)
  }
  sample_fn <- function(n_aux, par) {
    theta_state <- state_from_par(par)
    rhvmf_polar(n_aux, mu = theta_state$mu, kappa = theta_state$kappa)
  }

  prepare_fast_multiplier_score_model(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control,
    par0 = par0,
    score_matrix_fn = score_matrix_fn,
    sample_fn = sample_fn
  )
}


prepare_hvmf_quadrature_fast_multiplier <- function(spec,
                                                    data,
                                                    theta_hat,
                                                    ks_prep = NULL,
                                                    cvm_prep = NULL,
                                                    control = list(),
                                                    unknown_param = "both") {
  if (!identical(unknown_param, "both")) {
    stop("The fast HvMF multiplier bootstrap currently supports only `unknown_param = 'both'`.")
  }

  x <- normalize_hvmf_data(data, control)
  theta_hat <- normalize_hvmf_theta(theta_hat, control = control)
  q <- theta_hat$q
  p <- q + 1L
  xi_hat <- theta_hat$xi
  S_obs <- hvmf_canonical_score_matrix(x, xi = xi_hat)

  evaluate_derivative <- function(omega, thresholds) {
    hvmf_profile_and_derivative_xi(
      omega = omega,
      xi = xi_hat,
      t_values = thresholds,
      grid_size = as.integer(
        control$hvmf_derivative_n_y %||%
          control$hvmf_profile_n_y %||%
          control$hvmf_profile_grid_size %||%
          4097L
      )
    )$derivative
  }

  grid_size <- as.integer(
    control$hvmf_derivative_n_y %||%
      control$hvmf_profile_n_y %||%
      control$hvmf_profile_grid_size %||%
      4097L
  )
  D_ks <- if (is.null(ks_prep)) {
    NULL
  } else if (identical(
    ks_prep$ks_grid_mode %||% "fixed",
    "sample_points_unique_distances"
  )) {
    centers <- normalize_hvmf_data(ks_prep$omega_grid, control)
    list(
      mode = "sample_points_unique_distances",
      derivative_sorted = profile_derivative_stack_centers(
        centers = centers,
        thresholds = ks_prep$sorted_distance_matrix,
        evaluator = evaluate_derivative
      )
    )
  } else {
    centers <- normalize_hvmf_data(ks_prep$omega_grid, control)
    do.call(rbind, lapply(seq_len(nrow(centers)), function(i) {
      evaluate_derivative(centers[i, ], ks_prep$t_grid)
    }))
  }

  D_cvm <- if (is.null(cvm_prep)) {
    NULL
  } else if (isTRUE(cvm_prep$shared_with_ks) &&
             is.list(D_ks) &&
             !is.null(D_ks$derivative_sorted)) {
    list(
      mode = "sample_points_unique_distances_sorted_rows",
      derivative_sorted = D_ks$derivative_sorted,
      shared_with_ks = TRUE
    )
  } else if (isTRUE(cvm_prep$light) &&
             !is.null(cvm_prep$sorted_distance_matrix)) {
    list(
      mode = "sample_points_unique_distances_sorted_rows",
      derivative_sorted = profile_derivative_stack_centers(
        centers = x,
        thresholds = cvm_prep$sorted_distance_matrix,
        evaluator = evaluate_derivative
      )
    )
  } else {
    observed_distances <- cvm_prep$distance_matrix
    if (is.null(observed_distances)) {
      observed_distances <- spec$distance_matrix(x, x, control)
    }
    profile_derivative_stack_centers(
      centers = x,
      thresholds = observed_distances,
      evaluator = evaluate_derivative
    )
  }
  Vhat <- hvmf_canonical_information(xi_hat)
  vhat_diagnostics <- fast_multiplier_deterministic_vhat_diagnostics(
    S_obs = S_obs,
    Vhat = Vhat,
    par0 = xi_hat
  )
  fast_multiplier_validate_vhat(
    Vhat = Vhat,
    diagnostics = vhat_diagnostics,
    label = "Monte Carlo HvMF fast multiplier preparation",
    rcond_tol = as.numeric(control$fast_multiplier_vhat_rcond_tol %||% 1e-12)
  )
  list(
    S_obs = S_obs,
    Vhat = Vhat,
    Psi_aux = matrix(numeric(0), nrow = 0L, ncol = p),
    vhat_method = "analytic_fisher_information",
    vhat_diagnostics = vhat_diagnostics,
    observed_cvm_distance_matrix = if (!is.null(cvm_prep) && !isTRUE(cvm_prep$light)) {
      cvm_prep$distance_matrix %||% spec$distance_matrix(x, x, control)
    } else {
      NULL
    },
    derivative_method = "quadrature",
    derivative_mc_size = NA_integer_,
    derivative_mc_seed = NA_integer_,
    derivative_grid_size = grid_size,
    canonical_parameter = "xi",
    D_ks = D_ks,
    D_cvm = D_cvm
  )
}


prepare_hvmf_fast_multiplier <- function(spec,
                                         data,
                                         theta_hat,
                                         ks_prep = NULL,
                                         cvm_prep = NULL,
                                         control = list(),
                                         unknown_param = "both") {
  legacy_mc_control <- !is.null(control$derivative_mc_size) ||
    !is.null(control$derivative_mc_seed)
  if (is.null(control$derivative_method) && legacy_mc_control) {
    warning(
      paste(
        "HvMF fast multiplier: `derivative_method` was not supplied, but",
        "legacy `derivative_mc_size`/`derivative_mc_seed` controls were found.",
        "They no longer change the default: selecting `quadrature`.",
        "Set `derivative_method = 'score_mc'` explicitly to use Monte Carlo."
      ),
      call. = FALSE
    )
  }
  derivative_control <- fast_multiplier_parse_derivative_control(
    control,
    default_method = "quadrature"
  )
  if (identical(derivative_control$derivative_method, "quadrature")) {
    return(prepare_hvmf_quadrature_fast_multiplier(
      spec = spec,
      data = data,
      theta_hat = theta_hat,
      ks_prep = ks_prep,
      cvm_prep = cvm_prep,
      control = control,
      unknown_param = unknown_param
    ))
  }

  if (!identical(unknown_param, "both")) {
    stop("The fast HvMF multiplier bootstrap currently supports only `unknown_param = 'both'`.")
  }
  x <- normalize_hvmf_data(data, control)
  theta_hat <- normalize_hvmf_theta(theta_hat, control = control)
  if (theta_hat$q != 2L) {
    return(prepare_hvmf_hq_fast_multiplier(
      spec = spec,
      data = x,
      theta_hat = theta_hat,
      ks_prep = ks_prep,
      cvm_prep = cvm_prep,
      control = control,
      unknown_param = unknown_param
    ))
  }
  par0 <- c(theta_hat$chi, theta_hat$theta, theta_hat$kappa)

  state_from_par <- function(par) {
    chi <- as.numeric(par[[1L]])
    theta_angle <- as.numeric(par[[2L]])
    kappa <- as.numeric(par[[3L]])
    mu <- c(
      cosh(chi),
      sinh(chi) * cos(theta_angle),
      sinh(chi) * sin(theta_angle)
    )
    normalize_hvmf_theta(list(mu = mu, kappa = kappa), control = control)
  }
  dmu_dchi <- function(chi, theta_angle) {
    c(
      sinh(chi),
      cosh(chi) * cos(theta_angle),
      cosh(chi) * sin(theta_angle)
    )
  }
  dmu_dtheta <- function(chi, theta_angle) {
    c(
      0,
      -sinh(chi) * sin(theta_angle),
      sinh(chi) * cos(theta_angle)
    )
  }
  score_matrix_fn <- function(sample, par) {
    theta_state <- state_from_par(par)
    sample <- normalize_hvmf_data(sample, control)
    chi <- theta_state$chi
    theta_angle <- theta_state$theta
    mu <- theta_state$mu
    kappa <- theta_state$kappa
    dchi_vec <- dmu_dchi(chi, theta_angle)
    dtheta_vec <- dmu_dtheta(chi, theta_angle)
    mink_mu <- apply(sample, 1L, function(row) {
      minkowski_inner_product(row, mu)
    })
    score_loc_chi <- kappa * apply(sample, 1L, function(row) {
      minkowski_inner_product(row, dchi_vec)
    })
    score_loc_theta <- kappa * apply(sample, 1L, function(row) {
      minkowski_inner_product(row, dtheta_vec)
    })
    cbind(
      score_loc_chi,
      score_loc_theta,
      1 / kappa + 1 + mink_mu
    )
  }
  sample_fn <- function(n_aux, par) {
    theta_state <- state_from_par(par)
    rhvmf_h2_polar(n_aux, mu = theta_state$mu, kappa = theta_state$kappa)
  }

  prepare_fast_multiplier_score_model(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control,
    par0 = par0,
    score_matrix_fn = score_matrix_fn,
    sample_fn = sample_fn
  )
}


make_hvmf_spec <- function(unknown_param = "both") {
  new_model_spec(
    name = "hvmf_geodesic",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_hvmf_theta(
        data = data,
        weights = weights,
        null = null,
        unknown_param = unknown_param,
        control = control
      )
    },
    distance_matrix = function(data, omega, control = list()) {
      x <- normalize_hvmf_data(data, control)
      omega_matrix <- normalize_hvmf_data(omega, control)

      if (ncol(x) != ncol(omega_matrix)) {
        stop("`data` and `omega` have incompatible ambient dimensions.")
      }

      t(hvmf_distance_matrix_hq(omega_matrix, x))
    },
    profile_eval = function(omega, t, theta, control = list()) {
      theta <- normalize_hvmf_theta(theta, control = control)
      profile_method <- tolower(as.character(
        control$hvmf_profile_method %||% "integral"
      ))
      if (!profile_method %in% c("integral", "exact", "tabulated")) {
        stop("`control$hvmf_profile_method` must be one of 'integral', 'exact', and 'tabulated'.")
      }

      if (profile_method %in% c("integral", "exact")) {
        if (theta$q == 2L) {
          return(theoretical_distance_profile_hvmf(
            omega = omega,
            mu = theta$mu,
            kappa = theta$kappa,
            t_values = as.numeric(t)
          ))
        }
        return(hvmf_distance_profile_hq_integral(
          omega = omega, mu = theta$mu, kappa = theta$kappa,
          t_values = as.numeric(t)
        ))
      }

      grid_size <- as.integer(
        control$hvmf_profile_n_y %||% control$hvmf_profile_grid_size %||% 4097L
      )
      if (!is.finite(grid_size) || grid_size < 3L) {
        stop("`control$hvmf_profile_n_y` must be an integer of at least three.")
      }
      if (theta$q == 5L) {
        return(hvmf_distance_profile_hq_integral(
          omega = omega, mu = theta$mu, kappa = theta$kappa,
          t_values = as.numeric(t)
        ))
      }
      if (theta$q != 2L) {
        return(hvmf_distance_profile_hq(
          omega = omega, mu = theta$mu, kappa = theta$kappa,
          t_values = as.numeric(t), grid_size = grid_size
        ))
      }
      theoretical_distance_profile_hvmf(
        omega = omega,
        mu = theta$mu,
        kappa = theta$kappa,
        t_values = as.numeric(t)
      )
    },
    normalize_data = normalize_hvmf_data,
    n_obs = function(data, control = list()) {
      nrow(normalize_hvmf_data(data, control))
    },
    observation_at = function(data, idx, control = list()) {
      normalize_hvmf_data(data, control)[idx, , drop = TRUE]
    },
    extras = list(
      sample_profile_matrix_eval = function(data, distance_matrix, theta, control = list()) {
        theta <- normalize_hvmf_theta(theta, control = control)
        profile_method <- tolower(as.character(
          control$hvmf_profile_method %||% "integral"
        ))
        if (!profile_method %in% c("integral", "exact", "tabulated")) {
          stop("`control$hvmf_profile_method` must be one of 'integral', 'exact', and 'tabulated'.")
        }

        if (profile_method %in% c("integral", "exact")) {
          return(NULL)
        }

        if (theta$q == 5L) {
          # Returning NULL delegates to `profile_eval()` above, which uses
          # adaptive integration for H^5.
          return(NULL)
        }

        if (theta$q != 2L) {
          x <- normalize_hvmf_data(data, control)
          output <- matrix(0, nrow = nrow(x), ncol = ncol(distance_matrix))
          for (i in seq_len(nrow(x))) {
            output[i, ] <- hvmf_distance_profile_hq(
              omega = x[i, ], mu = theta$mu, kappa = theta$kappa,
              t_values = distance_matrix[i, ],
              grid_size = as.integer(
                control$hvmf_profile_n_y %||% control$hvmf_profile_grid_size %||% 4097L
              )
            )
          }
          return(output)
        }

        n_y <- as.integer(
          control$hvmf_profile_n_y %||% control$hvmf_profile_grid_size %||% 4097L
        )
        hvmf_cvm_profile_matrix_tabulated(
          data = data,
          theta = theta,
          grid_size = n_y,
          distance_matrix = distance_matrix,
          tol = as.numeric(control$hvmf_tol %||% 1e-10)
        )
      },
      distance_type = "geodesic",
      unknown_param = unknown_param,
      fast_multiplier_prepare = function(data,
                                         theta_hat,
                                         ks_prep = NULL,
                                         cvm_prep = NULL,
                                         control = list()) {
        prepare_hvmf_fast_multiplier(
          spec = make_hvmf_spec(unknown_param = unknown_param),
          data = data,
          theta_hat = theta_hat,
          ks_prep = ks_prep,
          cvm_prep = cvm_prep,
          control = control,
          unknown_param = unknown_param
        )
      }
    )
  )
}


hyperbolic_geodesic_distance_h2 <- function(x, y, tol = 1e-12) {
  x <- as.numeric(x)
  y <- as.numeric(y)

  if (length(x) != 3L || length(y) != 3L) {
    stop("`x` and `y` must both have length 3.")
  }

  inner_xy <- minkowski_inner_product(x, y)
  acosh(pmax(-inner_xy, 1))
}


minkowski_inner_product <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)

  if (length(x) != 3L || length(y) != 3L) {
    stop("`x` and `y` must both have length 3.")
  }
  if (any(!is.finite(x)) || any(!is.finite(y))) {
    stop("`x` and `y` must be finite.")
  }

  -x[[1]] * y[[1]] + sum(x[-1L] * y[-1L])
}


normalize_hvmf_h2_data <- function(data, tol = 1e-10) {
  if (is.vector(data)) {
    data <- matrix(as.numeric(data), nrow = 1L)
  } else {
    data <- as.matrix(data)
  }

  if (nrow(data) == 0L || ncol(data) != 3L) {
    stop("`data` must be a non-empty n x 3 matrix with rows in H^2.")
  }
  if (any(!is.finite(data))) {
    stop("HvMF data must be finite.")
  }
  if (any(data[, 1L] <= 0)) {
    stop("HvMF data rows must satisfy x[1] > 0.")
  }

  minkowski_norms <- -data[, 1L]^2 + rowSums(data[, -1L, drop = FALSE]^2)
  if (any(abs(minkowski_norms + 1) > tol)) {
    stop("HvMF data rows must satisfy <x, x>_M = -1 up to tolerance.")
  }

  data
}


normalize_hvmf_hq_data <- function(data, q = NULL, tol = 1e-10) {
  if (is.vector(data)) {
    data <- matrix(as.numeric(data), nrow = 1L)
  } else {
    data <- as.matrix(data)
  }

  if (nrow(data) == 0L || ncol(data) < 3L) {
    stop("`data` must be a non-empty n x (q + 1) matrix with q >= 2.")
  }

  inferred_q <- ncol(data) - 1L
  if (is.null(q)) {
    q <- inferred_q
  } else {
    q_numeric <- as.numeric(q)
    if (length(q_numeric) != 1L || !is.finite(q_numeric) ||
        q_numeric < 2 || q_numeric != floor(q_numeric)) {
      stop("`q` must be an integer greater than or equal to 2.")
    }
    q <- as.integer(q_numeric)
    if (inferred_q != q) {
      stop("`data` must have exactly q + 1 columns.")
    }
  }

  if (any(!is.finite(data))) {
    stop("HvMF data must be finite.")
  }
  if (any(data[, 1L] <= 0)) {
    stop("HvMF data rows must satisfy x[1] > 0.")
  }

  minkowski_norms <- -data[, 1L]^2 + rowSums(data[, -1L, drop = FALSE]^2)
  if (any(abs(minkowski_norms + 1) > tol)) {
    stop("HvMF data rows must satisfy <x, x>_M = -1 up to tolerance.")
  }

  data
}


hvmf_validate_dimension <- function(q) {
  q_numeric <- as.numeric(q)
  if (length(q_numeric) != 1L || !is.finite(q_numeric) ||
      q_numeric < 2 || q_numeric != floor(q_numeric)) {
    stop("`q` must be an integer greater than or equal to 2.")
  }
  as.integer(q_numeric)
}


hvmf_validate_kappa <- function(kappa) {
  kappa <- as.numeric(kappa)
  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("`kappa` must be a strictly positive finite scalar.")
  }
  kappa
}


hvmf_log_normalizing_constant <- function(q, kappa) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  order <- (q - 1) / 2
  scaled_bessel_k <- besselK(kappa, nu = order, expon.scaled = TRUE)
  if (!is.finite(scaled_bessel_k) || scaled_bessel_k <= 0) {
    stop("Could not evaluate the scaled Bessel K function for the HvMF normalising constant.")
  }

  kappa - log(2) - order * log(2 * pi / kappa) - log(scaled_bessel_k)
}


hvmf_radial_density <- function(u, q, kappa, chi, log = FALSE) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  chi <- as.numeric(chi)
  if (length(chi) != 1L || !is.finite(chi) || chi < 0) {
    stop("`chi` must be a finite nonnegative scalar.")
  }
  if (!requireNamespace("rotasym", quietly = TRUE)) {
    stop("Package 'rotasym' is required for the HvMF radial density.")
  }

  u <- as.numeric(u)
  log_density <- rep.int(-Inf, length(u))
  valid <- is.finite(u) & u > 0 & u < log(.Machine$double.xmax) - 2
  if (any(valid)) {
    u_valid <- u[valid]
    lambda <- kappa * sinh(chi) * sinh(u_valid)
    log_radial_jacobian <- (q - 1) * log(sinh(u_valid))
    log_angular_integral <- -rotasym::c_vMF(p = q, kappa = lambda, log = TRUE)
    base_exponent <- -kappa * cosh(chi) * cosh(u_valid)

    stable <- is.finite(lambda) & lambda > 1e-6
    if (any(stable)) {
      order <- q / 2 - 1
      scaled_bessel_i <- besselI(
        lambda[stable],
        nu = order,
        expon.scaled = TRUE
      )
      log_angular_integral[stable] <-
        (q / 2) * log(2 * pi) +
        log(scaled_bessel_i) -
        order * log(lambda[stable])
      base_exponent[stable] <- -kappa * cosh(u_valid[stable] - chi)
    }

    log_density[valid] <-
      hvmf_log_normalizing_constant(q = q, kappa = kappa) +
      log_radial_jacobian + base_exponent + log_angular_integral
  }

  if (isTRUE(log)) log_density else exp(log_density)
}


hvmf_radial_cdf <- function(u,
                            q,
                            kappa,
                            chi,
                            rel.tol = 1e-8,
                            abs.tol = 1e-10) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  chi <- as.numeric(chi)
  if (length(chi) != 1L || !is.finite(chi) || chi < 0) {
    stop("`chi` must be a finite nonnegative scalar.")
  }

  u <- as.numeric(u)
  output <- numeric(length(u))
  output[is.infinite(u) & u > 0] <- 1
  finite_positive <- is.finite(u) & u > 0
  if (any(finite_positive)) {
    output[finite_positive] <- vapply(u[finite_positive], function(upper_bound) {
      integral <- stats::integrate(
        hvmf_radial_density,
        lower = 0,
        upper = upper_bound,
        q = q,
        kappa = kappa,
        chi = chi,
        rel.tol = rel.tol,
        abs.tol = abs.tol,
        stop.on.error = FALSE
      )
      if (!identical(integral$message, "OK") || !is.finite(integral$value)) {
        stop(sprintf("Could not integrate the HvMF radial density up to u = %.8g.", upper_bound))
      }
      integral$value
    }, numeric(1))
  }
  pmin(pmax(output, 0), 1)
}


hvmf_build_radial_quantile_table <- function(q,
                                             kappa,
                                             chi,
                                             p_max = 0.999,
                                             probability_step = 0.01,
                                             upper = 3) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  chi <- as.numeric(chi)
  p_max <- as.numeric(p_max)
  probability_step <- as.numeric(probability_step)
  upper <- as.numeric(upper)

  if (length(chi) != 1L || !is.finite(chi) || chi < 0) {
    stop("`chi` must be a finite nonnegative scalar.")
  }
  if (length(p_max) != 1L || !is.finite(p_max) || p_max <= 0 || p_max >= 1) {
    stop("`p_max` must be a finite scalar in (0, 1).")
  }
  if (length(probability_step) != 1L || !is.finite(probability_step) ||
      probability_step <= 0 || probability_step > p_max) {
    stop("`probability_step` must be a finite scalar in (0, p_max].")
  }
  if (length(upper) != 1L || !is.finite(upper) || upper <= 0) {
    stop("`upper` must be a strictly positive finite scalar.")
  }
  if (!requireNamespace("gbutils", quietly = TRUE)) {
    stop("Package 'gbutils' is required for the polar HvMF sampler.")
  }

  cdf_u <- function(upper_bounds) {
    hvmf_radial_cdf(
      u = upper_bounds,
      q = q,
      kappa = kappa,
      chi = chi,
      rel.tol = 1e-8,
      abs.tol = 1e-10
    )
  }

  effective_upper <- upper
  upper_cdf <- cdf_u(effective_upper)
  while (upper_cdf < p_max) {
    effective_upper <- 2 * effective_upper
    if (!is.finite(effective_upper) || effective_upper > 96) {
      stop("Could not bracket the requested HvMF radial quantiles.")
    }
    upper_cdf <- cdf_u(effective_upper)
  }

  probabilities <- seq(0, p_max, by = probability_step)
  if (tail(probabilities, 1L) < p_max) {
    probabilities <- c(probabilities, p_max)
  }
  probabilities <- unique(pmin(probabilities, p_max))

  quantile_values <- vapply(probabilities, function(probability) {
    if (probability == 0) {
      return(0)
    }
    gbutils::cdf2quantile(
      p = probability,
      lower = 0,
      upper = effective_upper,
      cdf = cdf_u
    )
  }, numeric(1))

  output <- data.frame(
    base = probabilities,
    quantile_values = quantile_values
  )
  attr(output, "upper") <- effective_upper
  output
}


hvmf_mean_projection_density <- function(y, q, kappa, log = FALSE) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  y <- as.numeric(y)

  log_density <- rep.int(-Inf, length(y))
  valid <- is.finite(y) & y >= 1
  if (any(valid)) {
    y_valid <- y[valid]
    power <- (q - 2) / 2
    log_polynomial <- if (power == 0) {
      numeric(length(y_valid))
    } else {
      polynomial_log_base <- rep.int(-Inf, length(y_valid))
      above_boundary <- y_valid > 1
      polynomial_log_base[above_boundary] <-
        2 * log(y_valid[above_boundary]) +
        log1p(-1 / y_valid[above_boundary]^2)
      power * polynomial_log_base
    }
    log_sphere_area <- log(2) + (q / 2) * log(pi) - lgamma(q / 2)
    log_density[valid] <-
      hvmf_log_normalizing_constant(q = q, kappa = kappa) +
      log_sphere_area + log_polynomial - kappa * y_valid
  }

  if (isTRUE(log)) log_density else exp(log_density)
}


hvmf_polar_sample_core <- local({
  quantile_cache <- new.env(parent = emptyenv())

  function(n,
           mu,
           kappa,
           delta = 0,
           tangent = NULL,
           check = TRUE,
           p_max = 0.999,
           probability_step = 0.01,
           upper = 3) {
    n_numeric <- as.numeric(n)
    if (length(n_numeric) != 1L || !is.finite(n_numeric) ||
        n_numeric < 1 || n_numeric != floor(n_numeric)) {
      stop("`n` must be a strictly positive integer.")
    }
    n <- as.integer(n_numeric)

    mu <- as.numeric(mu)
    if (length(mu) < 3L || any(!is.finite(mu))) {
      stop("`mu` must be a finite numeric vector of length q + 1 with q >= 2.")
    }
    q <- length(mu) - 1L
    if (isTRUE(check)) {
      mu <- as.numeric(normalize_hvmf_hq_data(mu, q = q, tol = 1e-10)[1L, , drop = TRUE])
    }

    kappa <- hvmf_validate_kappa(kappa)
    delta <- as.numeric(delta)
    if (length(delta) != 1L || !is.finite(delta) || delta < 0 || delta > pi) {
      stop("`delta` must be a finite scalar in [0, pi].")
    }
    p_max <- as.numeric(p_max)
    probability_step <- as.numeric(probability_step)
    upper <- as.numeric(upper)
    if (length(p_max) != 1L || !is.finite(p_max) || p_max <= 0 || p_max >= 1) {
      stop("`p_max` must be a finite scalar in (0, 1).")
    }
    if (length(probability_step) != 1L || !is.finite(probability_step) ||
        probability_step <= 0 || probability_step > p_max) {
      stop("`probability_step` must be a finite scalar in (0, p_max].")
    }
    if (length(upper) != 1L || !is.finite(upper) || upper <= 0) {
      stop("`upper` must be a strictly positive finite scalar.")
    }
    if (!requireNamespace("rotasym", quietly = TRUE)) {
      stop("Package 'rotasym' is required for the polar HvMF sampler.")
    }

    spatial_norm <- sqrt(sum(mu[-1L]^2))
    chi <- asinh(spatial_norm)
    mean_direction <- if (spatial_norm > sqrt(.Machine$double.eps)) {
      mu[-1L] / spatial_norm
    } else {
      c(1, rep.int(0, q - 1L))
    }

    tangent_direction <- NULL
    if (delta > 0) {
      if (is.null(tangent)) {
        if (q != 2L) {
          stop("`tangent` is required for a positive angular displacement when q > 2.")
        }
        tangent_direction <- c(-mean_direction[[2L]], mean_direction[[1L]])
      } else {
        tangent <- as.numeric(tangent)
        if (length(tangent) != q || any(!is.finite(tangent))) {
          stop("`tangent` must be a finite numeric vector of length q.")
        }
        tangent_residual <- tangent - sum(tangent * mean_direction) * mean_direction
        tangent_norm <- sqrt(sum(tangent_residual^2))
        if (!is.finite(tangent_norm) || tangent_norm <= 1e-10) {
          stop("`tangent` must have a nonzero component orthogonal to the spatial mean direction.")
        }
        tangent_direction <- tangent_residual / tangent_norm
      }
    }

    cache_key <- paste(
      q,
      formatC(kappa, digits = 17, format = "fg"),
      formatC(chi, digits = 17, format = "fg"),
      formatC(p_max, digits = 17, format = "fg"),
      formatC(probability_step, digits = 17, format = "fg"),
      formatC(upper, digits = 17, format = "fg"),
      sep = "_"
    )
    if (exists(cache_key, envir = quantile_cache, inherits = FALSE)) {
      quantile_table <- get(cache_key, envir = quantile_cache, inherits = FALSE)
    } else {
      quantile_table <- hvmf_build_radial_quantile_table(
        q = q,
        kappa = kappa,
        chi = chi,
        p_max = p_max,
        probability_step = probability_step,
        upper = upper
      )
      assign(cache_key, quantile_table, envir = quantile_cache)
    }

    radial_probability <- stats::runif(n, min = 0, max = p_max)
    u <- stats::approx(
      x = quantile_table$base,
      y = quantile_table$quantile_values,
      xout = radial_probability,
      rule = 2
    )$y
    lambda <- kappa * sinh(chi) * sinh(u)
    signs <- if (delta == 0) {
      rep.int(0, n)
    } else {
      sample(c(-1, 1), size = n, replace = TRUE)
    }
    angular_part <- matrix(NA_real_, nrow = n, ncol = q)
    zero_lambda <- !is.finite(lambda) | lambda <= .Machine$double.eps

    if (any(zero_lambda)) {
      if (q == 2L) {
        uniform_angles <- stats::runif(sum(zero_lambda), min = -pi, max = pi)
        angular_part[zero_lambda, ] <- cbind(cos(uniform_angles), sin(uniform_angles))
      } else {
        angular_part[zero_lambda, ] <- rotasym::r_unif_sphere(
          n = sum(zero_lambda),
          p = q
        )
      }
    }

    for (index in which(!zero_lambda)) {
      conditional_mean <- if (delta == 0) {
        mean_direction
      } else {
        cos(delta) * mean_direction +
          signs[[index]] * sin(delta) * tangent_direction
      }
      angular_part[index, ] <- rotasym::r_vMF(
        n = 1L,
        mu = conditional_mean,
        kappa = lambda[[index]]
      )
    }

    x <- cbind(cosh(u), sinh(u) * angular_part)

    if (isTRUE(check)) {
      minkowski_norms <- -x[, 1L]^2 + rowSums(x[, -1L, drop = FALSE]^2)
      if (any(!is.finite(x)) || any(abs(minkowski_norms + 1) > 1e-8)) {
        stop("Sampler output does not satisfy <x, x>_M = -1 up to tolerance.")
      }
      if (any(x[, 1L] <= 0)) {
        stop("Sampler output must satisfy x[1] > 0.")
      }
    }

    x
  }
})


rhvmf_polar <- function(n,
                        mu,
                        kappa,
                        check = TRUE,
                        p_max = 0.999,
                        probability_step = 0.01,
                        upper = 3) {
  hvmf_polar_sample_core(
    n = n,
    mu = mu,
    kappa = kappa,
    delta = 0,
    check = check,
    p_max = p_max,
    probability_step = probability_step,
    upper = upper
  )
}


rhvmf_angular_mixture <- function(n,
                                  mu,
                                  kappa,
                                  delta,
                                  tangent = NULL,
                                  check = TRUE,
                                  p_max = 0.999,
                                  probability_step = 0.01,
                                  upper = 3) {
  hvmf_polar_sample_core(
    n = n,
    mu = mu,
    kappa = kappa,
    delta = delta,
    tangent = tangent,
    check = check,
    p_max = p_max,
    probability_step = probability_step,
    upper = upper
  )
}


rhvmf_h2_polar <- function(n, mu, kappa, check = TRUE) {
  rhvmf_polar(n = n, mu = mu, kappa = kappa, check = check)
}


rhvmf_h2_angular_mixture <- function(n, mu, kappa, delta, check = TRUE) {
  rhvmf_angular_mixture(
    n = n,
    mu = mu,
    kappa = kappa,
    delta = delta,
    tangent = NULL,
    check = check
  )
}


hvmf_mle_h2 <- function(data, weights = NULL, tol = 1e-10) {
  data <- normalize_hvmf_h2_data(data, tol = tol)
  n <- nrow(data)

  if (is.null(weights)) {
    weights <- rep.int(1, n)
  }

  weights <- as.numeric(weights)
  if (length(weights) != n) {
    stop("`weights` must have length nrow(data).")
  }
  if (any(!is.finite(weights)) || any(weights < 0)) {
    stop("`weights` must be finite and nonnegative.")
  }

  W <- sum(weights)
  if (!is.finite(W) || W <= 0) {
    stop("sum(weights) must be strictly positive.")
  }

  S <- colSums(data * weights)
  S_inner <- minkowski_inner_product(S, S)
  R_sq <- -S_inner
  if (!is.finite(R_sq) || R_sq <= 0) {
    stop("The weighted resultant has non-positive or non-finite hyperbolic norm.")
  }

  R <- sqrt(R_sq)
  if (!is.finite(R)) {
    stop("The weighted resultant has non-finite hyperbolic length.")
  }
  if (R <= W + tol) {
    stop("Degenerate or near-degenerate HvMF MLE: R/W must be greater than 1.")
  }

  xi_hat <- S / R
  xi_inner <- minkowski_inner_product(xi_hat, xi_hat)
  if (!is.finite(xi_inner) || abs(xi_inner + 1) > 100 * tol) {
    stop("Internal HvMF MLE check failed: the estimated `xi` is not on H^2.")
  }
  if (xi_hat[[1]] <= 0) {
    stop("Internal HvMF MLE check failed: the estimated `xi` does not satisfy x[1] > 0.")
  }

  kappa_hat <- W / (R - W)
  if (!is.finite(kappa_hat) || kappa_hat <= 0) {
    stop("Internal HvMF MLE check failed: the estimated `kappa` is not positive and finite.")
  }

  sinh_chi_hat <- sqrt(sum(xi_hat[-1L]^2))
  chi_hat <- asinh(sinh_chi_hat)
  theta_hat <- atan2(xi_hat[[3L]], xi_hat[[2L]])
  theta_hat_deg <- (theta_hat * 180 / pi) %% 360

  list(
    xi = xi_hat,
    mu = xi_hat,
    kappa = kappa_hat,
    chi = chi_hat,
    sinh_chi = sinh_chi_hat,
    theta = theta_hat,
    theta_deg = theta_hat_deg,
    R = R,
    W = W,
    xi_inner = xi_inner,
    resultant = S
  )
}


hvmf_minkowski_inner_product <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (length(x) < 3L || length(x) != length(y) ||
      any(!is.finite(x)) || any(!is.finite(y))) {
    stop("`x` and `y` must be finite vectors of the same length q + 1, with q >= 2.")
  }
  -x[[1L]] * y[[1L]] + sum(x[-1L] * y[-1L])
}


hvmf_mean_resultant_ratio <- function(q, kappa) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  nu <- (q - 1) / 2
  numerator <- besselK(kappa, nu = nu + 1, expon.scaled = TRUE)
  denominator <- besselK(kappa, nu = nu, expon.scaled = TRUE)
  value <- numerator / denominator
  if (!is.finite(value) || value <= 1) {
    stop("Could not evaluate the HvMF mean-resultant ratio.")
  }
  value
}


hvmf_kappa_from_mean_resultant_ratio <- function(q, ratio) {
  q <- hvmf_validate_dimension(q)
  ratio <- as.numeric(ratio)
  if (length(ratio) != 1L || !is.finite(ratio) || ratio <= 1) {
    stop("`ratio` must be a strictly greater than one finite scalar.")
  }

  objective <- function(kappa) hvmf_mean_resultant_ratio(q, kappa) - ratio
  lower <- 1e-8
  upper <- max(1, 1 / (ratio - 1))
  while (objective(upper) > 0) {
    upper <- 2 * upper
    if (!is.finite(upper) || upper > 1e12) {
      stop("Could not bracket the HvMF concentration MLE.")
    }
  }
  stats::uniroot(objective, lower = lower, upper = upper, tol = 1e-10)$root
}


hvmf_mle_hq <- function(data, weights = NULL, tol = 1e-10) {
  x <- normalize_hvmf_hq_data(data, tol = tol)
  q <- ncol(x) - 1L
  if (q == 2L) return(hvmf_mle_h2(x, weights = weights, tol = tol))

  n <- nrow(x)
  if (is.null(weights)) weights <- rep.int(1, n)
  weights <- as.numeric(weights)
  if (length(weights) != n || any(!is.finite(weights)) || any(weights < 0)) {
    stop("`weights` must be a finite nonnegative vector of length nrow(data).")
  }
  W <- sum(weights)
  if (!is.finite(W) || W <= 0) stop("sum(weights) must be strictly positive.")

  resultant <- colSums(x * weights)
  resultant_norm_sq <- -hvmf_minkowski_inner_product(resultant, resultant)
  if (!is.finite(resultant_norm_sq) || resultant_norm_sq <= 0) {
    stop("The weighted resultant has non-positive or non-finite hyperbolic norm.")
  }
  R <- sqrt(resultant_norm_sq)
  ratio <- R / W
  if (!is.finite(ratio) || ratio <= 1 + tol) {
    stop("Degenerate or near-degenerate HvMF MLE: R/W must be greater than one.")
  }
  mu <- resultant / R
  if (mu[[1L]] <= 0 || abs(hvmf_minkowski_inner_product(mu, mu) + 1) > 100 * tol) {
    stop("Internal HvMF MLE check failed for the estimated mean direction.")
  }
  kappa <- hvmf_kappa_from_mean_resultant_ratio(q, ratio)
  list(
    xi = mu, mu = mu, kappa = kappa, q = q, R = R, W = W,
    resultant = resultant, resultant_ratio = ratio,
    xi_inner = hvmf_minkowski_inner_product(mu, mu)
  )
}


hvmf_distance_matrix_hq <- function(omega_grid, data, tol = 1e-12) {
  omega_matrix <- normalize_hvmf_hq_data(omega_grid, tol = tol)
  data_matrix <- normalize_hvmf_hq_data(data, q = ncol(omega_matrix) - 1L, tol = tol)
  minkowski_data <- data_matrix
  minkowski_data[, 1L] <- -minkowski_data[, 1L]
  acosh(pmax(-(omega_matrix %*% t(minkowski_data)), 1))
}


hvmf_distance_profile_tabulated <- function(t_values,
                                            q,
                                            kappa,
                                            chi,
                                            grid_size = 4097L) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  chi <- as.numeric(chi)
  t_values <- as.numeric(t_values)
  grid_size <- as.integer(grid_size)
  if (length(chi) != 1L || !is.finite(chi) || chi < 0) {
    stop("`chi` must be a finite nonnegative scalar.")
  }
  if (any(!is.finite(t_values)) || any(t_values < 0)) {
    stop("`t_values` must be finite and nonnegative.")
  }
  if (!is.finite(grid_size) || grid_size < 3L) {
    stop("`grid_size` must be an integer of at least three.")
  }
  upper <- max(t_values)
  if (upper == 0) return(rep.int(0, length(t_values)))

  grid <- seq(0, upper, length.out = grid_size)
  density <- hvmf_radial_density(grid, q = q, kappa = kappa, chi = chi)
  increments <- diff(grid) * (density[-1L] + density[-length(density)]) / 2
  cdf <- c(0, cumsum(increments))
  values <- stats::approx(grid, cdf, xout = t_values, rule = 2)$y
  pmin(pmax(values, 0), 1)
}


hvmf_distance_profile_hq <- function(omega, mu, kappa, t_values,
                                     grid_size = 4097L) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  q <- length(mu) - 1L
  normalize_hvmf_hq_data(omega, q = q)
  normalize_hvmf_hq_data(mu, q = q)
  chi <- acosh(pmax(-hvmf_minkowski_inner_product(mu, omega), 1))
  hvmf_distance_profile_tabulated(
    t_values = t_values, q = q, kappa = kappa, chi = chi,
    grid_size = grid_size
  )
}


hvmf_distance_profile_hq_integral <- function(omega, mu, kappa, t_values,
                                              rel.tol = 1e-8,
                                              abs.tol = 1e-10) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  q <- length(mu) - 1L
  normalize_hvmf_hq_data(omega, q = q)
  normalize_hvmf_hq_data(mu, q = q)
  chi <- acosh(pmax(-hvmf_minkowski_inner_product(mu, omega), 1))
  hvmf_radial_cdf(
    u = t_values, q = q, kappa = kappa, chi = chi,
    rel.tol = rel.tol, abs.tol = abs.tol
  )
}


hvmf_distance_matrix <- function(omega_grid, data, tol = 1e-12) {
  omega_matrix <- normalize_hvmf_h2_data(omega_grid, tol = tol)
  data_matrix <- normalize_hvmf_h2_data(data, tol = tol)

  minkowski_weighted_data <- data_matrix
  minkowski_weighted_data[, 1L] <- -minkowski_weighted_data[, 1L]

  inner_products <- omega_matrix %*% t(minkowski_weighted_data)
  acosh(pmax(-inner_products, 1))
}


theoretical_distance_profile_hvmf <- function(omega, mu, kappa, t_values) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  t_values <- as.numeric(t_values)

  if (length(omega) != 3L || length(mu) != 3L) {
    stop("`omega` and `mu` must both have length 3.")
  }

  mu_omega <- minkowski_inner_product(mu, omega)
  q <- length(mu) - 1L

  sapply(t_values, function(t) {
    density_R <- function(r) {
      nu <- (q - 1) / 2
      log_bessel_k <- log(besselK(kappa, nu = nu, expon.scaled = TRUE)) - kappa

      log_sinh_power_term <- (q - 1) * log(sinh(r))
      log_exp_term <- kappa * mu_omega * cosh(r)
      log_numerator <- nu * log(kappa) - nu * log(2 * pi) - log(2) - log_bessel_k +
        log_sinh_power_term + log_exp_term

      mu_omega_sq_minus_1 <- mu_omega^2 - 1
      if (mu_omega_sq_minus_1 < 0) {
        if (abs(mu_omega_sq_minus_1) < 1e-12) {
          mu_omega_sq_term <- 0
        } else {
          stop(paste(
            "Mathematical error: mu_omega^2 - 1 =",
            mu_omega_sq_minus_1,
            "unexpected negative value inside square root."
          ))
        }
      } else {
        mu_omega_sq_term <- mu_omega_sq_minus_1
      }

      kappa_vmf <- kappa * sinh(r) * sqrt(mu_omega_sq_term)
      log_denominator <- rotasym::c_vMF(p = q, kappa = kappa_vmf, log = TRUE)

      exp(log_numerator - log_denominator)
    }

    cdf_result <- integrate(
      density_R,
      lower = 0,
      upper = t,
      rel.tol = 1e-6,
      abs.tol = 1e-8,
      stop.on.error = FALSE
    )

    cdf_result$value
  })
}


hvmf_projection_density_h2 <- function(y, alpha, kappa) {
  y <- as.numeric(y)
  alpha <- as.numeric(alpha)
  kappa <- as.numeric(kappa)

  if (length(alpha) != 1L || !is.finite(alpha) || alpha < 1) {
    stop("`alpha` must be a finite scalar with alpha >= 1.")
  }
  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("`kappa` must be a strictly positive finite scalar.")
  }

  output <- numeric(length(y))
  valid <- is.finite(y) & (y >= 1)
  if (!any(valid)) {
    return(output)
  }

  beta_sq <- max(alpha^2 - 1, 0)
  beta <- sqrt(beta_sq)
  y_valid <- y[valid]
  radial_term <- sqrt(pmax(y_valid^2 - 1, 0))

  if (beta == 0) {
    log_density <- log(kappa) + kappa - kappa * y_valid
  } else {
    z <- kappa * beta * radial_term
    log_i0 <- log(besselI(z, nu = 0, expon.scaled = TRUE)) + z
    log_density <- log(kappa) + kappa - kappa * alpha * y_valid + log_i0
  }

  output[valid] <- exp(log_density)
  output
}


hvmf_tabulate_projection_cdf_h2 <- function(alpha,
                                            kappa,
                                            y_max,
                                            grid_size = 4097L,
                                            grid = NULL) {
  alpha <- as.numeric(alpha)
  kappa <- as.numeric(kappa)
  y_max <- as.numeric(y_max)

  if (length(alpha) != 1L || !is.finite(alpha) || alpha < 1) {
    stop("`alpha` must be a finite scalar with alpha >= 1.")
  }
  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("`kappa` must be a strictly positive finite scalar.")
  }
  if (length(y_max) != 1L || !is.finite(y_max) || y_max < 1) {
    stop("`y_max` must be a finite scalar with y_max >= 1.")
  }

  if (is.null(grid)) {
    grid_size <- as.integer(grid_size)
    if (!is.finite(grid_size) || grid_size < 2L) {
      stop("`grid_size` must be an integer >= 2.")
    }
    y_grid <- seq(1, y_max, length.out = grid_size)
  } else {
    y_grid <- sort(as.numeric(grid))
    if (length(y_grid) < 2L) {
      stop("`grid` must contain at least two points.")
    }
    if (any(!is.finite(y_grid))) {
      stop("`grid` must be finite.")
    }
    if (min(y_grid) < 1 || max(y_grid) > y_max) {
      stop("`grid` must be contained in [1, y_max].")
    }
    if (y_grid[[1L]] > 1) {
      y_grid <- c(1, y_grid)
    }
    if (y_grid[[length(y_grid)]] < y_max) {
      y_grid <- c(y_grid, y_max)
    }
    y_grid <- unique(y_grid)
  }

  density_values <- hvmf_projection_density_h2(
    y = y_grid,
    alpha = alpha,
    kappa = kappa
  )

  cdf_values <- numeric(length(y_grid))
  if (length(y_grid) >= 2L) {
    increments <- diff(y_grid) * (density_values[-1L] + density_values[-length(y_grid)]) / 2
    cdf_values[-1L] <- cumsum(increments)
  }

  cdf_values <- pmin(pmax(cdf_values, 0), 1)
  cdf_values[[1L]] <- 0

  data.frame(
    y = y_grid,
    cdf = cdf_values
  )
}


hvmf_prepare_projection_cdf_interpolator <- function(cdf_table) {
  if (!is.data.frame(cdf_table) || !all(c("y", "cdf") %in% names(cdf_table))) {
    stop("`cdf_table` must be a data frame with columns `y` and `cdf`.")
  }

  y_grid <- as.numeric(cdf_table$y)
  cdf_grid <- as.numeric(cdf_table$cdf)
  if (length(y_grid) == 0L) {
    stop("`cdf_table` cannot be empty.")
  }

  if (length(y_grid) == 1L) {
    return(list(
      type = "constant",
      x_min = y_grid[[1L]],
      x_max = y_grid[[1L]],
      y_min = cdf_grid[[1L]],
      y_max = cdf_grid[[1L]]
    ))
  }

  list(
    type = "spline",
    x_min = y_grid[[1L]],
    x_max = y_grid[[length(y_grid)]],
    y_min = min(cdf_grid),
    y_max = max(cdf_grid),
    fn = stats::splinefun(
      x = y_grid,
      y = cdf_grid,
      method = "monoH.FC"
    )
  )
}


hvmf_eval_projection_cdf_tabulated_linear <- function(y, cdf_table) {
  y <- as.numeric(y)

  if (!is.data.frame(cdf_table) || !all(c("y", "cdf") %in% names(cdf_table))) {
    stop("`cdf_table` must be a data frame with columns `y` and `cdf`.")
  }

  y_grid <- as.numeric(cdf_table$y)
  cdf_grid <- as.numeric(cdf_table$cdf)
  if (length(y_grid) == 0L) {
    stop("`cdf_table` cannot be empty.")
  }
  if (length(y_grid) == 1L) {
    output <- rep(cdf_grid[[1L]], length(y))
    output[y <= y_grid[[1L]]] <- 0
    return(pmin(pmax(output, 0), 1))
  }

  output <- approx(
    x = y_grid,
    y = cdf_grid,
    xout = y,
    method = "linear",
    ties = "ordered",
    rule = 2
  )$y

  output[y <= 1] <- 0
  pmin(pmax(output, 0), 1)
}


hvmf_eval_projection_cdf_tabulated_spline <- function(y,
                                                      cdf_table,
                                                      interpolator = NULL) {
  y <- as.numeric(y)
  interpolator <- interpolator %||% hvmf_prepare_projection_cdf_interpolator(cdf_table)

  if (identical(interpolator$type, "constant")) {
    output <- rep(interpolator$y_min, length(y))
    output[y <= interpolator$x_min] <- 0
    return(pmin(pmax(output, 0), 1))
  }

  y_eval <- pmin(pmax(y, interpolator$x_min), interpolator$x_max)
  output <- interpolator$fn(y_eval)
  output[y <= 1] <- 0
  pmin(pmax(output, 0), 1)
}


hvmf_cvm_profile_matrix_tabulated <- function(data,
                                              theta,
                                              grid_size = 4097L,
                                              distance_matrix = NULL,
                                              tol = 1e-10) {
  x <- normalize_hvmf_h2_data(data, tol = tol)
  if (!is.list(theta)) {
    stop("`theta` must be a list containing `mu` and `kappa`.")
  }
  mu_matrix <- normalize_hvmf_h2_data(theta$mu, tol = tol)
  mu <- as.numeric(mu_matrix[1L, , drop = TRUE])
  kappa <- as.numeric(theta$kappa)
  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("HvMF theta requires a strictly positive finite scalar `kappa`.")
  }
  n <- nrow(x)

  if (is.null(distance_matrix)) {
    y_matrix <- pmax(cosh(t(hvmf_distance_matrix(x, x))), 1)
  } else {
    distance_matrix <- as.matrix(distance_matrix)
    if (!all(dim(distance_matrix) == c(n, n))) {
      stop("`distance_matrix` must be an n x n matrix compatible with `data`.")
    }
    y_matrix <- pmax(cosh(distance_matrix), 1)
  }

  alpha_values <- as.numeric(x %*% c(mu[[1L]], -mu[[2L]], -mu[[3L]]))
  alpha_values <- pmax(alpha_values, 1)

  output <- matrix(0, nrow = n, ncol = n)
  for (i in seq_len(n)) {
    row_y <- pmax(y_matrix[i, ], 1)
    cdf_table <- hvmf_tabulate_projection_cdf_h2(
      alpha = alpha_values[[i]],
      kappa = kappa,
      y_max = max(row_y),
      grid_size = grid_size
    )
    cdf_interpolator <- hvmf_prepare_projection_cdf_interpolator(cdf_table)
    output[i, ] <- hvmf_eval_projection_cdf_tabulated_spline(
      y = row_y,
      cdf_table = cdf_table,
      interpolator = cdf_interpolator
    )
  }

  output
}


hvmf_cvm_profile_matrix_tabulated_linear <- function(data,
                                                     theta,
                                                     grid_size = 4097L,
                                                     distance_matrix = NULL,
                                                     tol = 1e-10) {
  x <- normalize_hvmf_h2_data(data, tol = tol)
  if (!is.list(theta)) {
    stop("`theta` must be a list containing `mu` and `kappa`.")
  }
  mu_matrix <- normalize_hvmf_h2_data(theta$mu, tol = tol)
  mu <- as.numeric(mu_matrix[1L, , drop = TRUE])
  kappa <- as.numeric(theta$kappa)
  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("HvMF theta requires a strictly positive finite scalar `kappa`.")
  }
  n <- nrow(x)

  if (is.null(distance_matrix)) {
    y_matrix <- pmax(cosh(t(hvmf_distance_matrix(x, x))), 1)
  } else {
    distance_matrix <- as.matrix(distance_matrix)
    if (!all(dim(distance_matrix) == c(n, n))) {
      stop("`distance_matrix` must be an n x n matrix compatible with `data`.")
    }
    y_matrix <- pmax(cosh(distance_matrix), 1)
  }

  alpha_values <- as.numeric(x %*% c(mu[[1L]], -mu[[2L]], -mu[[3L]]))
  alpha_values <- pmax(alpha_values, 1)

  output <- matrix(0, nrow = n, ncol = n)
  for (i in seq_len(n)) {
    row_y <- pmax(y_matrix[i, ], 1)
    cdf_table <- hvmf_tabulate_projection_cdf_h2(
      alpha = alpha_values[[i]],
      kappa = kappa,
      y_max = max(row_y),
      grid_size = grid_size
    )
    output[i, ] <- hvmf_eval_projection_cdf_tabulated_linear(row_y, cdf_table)
  }

  output
}


hvmf_canonical_score_matrix <- function(sample, xi) {
  sample <- normalize_hvmf_hq_data(sample)
  xi <- as.numeric(xi)
  q <- length(xi) - 1L
  if (ncol(sample) != length(xi)) {
    stop("The HvMF sample and canonical parameter have incompatible dimensions.")
  }
  kappa_sq <- -hvmf_minkowski_inner_product(xi, xi)
  if (!is.finite(kappa_sq) || kappa_sq <= 0 || xi[[1L]] <= 0) {
    stop("HvMF `xi` must lie in the future timelike cone.")
  }
  kappa <- sqrt(kappa_sq)
  mu <- xi / kappa
  B_value <- hvmf_mean_resultant_ratio(q, kappa)
  score <- sweep(sample, 2L, B_value * mu, "-")
  score[, 1L] <- -score[, 1L]
  score
}


hvmf_canonical_information <- function(xi) {
  xi <- as.numeric(xi)
  q <- length(xi) - 1L
  kappa_sq <- -hvmf_minkowski_inner_product(xi, xi)
  if (!is.finite(kappa_sq) || kappa_sq <= 0 || xi[[1L]] <= 0) {
    stop("HvMF `xi` must lie in the future timelike cone.")
  }
  kappa <- sqrt(kappa_sq)
  mu <- xi / kappa
  J <- diag(c(-1, rep.int(1, q)))
  J_mu <- drop(J %*% mu)
  B_value <- hvmf_mean_resultant_ratio(q, kappa)
  B_prime <- B_value^2 - 1 - q * B_value / kappa
  information <- (B_value / kappa) * J +
    (B_value / kappa - B_prime) * tcrossprod(J_mu)
  (information + t(information)) / 2
}


hvmf_profile_derivative_table_xi <- function(omega,
                                             xi,
                                             upper,
                                             grid_size = 4097L) {
  omega <- as.numeric(omega)
  xi <- as.numeric(xi)
  q <- length(xi) - 1L
  grid_size <- as.integer(grid_size)
  upper <- as.numeric(upper)
  if (q < 2L || length(omega) != length(xi)) {
    stop("Deterministic HvMF derivatives require vectors in R^(q+1), q >= 2.")
  }
  if (length(upper) != 1L || !is.finite(upper) || upper < 0) {
    stop("The HvMF derivative-table upper endpoint must be finite and nonnegative.")
  }
  if (!is.finite(grid_size) || grid_size < 3L) {
    stop("The HvMF derivative grid size must be an integer of at least three.")
  }
  normalize_hvmf_hq_data(omega, q = q)
  kappa_sq <- -hvmf_minkowski_inner_product(xi, xi)
  if (!is.finite(kappa_sq) || kappa_sq <= 0 || xi[[1L]] <= 0) {
    stop("HvMF `xi` must lie in the future timelike cone.")
  }
  kappa <- sqrt(kappa_sq)
  mu <- xi / kappa
  normalize_hvmf_hq_data(mu, q = q)
  a <- hvmf_minkowski_inner_product(xi, omega)
  if (a > -kappa + 1e-10 * max(1, kappa)) {
    stop("The HvMF center and canonical parameter violate the reverse Cauchy--Schwarz inequality.")
  }
  b_sq <- profile_derivative_nonnegative_square(
    a^2 - kappa^2,
    scale = max(a^2, kappa^2),
    label = "HvMF b^2"
  )
  b <- sqrt(b_sq)
  chi <- asinh(b / kappa)
  r_grid <- if (upper == 0) c(0, 0) else seq(0, upper, length.out = grid_size)
  density <- hvmf_radial_density(
    r_grid,
    q = q,
    kappa = kappa,
    chi = chi
  )
  sinh_r <- sinh(r_grid)
  u <- b * sinh_r
  D <- sinh_r^2 * profile_derivative_bessel_ratio_over_argument(u, q = q)
  integrands <- cbind(
    F = density,
    N1 = cosh(r_grid) * density,
    ND = D * density
  )
  cumulative <- profile_derivative_cumtrapz(r_grid, integrands)
  colnames(cumulative) <- colnames(integrands)

  list(
    grid = r_grid,
    cumulative = cumulative,
    a = a,
    b = b,
    omega = omega,
    xi = xi,
    kappa = kappa,
    mu = mu,
    q = q,
    density = density,
    D = D
  )
}


hvmf_profile_and_derivative_xi <- function(omega,
                                           xi,
                                           t_values,
                                           grid_size = 4097L,
                                           table = NULL) {
  t_values <- as.numeric(t_values)
  if (any(is.na(t_values)) || any(t_values < 0)) {
    stop("HvMF `t_values` must be nonnegative and cannot contain missing values.")
  }
  finite_values <- t_values[is.finite(t_values)]
  upper <- if (length(finite_values)) max(finite_values) else 0
  if (is.null(table)) {
    table <- hvmf_profile_derivative_table_xi(
      omega = omega,
      xi = xi,
      upper = upper,
      grid_size = grid_size
    )
  }
  moments <- profile_derivative_interpolate_columns(
    table$grid,
    table$cumulative,
    pmin(t_values, max(table$grid))
  )
  F_value <- moments[, 1L]
  N1 <- moments[, 2L]
  ND <- moments[, 3L]
  B_value <- hvmf_mean_resultant_ratio(table$q, table$kappa)
  J_omega <- table$omega
  J_omega[[1L]] <- -J_omega[[1L]]
  J_mu <- table$mu
  J_mu[[1L]] <- -J_mu[[1L]]

  if (table$b == 0) {
    derivative <- outer(N1 - B_value * F_value, J_mu)
  } else {
    derivative <- outer(N1 + table$a * ND, J_omega) +
      outer(table$kappa * ND - B_value * F_value, J_mu)
  }
  at_zero <- t_values == 0
  at_infinity <- is.infinite(t_values) & t_values > 0
  if (any(at_zero)) {
    F_value[at_zero] <- 0
    derivative[at_zero, ] <- 0
  }
  if (any(at_infinity)) {
    F_value[at_infinity] <- 1
    derivative[at_infinity, ] <- 0
  }

  list(
    F = pmin(pmax(F_value, 0), 1),
    derivative = derivative,
    N1 = N1,
    ND = ND,
    table = table
  )
}
