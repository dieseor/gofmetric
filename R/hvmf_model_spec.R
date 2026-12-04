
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

  grid_size <- as.integer(
    control$hvmf_derivative_n_y %||%
      control$hvmf_profile_n_y %||%
      control$hvmf_profile_grid_size %||%
      4097L
  )
  evaluate_derivative <- function(omega, thresholds) {
    hvmf_profile_and_derivative_xi(
      omega = omega,
      xi = xi_hat,
      t_values = thresholds,
      grid_size = grid_size
    )$derivative
  }

  tables <- stack_deterministic_profile_derivatives(
    ks_prep, cvm_prep, normalize_hvmf_data(ks_prep$omega_grid, control),
    x, evaluate_derivative,
    cvm_prep$distance_matrix %||% spec$distance_matrix(x, x, control)
  )
  D_ks <- tables$D_ks
  D_cvm <- tables$D_cvm
  Vhat <- hvmf_canonical_information(xi_hat)
  vhat_diagnostics <- fast_multiplier_deterministic_vhat_diagnostics(
    S_obs = S_obs,
    Vhat = Vhat,
    par0 = xi_hat
  )
  fast_multiplier_validate_vhat(
    Vhat = Vhat,
    diagnostics = vhat_diagnostics,
    label = "HvMF quadrature fast multiplier preparation",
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

  prepare_hvmf_hq_fast_multiplier(
    spec = spec,
    data = data,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control,
    unknown_param = unknown_param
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
    normalize_data = function(data, control, keep_scale = FALSE) {
      tol <- min(control$hvmf_tol %||% 1e-10, 1e-12)
      normalize_hvmf_hq_data(data, tol = tol, common_scale = TRUE, keep_scale = keep_scale)
    },
    n_obs = function(data, control = list()) nrow(data),
    observation_at = function(data, idx, control = list()) data[idx, , drop = TRUE],
    extras = list(
      normalize_centers = function(omega, control, reference_scale) {
        tol <- min(control$hvmf_tol %||% 1e-10, 1e-12)
        normalize_hvmf_hq_data(omega, tol = tol, reference_scale = reference_scale)
      },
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
  S_inner <- hvmf_minkowski_inner_product(S, S)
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
  xi_inner <- hvmf_minkowski_inner_product(xi_hat, xi_hat)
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
