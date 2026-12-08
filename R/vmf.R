
normalize_vmf_data <- function(data, control = list(), common_radius = TRUE,
                               reference_scale = NULL, keep_scale = FALSE) {
  jp_normalize_unit_matrix(data, "vMF data", min_ncol = 2L,
                           common_radius = common_radius,
                           reference_scale = reference_scale,
                           keep_scale = keep_scale)
}
default_unit_vector <- function(dim) {
  output <- rep(0, dim)
  output[[1]] <- 1
  output
}
normalize_vmf_theta <- function(theta, ambient_dim = NULL) {
  if (is.numeric(theta) && !is.list(theta)) {
    xi <- as.numeric(theta)
    if (length(xi) < 2L) {
      stop("vMF xi must have length at least 2.")
    }
    if (any(!is.finite(xi))) {
      stop("vMF xi must be finite.")
    }

    kappa <- sqrt(sum(xi^2))
    mu <- if (kappa > 0) {
      xi / kappa
    } else {
      default_unit_vector(length(xi))
    }

    return(list(xi = xi, mu = mu, kappa = kappa, q = length(xi) - 1L))
  }

  if (!is.list(theta)) {
    stop("vMF theta must be either a xi vector or a list containing `mu` and ",
         "`kappa`.")
  }

  if (!is.null(theta$xi)) {
    return(normalize_vmf_theta(theta$xi, ambient_dim = ambient_dim))
  }

  mu <- as.numeric(theta$mu)
  kappa <- as.numeric(theta$kappa)

  if (length(mu) < 2L || any(!is.finite(mu))) {
    stop("vMF theta requires a finite vector `mu` of length at least 2.")
  }
  if (length(kappa) != 1L || !is.finite(kappa) || kappa < 0) {
    stop("vMF theta requires a nonnegative finite scalar `kappa`.")
  }

  mu_norm <- sqrt(sum(mu^2))
  if (mu_norm <= 0) {
    stop("vMF theta requires `mu` with strictly positive norm.")
  }

  mu <- mu / mu_norm
  xi <- if (kappa > 0) kappa * mu else rep(0, length(mu))
  if (!is.null(ambient_dim) && length(mu) != ambient_dim) {
    stop("vMF theta has incompatible dimension.")
  }

  list(xi = xi, mu = mu, kappa = kappa, q = length(mu) - 1L)
}
solve_vmf_kappa_from_rbar <- function(r_bar, q, tol = 1e-10, max_kappa = 1e6) {
  r_bar <- as.numeric(r_bar)
  if (length(r_bar) != 1L || !is.finite(r_bar) || r_bar < 0 || r_bar > 1) {
    stop("`r_bar` must be a scalar in [0, 1].")
  }
  if (length(q) != 1L || !is.finite(q) || q < 1) {
    stop("`q` must be a positive scalar.")
  }

  if (r_bar <= tol) {
    return(0)
  }
  if (r_bar >= 1 - tol) {
    return(max_kappa)
  }

  objective <- function(kappa) A_q(kappa, q) - r_bar
  upper <- 1

  while (objective(upper) < 0 && upper < max_kappa) {
    upper <- upper * 2
  }

  if (upper >= max_kappa && objective(upper) < 0) {
    return(max_kappa)
  }

  stats::uniroot(objective, interval = c(0, upper), tol = tol)$root
}
fit_vmf_theta <- function(data, weights = NULL, null, unknown_param = "xi",
                          control = list()) {
  x <- data

  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least the field `type`.")
  }

  if (identical(null$type, "simple")) {
    return(normalize_vmf_theta(null$theta, ambient_dim = ncol(x)))
  }

  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }

  if (!identical(unknown_param, "xi")) {
    stop("The vMF adapter currently supports only `unknown_param = 'xi'`.")
  }

  if (is.null(weights)) {
    xi_hat <- compute_mle_xi(x)
    return(normalize_vmf_theta(xi_hat, ambient_dim = ncol(x)))
  }

  prob_weights <- normalize_probability_weights(weights, nrow(x))
  resultant <- colSums(x * prob_weights)
  r_bar <- sqrt(sum(resultant^2))

  if (r_bar <= 1e-12) {
    mu_hat <- default_unit_vector(ncol(x))
    kappa_hat <- 0
  } else {
    mu_hat <- resultant / r_bar
    kappa_hat <- solve_vmf_kappa_from_rbar(r_bar, q = ncol(x) - 1L)
  }

  normalize_vmf_theta(list(mu = mu_hat, kappa = kappa_hat),
                      ambient_dim = ncol(x))
}
prepare_vmf_fast_multiplier <- function(data, theta_hat, spec, ks_prep = NULL,
                          cvm_prep = NULL, control = list(),
                          distance_type = "geodesic") {
  x <- data
  theta_hat <- normalize_vmf_theta(theta_hat, ambient_dim = ncol(x))
  p <- length(theta_hat$xi)
  q <- theta_hat$q
  legacy_mc_control <- !is.null(control$derivative_mc_size) ||
    !is.null(control$derivative_mc_seed)
  if (is.null(control$derivative_method) && legacy_mc_control) {
    warning(
      paste(
        "vMF fast multiplier: `derivative_method` was not supplied, but",
        "legacy `derivative_mc_size`/`derivative_mc_seed` controls were found.",
        "They no longer change the default: selecting `quadrature`.",
        "Set `derivative_method = 'score_mc'` explicitly to use Monte Carlo."
      ),
      call. = FALSE
    )
  }
  derivative_control <- fast_multiplier_parse_derivative_control(control,
                                                 default_method = "quadrature")

  S_obs <- t(vapply(seq_len(nrow(x)), function(i) {
    psi_xi(x[i, ], theta_hat$xi, q)
  }, numeric(p)))
  # Vhat is the positive information matrix used by the legacy fast engine.
  # In the paper's notation V is the expected score Jacobian, so that
  # paper_Vhat = dot_psi_xi = -Vhat.
  Vhat <- -dot_psi_xi(theta_hat$xi, q)

  if (isTRUE(any(!is.finite(Vhat)))) {
    stop("The vMF fast multiplier preparation produced a non-finite `Vhat`.")
  }

  if (identical(derivative_control$derivative_method, "quadrature")) {
    grid_size <- as.integer(control$derivative_grid_size %||% 4097L)
    evaluate_derivative <- function(omega, thresholds) {
      vmf_profile_and_derivative_xi(omega = omega, xi = theta_hat$xi,
                               t_values = thresholds,
                               distance_type = distance_type,
                               grid_size = grid_size)$derivative
    }
    tables <- stack_deterministic_profile_derivatives(
      ks_prep, cvm_prep, ks_prep$omega_grid,
      x, evaluate_derivative,
      cvm_prep$distance_matrix %||% spec$distance_matrix(x, x, control)
    )
    D_ks <- tables$D_ks
    D_cvm <- tables$D_cvm
    vhat_diagnostics <- fast_multiplier_deterministic_vhat_diagnostics(S_obs = S_obs, Vhat = Vhat,
                                                     par0 = theta_hat$xi)

    return(list(
      S_obs = S_obs,
      Vhat = Vhat,
      Psi_aux = matrix(numeric(0), nrow = 0L, ncol = p),
      vhat_method = "analytic_fisher_information",
      vhat_diagnostics = vhat_diagnostics,
      correction_representation = "score",
      observed_cvm_distance_matrix = if (!is.null(cvm_prep) &&
                                         !isTRUE(cvm_prep$light)) {
        cvm_prep$distance_matrix %||% spec$distance_matrix(x, x, control)
      } else {
        NULL
      },
      derivative_method = "quadrature",
      derivative_mc_size = NA_integer_,
      derivative_mc_seed = NA_integer_,
      derivative_grid_size = grid_size,
      D_ks = D_ks,
      D_cvm = D_cvm
    ))
  }

  if (!is.null(derivative_control$derivative_mc_seed)) {
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
    set.seed(derivative_control$derivative_mc_seed)
  }
  aux_sample <- rotasym::r_vMF(derivative_control$derivative_mc_size,
                               mu = theta_hat$mu, kappa = theta_hat$kappa)
  aux_sample <- normalize_vmf_data(aux_sample, control)
  Psi_aux <- t(vapply(seq_len(nrow(aux_sample)), function(i) {
    psi_xi(aux_sample[i, ], theta_hat$xi, q)
  }, numeric(p)))

  D_ks <- fast_multiplier_compute_D_ks(spec = spec, aux_sample = aux_sample, Psi_aux = Psi_aux,
                    ks_prep = ks_prep, control = control)
  D_cvm <- fast_multiplier_reuse_sample_ks_derivative_for_cvm(D_ks, cvm_prep)
  if (is.null(D_cvm)) {
    D_cvm <- fast_multiplier_compute_D_cvm(spec = spec, aux_sample = aux_sample, Psi_aux = Psi_aux,
                        data = x, cvm_prep = cvm_prep, control = control)
  }

  list(
    S_obs = S_obs,
    Vhat = Vhat,
    Psi_aux = Psi_aux,
    correction_representation = "score",
    derivative_method = derivative_control$derivative_method,
    derivative_mc_size = derivative_control$derivative_mc_size,
    derivative_mc_seed = if (is.null(derivative_control$derivative_mc_seed)) NA_integer_ else derivative_control$derivative_mc_seed,
    D_ks = D_ks,
    D_cvm = D_cvm
  )
}
make_vmf_spec <- function(distance_type = c("chordal", "geodesic"),
                          unknown_param = "xi") {
  distance_type <- match.arg(distance_type)

  new_model_spec(
    name = sprintf("vmf_%s", distance_type),
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_vmf_theta(data = data, weights = weights, null = null,
                    unknown_param = unknown_param, control = control)
    },
    distance_matrix = function(data, omega, control = list()) {
      if (ncol(data) != ncol(omega)) {
        stop("`data` and `omega` have incompatible ambient dimensions.")
      }

      sphere_distance_matrix_normalized(data, omega, distance_type)
    },
    profile_eval = function(omega, t, theta, control = list()) {
      theta <- normalize_vmf_theta(theta)
      theoretical_distance_profile_vmf(omega = omega, mu = theta$mu, kappa = theta$kappa,
                  t_values = as.numeric(t), distance_type = distance_type)
    },
    normalize_data = normalize_vmf_data,
    n_obs = function(data, control = list()) nrow(data),
    observation_at = function(data, idx, control = list()) data[idx, , drop = TRUE],
    extras = list(
      normalize_centers = function(omega, control, reference_scale) {
        normalize_vmf_data(omega, control, reference_scale = reference_scale)
      },
      fast_multiplier_prepare = function(data, theta_hat, ks_prep = NULL,
                                         cvm_prep = NULL, control = list()) {
        if (!identical(unknown_param, "xi")) {
          stop("The fast vMF multiplier bootstrap currently supports only ",
               "`unknown_param = 'xi'`.")
        }

        prepare_vmf_fast_multiplier(
          data = data,
          theta_hat = theta_hat,
          spec = make_vmf_spec(distance_type = distance_type,
                               unknown_param = unknown_param),
          ks_prep = ks_prep,
          cvm_prep = cvm_prep,
          control = control,
          distance_type = distance_type
        )
      },
      distance_type = distance_type,
      unknown_param = unknown_param
    )
  )
}

compute_mle_xi <- function(data) {
  # movMF expects rows as observations; it returns theta matrix with estimated
  # parameters
  fit <- movMF::movMF(data, k = 1)
  xi_hat <- as.vector(fit$theta[1, ])
  return(xi_hat)
}
A_q <- function(kappa, q) {
  if (kappa == 0) return(0)
  nu1 <- (q + 1) / 2
  nu2 <- (q - 1) / 2
  I_nu1 <- besselI(kappa, nu = nu1, expon.scaled = TRUE)
  I_nu2 <- besselI(kappa, nu = nu2, expon.scaled = TRUE)
  return(I_nu1 / I_nu2)
}
A_q_prime <- function(kappa, q) {
  if (kappa == 0) return(1 / (q + 1L))
  nu1 <- (q + 1) / 2
  nu2 <- (q - 1) / 2
  nu3 <- (q - 3) / 2
  I_nu1 <- besselI(kappa, nu = nu1, expon.scaled = TRUE)
  I_nu2 <- besselI(kappa, nu = nu2, expon.scaled = TRUE)
  I_nu3 <- besselI(kappa, nu = nu3, expon.scaled = TRUE)
  I_nu1_prime <- I_nu2 - (nu1 / kappa) * I_nu1
  I_nu2_prime <- I_nu3 - (nu2 / kappa) * I_nu2
  numerator <- I_nu1_prime * I_nu2 - I_nu1 * I_nu2_prime
  denominator <- I_nu2^2
  return(numerator / denominator)
}
psi_xi <- function(x, xi, q) {
  kappa <- norm(xi, type = "2")
  if (kappa == 0) return(x)
  mu <- xi / kappa
  A_q_val <- A_q(kappa, q)
  return(x - A_q_val * mu)
}
dot_psi_xi <- function(xi, q) {
  kappa <- norm(xi, type = "2")
  if (kappa == 0) {
    return(-diag(q + 1L) / (q + 1L))
  }
  mu <- xi / kappa
  A_q_val <- A_q(kappa, q)
  A_q_prime_val <- A_q_prime(kappa, q)
  I_q <- diag(q + 1)
  mu_outer <- outer(mu, mu)
  return(-(A_q_prime_val * mu_outer + (A_q_val / kappa) * (I_q - mu_outer)))
}


vmf_fixed_kappa_validate <- function(kappa) {
  if (!is_finite_numeric_scalar(kappa) || kappa <= 0) {
    stop("The fixed vMF concentration `kappa` must be a strictly positive ",
         "finite scalar.", call. = FALSE)
  }
  as.numeric(kappa)
}
vmf_fixed_kappa_tangent_basis <- function(mu) {
  mu <- as.numeric(mu)
  if (length(mu) < 2L || any(!is.finite(mu))) {
    stop("`mu` must be a finite vector of length at least two.", call. = FALSE)
  }
  mu_norm <- sqrt(sum(mu^2))
  if (mu_norm <= 0) stop("`mu` must have positive norm.", call. = FALSE)
  mu <- mu / mu_norm
  ambient_dim <- length(mu)
  anchor <- which.max(abs(mu))
  canonical <- diag(ambient_dim)[, -anchor, drop = FALSE]
  projected <- canonical - tcrossprod(mu, drop(crossprod(mu, canonical)))
  decomposition <- qr(projected, tol = 1e-12)
  if (decomposition$rank != ambient_dim - 1L) {
    stop("Could not construct a full-rank tangent basis for the fixed-kappa ",
         "vMF model.", call. = FALSE)
  }
  qr.Q(decomposition, complete = FALSE)
}
normalize_vmf_fixed_kappa_theta <- function(theta, kappa, ambient_dim = NULL) {
  kappa <- vmf_fixed_kappa_validate(kappa)
  mu <- if (is.list(theta)) theta$mu else theta
  mu <- as.numeric(mu)
  if (length(mu) < 2L || any(!is.finite(mu))) {
    stop("Fixed-kappa vMF theta requires a finite location vector `mu`.",
         call. = FALSE)
  }
  mu_norm <- sqrt(sum(mu^2))
  if (mu_norm <= 1e-12) {
    stop("Fixed-kappa vMF MLE has a zero resultant direction.", call. = FALSE)
  }
  mu <- mu / mu_norm
  if (!is.null(ambient_dim) && length(mu) != as.integer(ambient_dim)) {
    stop("Fixed-kappa vMF theta has incompatible ambient dimension.",
         call. = FALSE)
  }
  list(mu = mu, kappa = kappa, q = length(mu) - 1L)
}
fit_vmf_fixed_kappa_theta <- function(data, weights = NULL, null,
                                      control = list()) {
  x <- data
  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must specify `type` for the fixed-kappa vMF model.",
         call. = FALSE)
  }
  if (identical(null$type, "simple")) {
    if (is.null(null$theta)) {
      stop(
        "A simple fixed-kappa vMF null requires `null$theta`.", call. = FALSE)
    }
    theta_kappa <- if (is.list(null$theta)) null$theta$kappa else NULL
    kappa <- null$kappa %||% theta_kappa
    return(normalize_vmf_fixed_kappa_theta(null$theta, kappa, ncol(x)))
  }
  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.", call. = FALSE)
  }
  kappa <- vmf_fixed_kappa_validate(null$kappa)
  probabilities <- if (is.null(weights)) {
    rep.int(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights, nrow(x))
  }
  resultant <- colSums(x * probabilities)
  normalize_vmf_fixed_kappa_theta(resultant, kappa, ncol(x))
}
vmf_fixed_kappa_score_matrix <- function(data, theta) {
  x <- data
  theta <- normalize_vmf_fixed_kappa_theta(theta, theta$kappa, ncol(x))
  tangent_basis <- vmf_fixed_kappa_tangent_basis(theta$mu)
  theta$kappa * x %*% tangent_basis
}
vmf_fixed_kappa_information <- function(theta) {
  theta <- normalize_vmf_fixed_kappa_theta(theta, theta$kappa)
  scalar <- theta$kappa * A_q(theta$kappa, theta$q)
  if (!is.finite(scalar) || scalar <= 0) {
    stop("Fixed-kappa vMF Fisher information is non-positive or non-finite.",
         call. = FALSE)
  }
  diag(scalar, theta$q)
}
vmf_fixed_kappa_profile_derivative <- function(omega, thresholds, theta,
                                               distance_type, grid_size) {
  theta <- normalize_vmf_fixed_kappa_theta(theta, theta$kappa)
  tangent_basis <- vmf_fixed_kappa_tangent_basis(theta$mu)
  derivative_xi <- vmf_profile_and_derivative_xi(omega = omega,
                                            xi = theta$kappa * theta$mu,
                                            t_values = thresholds,
                                            distance_type = distance_type,
                                            grid_size = grid_size)$derivative
  derivative_xi %*% (theta$kappa * tangent_basis)
}
prepare_vmf_fixed_kappa_fast_multiplier <- function(data, theta_hat, spec, ks_prep = NULL,
                                      cvm_prep = NULL, control = list(),
                                      distance_type = "geodesic") {
  x <- data
  theta_hat <- normalize_vmf_fixed_kappa_theta(theta_hat, theta_hat$kappa,
                                               ncol(x))
  grid_size <- as.integer(control$derivative_grid_size %||% 4097L)
  if (!is.finite(grid_size) || grid_size < 33L) {
    stop("`vmf_derivative_n_u` must be an integer of at least 33.",
         call. = FALSE)
  }

  S_obs <- vmf_fixed_kappa_score_matrix(x, theta_hat)
  Vhat <- vmf_fixed_kappa_information(theta_hat)
  evaluate_derivative <- function(omega, thresholds) {
    vmf_fixed_kappa_profile_derivative(
      omega = omega, thresholds = thresholds, theta = theta_hat,
      distance_type = distance_type, grid_size = grid_size
    )
  }
  tables <- stack_deterministic_profile_derivatives(
    ks_prep, cvm_prep, ks_prep$omega_grid,
    x, evaluate_derivative,
    cvm_prep$distance_matrix %||% spec$distance_matrix(x, x, control)
  )
  D_ks <- tables$D_ks
  D_cvm <- tables$D_cvm

  list(
    S_obs = S_obs,
    Vhat = Vhat,
    Psi_aux = matrix(numeric(0), nrow = 0L, ncol = ncol(S_obs)),
    vhat_method = "analytic_fixed_kappa_fisher_information",
    vhat_diagnostics = fast_multiplier_deterministic_vhat_diagnostics(S_obs = S_obs, Vhat = Vhat,
                                                    par0 = theta_hat$mu),
    correction_representation = "score",
    derivative_method = "quadrature",
    derivative_mc_size = NA_integer_,
    derivative_mc_seed = NA_integer_,
    derivative_grid_size = grid_size,
    observed_cvm_distance_matrix = if (!is.null(cvm_prep) &&
                                       !isTRUE(cvm_prep$light)) {
      cvm_prep$distance_matrix %||% spec$distance_matrix(x, x, control)
    } else {
      NULL
    },
    D_ks = D_ks,
    D_cvm = D_cvm
  )
}
make_vmf_fixed_kappa_spec <- function(kappa,
                                      distance_type = c(
                                        "chordal", "geodesic")) {
  kappa <- vmf_fixed_kappa_validate(kappa)
  distance_type <- match.arg(distance_type)
  base_spec <- make_vmf_spec(
    distance_type = distance_type, unknown_param = "xi")
  new_model_spec(
    name = sprintf("vmf_fixed_kappa_%s", distance_type),
    fit_theta = function(data, weights = NULL, null, control = list()) {
      if (identical(null$type, "simple") && is.list(null$theta) &&
          !is.null(null$theta$kappa)) {
        theta_kappa <- vmf_fixed_kappa_validate(null$theta$kappa)
        if (abs(theta_kappa - kappa) > 1e-12 * max(1, kappa)) {
          stop("`theta$kappa` is inconsistent with the fixed concentration ",
               "argument `kappa`.", call. = FALSE)
        }
      }
      null$kappa <- kappa
      fit_vmf_fixed_kappa_theta(data, weights = weights, null = null,
                                control = control)
    },
    distance_matrix = base_spec$distance_matrix,
    profile_eval = base_spec$profile_eval,
    normalize_data = normalize_vmf_data,
    n_obs = base_spec$n_obs,
    observation_at = base_spec$observation_at,
    extras = list(
      normalize_centers = base_spec$normalize_centers,
      fast_multiplier_prepare = function(data, theta_hat, ks_prep = NULL,
                                         cvm_prep = NULL, control = list()) {
        prepare_vmf_fixed_kappa_fast_multiplier(
          data = data, theta_hat = theta_hat,
          spec = make_vmf_fixed_kappa_spec(kappa, distance_type),
          ks_prep = ks_prep, cvm_prep = cvm_prep, control = control,
          distance_type = distance_type
        )
      },
      distance_type = distance_type,
      unknown_param = "mu_fixed_kappa",
      fixed_kappa = kappa
    )
  )
}

vmf_s1_angle_density <- function(phi, mu, kappa, log = FALSE) {
  mu <- as.numeric(mu)
  if (length(mu) != 2) {
    stop("`mu` must have length 2 for S^1 computations.")
  }
  mu <- mu / sqrt(sum(mu^2))
  mu_angle <- circle_angle_from_point(mu)
  log_i0 <- log(besselI(kappa, nu = 0, expon.scaled = TRUE)) + kappa
  log_density <- kappa * cos(phi - mu_angle) - log(2 * pi) - log_i0
  if (log) {
    return(log_density)
  }
  exp(log_density)
}
build_vmf_s1_cdf <- function(mu, kappa, n_grid = 16385) {
  if (!is.numeric(n_grid) || length(n_grid) != 1 || n_grid < 3) {
    stop("`n_grid` must be an integer >= 3.")
  }
  phi <- seq(0, 2 * pi, length.out = n_grid)
  density <- vmf_s1_angle_density(phi, mu, kappa)
  dx <- diff(phi)
  cdf <- numeric(n_grid)
  cdf[-1] <- cumsum((density[-n_grid] + density[-1]) * dx / 2)
  total_mass <- cdf[n_grid]
  if (!is.finite(total_mass) || total_mass <= 0) {
    stop("Failed to build a deterministic angular CDF for vMF on S^1.")
  }
  cdf <- cdf / total_mass
  cdf[n_grid] <- 1
  list(mu = as.numeric(mu) / sqrt(sum(mu^2)), kappa = kappa, phi = phi,
       density = density, cdf = cdf)
}
evaluate_vmf_s1_cdf <- function(phi, cdf_object, tol = 1e-12) {
  phi <- as.numeric(phi)
  phi_wrapped <- phi %% (2 * pi)
  is_full_turn <- abs(phi_wrapped) < tol & phi > 0
  phi_wrapped[is_full_turn] <- 2 * pi
  approx(x = cdf_object$phi, y = cdf_object$cdf, xout = phi_wrapped,
         method = "linear", ties = "ordered", rule = 2)$y
}
vmf_s1_segments_probability <- function(segments, cdf_object) {
  if (length(segments) == 0 || nrow(segments) == 0) {
    return(0)
  }
  sum(vapply(seq_len(nrow(segments)), function(i) {
    evaluate_vmf_s1_cdf(segments[i, 2], cdf_object) -
      evaluate_vmf_s1_cdf(segments[i, 1], cdf_object)
  }, numeric(1)))
}
theoretical_distance_profile_vmf_s1_chordal <- function(omega, mu, kappa, t_values,
                                   cdf_object = NULL, cdf_grid_size = 16385) {
  if (is.null(cdf_object)) {
    cdf_object <- build_vmf_s1_cdf(mu, kappa, n_grid = cdf_grid_size)
  }

  t_values <- as.numeric(t_values)
  vapply(t_values, function(t) {
    if (t <= 0) return(0)
    if (t >= 2) return(1)
    segments <- s1_event_segments_chordal(omega, t)
    vmf_s1_segments_probability(segments, cdf_object)
  }, numeric(1))
}
vmf_full_profile_radius <- function(t, distance_type) {
  t >= if (identical(distance_type, "geodesic")) pi else 2
}
vmf_log_normalizing_constant_intrinsic <- function(q, kappa) {
  q <- as.integer(q)
  kappa <- as.numeric(kappa)

  if (length(q) != 1L || !is.finite(q) || q < 1L ||
      length(kappa) == 0L || any(!is.finite(kappa)) || any(kappa < 0)) {
    stop("Invalid vMF dimension or concentration.")
  }

  output <- numeric(length(kappa))
  zero <- kappa == 0

  if (any(zero)) {
    output[zero] <-
      lgamma((q + 1) / 2) -
      log(2) -
      ((q + 1) / 2) * log(pi)
  }

  positive <- !zero
  if (any(positive)) {
    nu <- (q - 1) / 2
    scaled_bessel <- besselI(kappa[positive], nu = nu, expon.scaled = TRUE)

    if (any(!is.finite(scaled_bessel)) || any(scaled_bessel <= 0)) {
      stop("Could not evaluate the scaled Bessel function for the vMF ",
           "normalising constant.")
    }

    output[positive] <-
      nu * log(kappa[positive]) -
      ((q + 1) / 2) * log(2 * pi) -
      log(scaled_bessel) -
      kappa[positive]
  }

  output
}
vmf_projected_density_canonical_state <- function(xi, omega) {
  xi <- as.numeric(xi)
  omega <- as.numeric(omega)
  q <- length(xi) - 1L

  if (q < 2L || length(omega) != length(xi) ||
      any(!is.finite(c(xi, omega)))) {
    stop("The vMF projected density requires finite vectors on S^q with q >= ",
         "2.")
  }

  omega_norm <- sqrt(sum(omega^2))
  if (!is.finite(omega_norm) || omega_norm <= 0) {
    stop("`omega` must have strictly positive norm.")
  }
  omega <- omega / omega_norm

  kappa <- sqrt(sum(xi^2))
  a <- sum(xi * omega)
  b_sq <- profile_derivative_nonnegative_square(kappa^2 - a^2,
                                           scale = max(kappa^2, a^2),
                                           label = "vMF b^2")

  list(
    a = a,
    b = sqrt(b_sq),
    omega = omega,
    kappa = kappa,
    q = q,
    log_normalizing_constant =
      vmf_log_normalizing_constant_intrinsic(q, kappa)
  )
}
vmf_projected_density_canonical <- function(s, xi = NULL, omega = NULL,
                                            state = NULL) {
  s <- as.numeric(s)
  if (any(!is.finite(s))) {
    stop("The vMF projected density requires finite projection values.")
  }

  if (is.null(state)) {
    if (is.null(xi) || is.null(omega)) {
      stop("Supply either `state` or both `xi` and `omega`.")
    }
    state <- vmf_projected_density_canonical_state(xi = xi, omega = omega)
  }

  q <- state$q
  one_minus_s2 <- pmax(0, 1 - s^2)
  u <- state$b * sqrt(one_minus_s2)

  log_density <- rep.int(-Inf, length(s))
  interior_or_q2 <- one_minus_s2 > 0 | q == 2L

  if (any(interior_or_q2)) {
    power_term <- if (q == 2L) {
      rep.int(0, sum(interior_or_q2))
    } else {
      ((q - 2) / 2) * log(one_minus_s2[interior_or_q2])
    }

    log_density[interior_or_q2] <-
      state$log_normalizing_constant -
      vmf_log_normalizing_constant_intrinsic(q = q - 1L,
                                             kappa = u[interior_or_q2]) +
      state$a * s[interior_or_q2] +
      power_term
  }

  list(density = exp(log_density), a = state$a, b = state$b, u = u,
       one_minus_s2 = one_minus_s2, omega = state$omega, kappa = state$kappa,
       q = q)
}
theoretical_distance_profile_vmf <- function(omega, mu, kappa, t_values, distance_type = "chordal") {
  if (length(mu) == 2) {
    if (distance_type == "chordal") {
      return(theoretical_distance_profile_vmf_s1_chordal(omega, mu, kappa, t_values))
    }

    t_values <- as.numeric(t_values)
    if (anyNA(t_values)) stop("`t_values` cannot contain missing values.")
    profile <- as.numeric(t_values >= pi)
    inside <- which(t_values > 0 & t_values < pi)
    if (length(inside)) {
      chordal_t <- sqrt(pmax(0, 2 * (1 - cos(t_values[inside]))))
      profile[inside] <- theoretical_distance_profile_vmf_s1_chordal(omega, mu, kappa, chordal_t)
    }
    return(profile)
  }
  t_values <- as.numeric(t_values)
  if (anyNA(t_values)) stop("`t_values` cannot contain missing values.")
  full <- vmf_full_profile_radius(t_values, distance_type)
  profile <- as.numeric(full)
  inside <- t_values > 0 & !full
  if (!any(inside)) return(profile)

  angle <- t_values[inside]
  if (identical(distance_type, "chordal")) angle <- 2 * asin(angle / 2)
  state <- vmf_projected_density_canonical_state(xi = kappa * mu, omega = omega)
  # s = cos(u) integrates the upper tail and gives a smooth angular integrand.
  density <-
    function(u) vmf_projected_density_canonical(cos(u), state = state)$density * sin(u)
  profile[inside] <- vapply(angle, function(u) {
    min(1, integrate(density, lower = 0, upper = u,
                     rel.tol = 1e-8, abs.tol = 1e-10)$value)
  }, numeric(1L))
  profile
}
