
# Mutable caches and numerical constants from utils.R.
vmf_s2_legendre_cache <- new.env(parent = emptyenv())


normalize_vmf_data <- function(data, control = list()) {
  if (is.vector(data)) {
    data <- matrix(as.numeric(data), nrow = 1)
  } else {
    data <- as.matrix(data)
  }

  if (nrow(data) == 0 || ncol(data) < 2L) {
    stop("vMF data must be a non-empty matrix with at least two columns.")
  }
  if (any(!is.finite(data))) {
    stop("vMF data must be finite.")
  }

  norms <- sqrt(rowSums(data^2))
  if (any(norms <= 0)) {
    stop("vMF data rows must have strictly positive norm.")
  }

  data / norms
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

    return(list(
      xi = xi,
      mu = mu,
      kappa = kappa,
      q = length(xi) - 1L
    ))
  }

  if (!is.list(theta)) {
    stop("vMF theta must be either a xi vector or a list containing `mu` and `kappa`.")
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

  list(
    xi = xi,
    mu = mu,
    kappa = kappa,
    q = length(mu) - 1L
  )
}


solve_vmf_kappa_from_rbar <- function(r_bar,
                                      q,
                                      tol = 1e-10,
                                      max_kappa = 1e6) {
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


fit_vmf_theta <- function(data,
                          weights = NULL,
                          null,
                          unknown_param = "xi",
                          control = list()) {
  x <- normalize_vmf_data(data, control)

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

  normalize_vmf_theta(
    list(mu = mu_hat, kappa = kappa_hat),
    ambient_dim = ncol(x)
  )
}


prepare_vmf_fast_multiplier <- function(data,
                                        theta_hat,
                                        spec,
                                        ks_prep = NULL,
                                        cvm_prep = NULL,
                                        control = list(),
                                        distance_type = "geodesic") {
  x <- normalize_vmf_data(data, control)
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
  derivative_control <- fast_multiplier_parse_derivative_control(
    control,
    default_method = "quadrature"
  )
  store_paper_quantities <- isTRUE(control$fast_multiplier_store_paper_quantities)

  S_obs <- t(vapply(seq_len(nrow(x)), function(i) {
    psi_xi(x[i, ], theta_hat$xi, q)
  }, numeric(p)))
  # Vhat is the positive information matrix used by the legacy fast engine.
  # In the paper's notation V is the expected score Jacobian, so that
  # paper_Vhat = dot_psi_xi = -Vhat.
  Vhat <- -dot_psi_xi(theta_hat$xi, q)
  paper_Vhat <- if (store_paper_quantities) -Vhat else NULL
  paper_Vhat_diagnostics <- if (store_paper_quantities) {
    fast_multiplier_matrix_condition_diagnostics(paper_Vhat)
  } else {
    NULL
  }

  if (isTRUE(any(!is.finite(Vhat)))) {
    stop("The vMF fast multiplier preparation produced a non-finite `Vhat`.")
  }

  if (identical(derivative_control$derivative_method, "quadrature")) {
    grid_size <- as.integer(
      control$vmf_derivative_n_u %||% control$vmf_profile_n_u %||% 4097L
    )
    evaluate_derivative <- function(omega, thresholds) {
      vmf_profile_and_derivative_xi(
        omega = omega,
        xi = theta_hat$xi,
        t_values = thresholds,
        distance_type = distance_type,
        grid_size = grid_size
      )$derivative
    }
    stack_common_thresholds <- function(centers, thresholds) {
      centers <- normalize_vmf_data(centers, control)
      do.call(rbind, lapply(seq_len(nrow(centers)), function(i) {
        evaluate_derivative(centers[i, ], thresholds)
      }))
    }

    D_ks <- if (is.null(ks_prep)) {
      NULL
    } else if (identical(
      ks_prep$ks_grid_mode %||% "fixed",
      "sample_points_unique_distances"
    )) {
      centers <- normalize_vmf_data(ks_prep$omega_grid, control)
      list(
        mode = "sample_points_unique_distances",
        derivative_sorted = profile_derivative_stack_centers(
          centers = centers,
          thresholds = ks_prep$sorted_distance_matrix,
          evaluator = evaluate_derivative
        )
      )
    } else {
      stack_common_thresholds(ks_prep$omega_grid, ks_prep$t_grid)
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
    vhat_diagnostics <- fast_multiplier_deterministic_vhat_diagnostics(
      S_obs = S_obs,
      Vhat = Vhat,
      par0 = theta_hat$xi
    )

    return(list(
      S_obs = S_obs,
      Vhat = Vhat,
      Psi_aux = matrix(numeric(0), nrow = 0L, ncol = p),
      vhat_method = "analytic_fisher_information",
      vhat_diagnostics = vhat_diagnostics,
      correction_representation = "score",
      paper_score_obs = if (store_paper_quantities) S_obs else NULL,
      paper_Vhat = paper_Vhat,
      paper_Vhat_inverse = if (store_paper_quantities) solve(paper_Vhat) else NULL,
      paper_Vhat_method = "analytic_expected_score_jacobian",
      paper_Vhat_diagnostics = paper_Vhat_diagnostics,
      observed_cvm_distance_matrix = if (!is.null(cvm_prep) && !isTRUE(cvm_prep$light)) {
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
    set.seed(derivative_control$derivative_mc_seed)
  }
  aux_sample <- rotasym::r_vMF(
    derivative_control$derivative_mc_size,
    mu = theta_hat$mu,
    kappa = theta_hat$kappa
  )
  aux_sample <- normalize_vmf_data(aux_sample, control)
  Psi_aux <- t(vapply(seq_len(nrow(aux_sample)), function(i) {
    psi_xi(aux_sample[i, ], theta_hat$xi, q)
  }, numeric(p)))

  D_ks <- fast_multiplier_compute_D_ks(
    spec = spec,
    aux_sample = aux_sample,
    Psi_aux = Psi_aux,
    ks_prep = ks_prep,
    control = control
  )
  D_cvm <- fast_multiplier_reuse_sample_ks_derivative_for_cvm(D_ks, cvm_prep)
  if (is.null(D_cvm)) {
    D_cvm <- fast_multiplier_compute_D_cvm(
      spec = spec,
      aux_sample = aux_sample,
      Psi_aux = Psi_aux,
      data = x,
      cvm_prep = cvm_prep,
      control = control
    )
  }

  list(
    S_obs = S_obs,
    Vhat = Vhat,
    Psi_aux = Psi_aux,
    correction_representation = "score",
    paper_score_obs = if (store_paper_quantities) S_obs else NULL,
    paper_Vhat = paper_Vhat,
    paper_Vhat_inverse = if (store_paper_quantities) solve(paper_Vhat) else NULL,
    paper_Vhat_method = "analytic_expected_score_jacobian",
    paper_Vhat_diagnostics = paper_Vhat_diagnostics,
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
      fit_vmf_theta(
        data = data,
        weights = weights,
        null = null,
        unknown_param = unknown_param,
        control = control
      )
    },
    distance_matrix = function(data, omega, control = list()) {
      x <- normalize_vmf_data(data, control)
      omega_matrix <- normalize_vmf_data(omega, control)

      if (ncol(x) != ncol(omega_matrix)) {
        stop("`data` and `omega` have incompatible ambient dimensions.")
      }

      dot_products <- x %*% t(omega_matrix)
      dot_products <- pmax(pmin(dot_products, 1), -1)

      if (identical(distance_type, "chordal")) {
        sqrt(2 * (1 - dot_products))
      } else {
        acos(dot_products)
      }
    },
    profile_eval = function(omega, t, theta, control = list()) {
      theta <- normalize_vmf_theta(theta)
      ambient_dim <- length(theta$mu)
      profile_method <- tolower(as.character(control$vmf_profile_method %||% "integral"))
      l_max <- control$vmf_profile_l_max %||% NULL
      tail_tol <- as.numeric(control$vmf_profile_legendre_tail_tol %||% 1e-10)

      # NOTE: The implementation updates introduced for the generic q >= 2 vMF
      # distance profile apply only to the `integral` route. The specialized S^2
      # `legendre` and `tabulated` routes retain their existing implementations.
      if (ambient_dim == 3L && identical(profile_method, "legendre")) {
        return(distance_profile_vmf_s2_legendre(
          omega = omega,
          mu = theta$mu,
          kappa = theta$kappa,
          t_values = as.numeric(t),
          distance_type = distance_type,
          l_max = l_max,
          tail_tol = tail_tol
        ))
      }

      if (ambient_dim == 3L && !identical(profile_method, "integral")) {
        return(theoretical_distance_profile_vmf_s2_fast(
          omega = omega,
          mu = theta$mu,
          kappa = theta$kappa,
          t_values = as.numeric(t),
          distance_type = distance_type
        ))
      }

      theoretical_distance_profile_vmf(
        omega = omega,
        mu = theta$mu,
        kappa = theta$kappa,
        t_values = as.numeric(t),
        distance_type = distance_type
      )
    },
    normalize_data = normalize_vmf_data,
    n_obs = function(data, control = list()) {
      nrow(normalize_vmf_data(data, control))
    },
    observation_at = function(data, idx, control = list()) {
      normalize_vmf_data(data, control)[idx, , drop = TRUE]
    },
    extras = list(
      profile_matrix_eval = function(omega_grid, t_grid, theta, control = list()) {
        theta <- normalize_vmf_theta(theta)
        ambient_dim <- length(theta$mu)
        profile_method <- tolower(as.character(control$vmf_profile_method %||% "integral"))
        n_u <- as.integer(control$vmf_profile_n_u %||% 4097L)
        l_max <- control$vmf_profile_l_max %||% NULL
        tail_tol <- as.numeric(control$vmf_profile_legendre_tail_tol %||% 1e-10)

        if (ambient_dim == 3L && identical(profile_method, "tabulated")) {
          return(distance_profile_vmf_s2_grid(
            omega_grid = omega_grid,
            mu = theta$mu,
            kappa = theta$kappa,
            t_grid = t_grid,
            distance_type = distance_type,
            n_u = n_u
          ))
        }
        if (ambient_dim == 3L && identical(profile_method, "legendre")) {
          return(distance_profile_vmf_s2_legendre_grid(
            omega_grid = omega_grid,
            mu = theta$mu,
            kappa = theta$kappa,
            t_grid = t_grid,
            distance_type = distance_type,
            l_max = l_max,
            tail_tol = tail_tol
          ))
        }

        NULL
      },
      sample_profile_matrix_eval = function(data, distance_matrix, theta, control = list()) {
        theta <- normalize_vmf_theta(theta)
        ambient_dim <- length(theta$mu)
        profile_method <- tolower(as.character(control$vmf_profile_method %||% "integral"))
        n_u <- as.integer(control$vmf_profile_n_u %||% 4097L)
        l_max <- control$vmf_profile_l_max %||% NULL
        tail_tol <- as.numeric(control$vmf_profile_legendre_tail_tol %||% 1e-10)

        if (ambient_dim == 3L && identical(profile_method, "tabulated")) {
          return(distance_profile_vmf_s2_cvm_grid(
            X = data,
            mu = theta$mu,
            kappa = theta$kappa,
            n_u = n_u
          ))
        }
        if (ambient_dim == 3L && identical(profile_method, "legendre")) {
          return(distance_profile_vmf_s2_legendre_cvm_grid(
            X = data,
            mu = theta$mu,
            kappa = theta$kappa,
            l_max = l_max,
            tail_tol = tail_tol
          ))
        }

        NULL
      },
      fast_multiplier_prepare = function(data,
                                         theta_hat,
                                         ks_prep = NULL,
                                         cvm_prep = NULL,
                                         control = list()) {
        if (!identical(unknown_param, "xi")) {
          stop("The fast vMF multiplier bootstrap currently supports only `unknown_param = 'xi'`.")
        }

        prepare_vmf_fast_multiplier(
          data = data,
          theta_hat = theta_hat,
          spec = make_vmf_spec(distance_type = distance_type, unknown_param = unknown_param),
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


vmf_fixed_kappa_validate <- function(kappa) {
  kappa <- as.numeric(kappa)
  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("The fixed vMF concentration `kappa` must be a strictly positive finite scalar.", call. = FALSE)
  }
  kappa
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
    stop("Could not construct a full-rank tangent basis for the fixed-kappa vMF model.", call. = FALSE)
  }
  qr.Q(decomposition, complete = FALSE)
}


normalize_vmf_fixed_kappa_theta <- function(theta, kappa, ambient_dim = NULL) {
  kappa <- vmf_fixed_kappa_validate(kappa)
  mu <- if (is.list(theta)) theta$mu else theta
  mu <- as.numeric(mu)
  if (length(mu) < 2L || any(!is.finite(mu))) {
    stop("Fixed-kappa vMF theta requires a finite location vector `mu`.", call. = FALSE)
  }
  mu_norm <- sqrt(sum(mu^2))
  if (mu_norm <= 1e-12) {
    stop("Fixed-kappa vMF MLE has a zero resultant direction.", call. = FALSE)
  }
  mu <- mu / mu_norm
  if (!is.null(ambient_dim) && length(mu) != as.integer(ambient_dim)) {
    stop("Fixed-kappa vMF theta has incompatible ambient dimension.", call. = FALSE)
  }
  list(mu = mu, kappa = kappa, q = length(mu) - 1L)
}


fit_vmf_fixed_kappa_theta <- function(data, weights = NULL, null, control = list()) {
  x <- normalize_vmf_data(data, control)
  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must specify `type` for the fixed-kappa vMF model.", call. = FALSE)
  }
  if (identical(null$type, "simple")) {
    if (is.null(null$theta)) stop("A simple fixed-kappa vMF null requires `null$theta`.", call. = FALSE)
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
  x <- normalize_vmf_data(data)
  theta <- normalize_vmf_fixed_kappa_theta(theta, theta$kappa, ncol(x))
  tangent_basis <- vmf_fixed_kappa_tangent_basis(theta$mu)
  theta$kappa * x %*% tangent_basis
}


vmf_fixed_kappa_information <- function(theta) {
  theta <- normalize_vmf_fixed_kappa_theta(theta, theta$kappa)
  scalar <- theta$kappa * A_q(theta$kappa, theta$q)
  if (!is.finite(scalar) || scalar <= 0) {
    stop("Fixed-kappa vMF Fisher information is non-positive or non-finite.", call. = FALSE)
  }
  diag(scalar, theta$q)
}


vmf_fixed_kappa_profile_derivative <- function(omega, thresholds, theta,
                                               distance_type, grid_size) {
  theta <- normalize_vmf_fixed_kappa_theta(theta, theta$kappa)
  tangent_basis <- vmf_fixed_kappa_tangent_basis(theta$mu)
  derivative_xi <- vmf_profile_and_derivative_xi(
    omega = omega,
    xi = theta$kappa * theta$mu,
    t_values = thresholds,
    distance_type = distance_type,
    grid_size = grid_size
  )$derivative
  derivative_xi %*% (theta$kappa * tangent_basis)
}


prepare_vmf_fixed_kappa_fast_multiplier <- function(data, theta_hat, spec,
                                                      ks_prep = NULL, cvm_prep = NULL,
                                                      control = list(),
                                                      distance_type = "geodesic") {
  x <- normalize_vmf_data(data, control)
  theta_hat <- normalize_vmf_fixed_kappa_theta(theta_hat, theta_hat$kappa, ncol(x))
  grid_size <- as.integer(control$vmf_derivative_n_u %||% control$vmf_profile_n_u %||% 4097L)
  if (!is.finite(grid_size) || grid_size < 33L) {
    stop("`vmf_derivative_n_u` must be an integer of at least 33.", call. = FALSE)
  }

  S_obs <- vmf_fixed_kappa_score_matrix(x, theta_hat)
  Vhat <- vmf_fixed_kappa_information(theta_hat)
  evaluate_derivative <- function(omega, thresholds) {
    vmf_fixed_kappa_profile_derivative(
      omega = omega, thresholds = thresholds, theta = theta_hat,
      distance_type = distance_type, grid_size = grid_size
    )
  }
  stack_common_thresholds <- function(centers, thresholds) {
    centers <- normalize_vmf_data(centers, control)
    do.call(rbind, lapply(seq_len(nrow(centers)), function(i) {
      evaluate_derivative(centers[i, ], thresholds)
    }))
  }

  D_ks <- if (is.null(ks_prep)) {
    NULL
  } else if (identical(ks_prep$ks_grid_mode %||% "fixed", "sample_points_unique_distances")) {
    centers <- normalize_vmf_data(ks_prep$omega_grid, control)
    list(
      mode = "sample_points_unique_distances",
      derivative_sorted = profile_derivative_stack_centers(
        centers = centers,
        thresholds = ks_prep$sorted_distance_matrix,
        evaluator = evaluate_derivative
      )
    )
  } else {
    stack_common_thresholds(ks_prep$omega_grid, ks_prep$t_grid)
  }

  D_cvm <- if (is.null(cvm_prep)) {
    NULL
  } else if (isTRUE(cvm_prep$shared_with_ks) && is.list(D_ks) && !is.null(D_ks$derivative_sorted)) {
    list(
      mode = "sample_points_unique_distances_sorted_rows",
      derivative_sorted = D_ks$derivative_sorted,
      shared_with_ks = TRUE
    )
  } else if (isTRUE(cvm_prep$light) && !is.null(cvm_prep$sorted_distance_matrix)) {
    list(
      mode = "sample_points_unique_distances_sorted_rows",
      derivative_sorted = profile_derivative_stack_centers(
        centers = x,
        thresholds = cvm_prep$sorted_distance_matrix,
        evaluator = evaluate_derivative
      )
    )
  } else {
    profile_derivative_stack_centers(
      centers = x,
      thresholds = cvm_prep$distance_matrix %||% spec$distance_matrix(x, x, control),
      evaluator = evaluate_derivative
    )
  }

  list(
    S_obs = S_obs,
    Vhat = Vhat,
    Psi_aux = matrix(numeric(0), nrow = 0L, ncol = ncol(S_obs)),
    vhat_method = "analytic_fixed_kappa_fisher_information",
    vhat_diagnostics = fast_multiplier_deterministic_vhat_diagnostics(
      S_obs = S_obs, Vhat = Vhat, par0 = theta_hat$mu
    ),
    correction_representation = "score",
    derivative_method = "quadrature",
    derivative_mc_size = NA_integer_,
    derivative_mc_seed = NA_integer_,
    derivative_grid_size = grid_size,
    observed_cvm_distance_matrix = if (!is.null(cvm_prep) && !isTRUE(cvm_prep$light)) {
      cvm_prep$distance_matrix %||% spec$distance_matrix(x, x, control)
    } else {
      NULL
    },
    D_ks = D_ks,
    D_cvm = D_cvm
  )
}


make_vmf_fixed_kappa_spec <- function(kappa,
                                      distance_type = c("chordal", "geodesic")) {
  kappa <- vmf_fixed_kappa_validate(kappa)
  distance_type <- match.arg(distance_type)
  base_spec <- make_vmf_spec(distance_type = distance_type, unknown_param = "xi")
  new_model_spec(
    name = sprintf("vmf_fixed_kappa_%s", distance_type),
    fit_theta = function(data, weights = NULL, null, control = list()) {
      if (identical(null$type, "simple") && is.list(null$theta) && !is.null(null$theta$kappa)) {
        theta_kappa <- vmf_fixed_kappa_validate(null$theta$kappa)
        if (abs(theta_kappa - kappa) > 1e-12 * max(1, kappa)) {
          stop("`theta$kappa` is inconsistent with the fixed concentration argument `kappa`.", call. = FALSE)
        }
      }
      null$kappa <- kappa
      fit_vmf_fixed_kappa_theta(data, weights = weights, null = null, control = control)
    },
    distance_matrix = base_spec$distance_matrix,
    profile_eval = base_spec$profile_eval,
    normalize_data = normalize_vmf_data,
    n_obs = base_spec$n_obs,
    observation_at = base_spec$observation_at,
    extras = list(
      profile_matrix_eval = base_spec$profile_matrix_eval,
      sample_profile_matrix_eval = base_spec$sample_profile_matrix_eval,
      fast_multiplier_prepare = function(data, theta_hat, ks_prep = NULL, cvm_prep = NULL,
                                         control = list()) {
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


s1_chordal_half_width <- function(t) {
  t <- pmin(pmax(t, 0), 2)
  2 * asin(t / 2)
}


s1_event_segments_chordal <- function(omega, t, tol = 1e-12) {
  if (t <= tol) {
    return(matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("start", "end"))))
  }
  if (t >= 2 - tol) {
    return(matrix(c(0, 2 * pi), ncol = 2, byrow = TRUE,
                  dimnames = list(NULL, c("start", "end"))))
  }
  theta <- circle_angle_from_point(omega)
  delta <- s1_chordal_half_width(t)
  s1_interval_to_segments(theta - delta, theta + delta, tol = tol)
}


wrap_angle_2pi <- function(theta) {
  wrapped <- theta %% (2 * pi)
  wrapped[wrapped < 0] <- wrapped[wrapped < 0] + 2 * pi
  wrapped
}


circle_angle_from_point <- function(omega, tol = 1e-8) {
  omega <- as.numeric(omega)
  if (length(omega) != 2) {
    stop("`omega` must have length 2 for S^1 computations.")
  }
  omega_norm <- sqrt(sum(omega^2))
  if (abs(omega_norm - 1) > tol) {
    stop("`omega` must have unit norm for S^1 computations.")
  }
  wrap_angle_2pi(atan2(omega[2], omega[1]))
}


s1_interval_to_segments <- function(start, end, tol = 1e-12) {
  width <- end - start
  if (width <= tol) {
    return(matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("start", "end"))))
  }
  if (width >= 2 * pi - tol) {
    return(matrix(c(0, 2 * pi), ncol = 2, byrow = TRUE,
                  dimnames = list(NULL, c("start", "end"))))
  }

  start_wrapped <- wrap_angle_2pi(start)
  end_wrapped <- wrap_angle_2pi(end)
  if (start_wrapped < end_wrapped) {
    return(matrix(c(start_wrapped, end_wrapped), ncol = 2, byrow = TRUE,
                  dimnames = list(NULL, c("start", "end"))))
  }

  rbind(
    c(0, end_wrapped),
    c(start_wrapped, 2 * pi)
  )
}


compute_mle_xi <- function(data) {
  # Require movMF package for MLE
  if (!requireNamespace('movMF', quietly = TRUE)) {
    stop('movMF package is required to compute vMF MLE. Please install movMF.')
  }
  # movMF expects rows as observations; it returns theta matrix with estimated parameters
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
  if (kappa == 0) return(0)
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
    return(-diag(q + 1))
  }
  mu <- xi / kappa
  A_q_val <- A_q(kappa, q)
  A_q_prime_val <- A_q_prime(kappa, q)
  I_q <- diag(q + 1)
  mu_outer <- outer(mu, mu)
  return(-(A_q_prime_val * mu_outer + (A_q_val / kappa) * (I_q - mu_outer)))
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
  list(
    mu = as.numeric(mu) / sqrt(sum(mu^2)),
    kappa = kappa,
    phi = phi,
    density = density,
    cdf = cdf
  )
}


evaluate_vmf_s1_cdf <- function(phi, cdf_object, tol = 1e-12) {
  phi <- as.numeric(phi)
  phi_wrapped <- phi %% (2 * pi)
  is_full_turn <- abs(phi_wrapped) < tol & phi > 0
  phi_wrapped[is_full_turn] <- 2 * pi
  approx(
    x = cdf_object$phi,
    y = cdf_object$cdf,
    xout = phi_wrapped,
    method = "linear",
    ties = "ordered",
    rule = 2
  )$y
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


theoretical_distance_profile_vmf_s1_chordal <- function(omega,
                                                        mu,
                                                        kappa,
                                                        t_values,
                                                        cdf_object = NULL,
                                                        cdf_grid_size = 16385) {
  if (is.matrix(omega)) {
    n <- nrow(omega)
    if (length(t_values) == 1) t_values <- rep(t_values, n)
    stopifnot(length(t_values) == n)
    return(vapply(seq_len(n), function(i) {
      theoretical_distance_profile_vmf_s1_chordal(
        omega = omega[i, ],
        mu = mu,
        kappa = kappa,
        t_values = t_values[i],
        cdf_object = cdf_object,
        cdf_grid_size = cdf_grid_size
      )
    }, numeric(1)))
  }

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


vmf_s2_projected_density <- function(u, omega, mu, kappa, log = FALSE) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  if (length(omega) != 3 || length(mu) != 3) {
    stop("`omega` and `mu` must both have length 3 for S^2 projected densities.")
  }
  omega <- omega / sqrt(sum(omega^2))
  mu <- mu / sqrt(sum(mu^2))

  u <- as.numeric(u)
  out <- rep(if (log) -Inf else 0, length(u))
  valid <- u >= -1 & u <= 1
  if (!any(valid)) {
    return(out)
  }

  m1 <- sum(mu * omega)
  m1 <- pmin(pmax(m1, -1), 1)
  radial_sq <- pmax(0, 1 - u[valid]^2)
  tangential_sq <- max(0, 1 - m1^2)
  lambda <- kappa * sqrt(radial_sq * tangential_sq)

  log_density <- rotasym::c_vMF(p = 3, kappa = kappa, log = TRUE) +
    kappa * m1 * u[valid] -
    rotasym::c_vMF(p = 2, kappa = lambda, log = TRUE)

  out[valid] <- if (log) log_density else exp(log_density)
  out
}


distance_profile_vmf_s2_integral <- function(omega,
                                             mu,
                                             kappa,
                                             t_values,
                                             distance_type = "chordal",
                                             rel.tol = 1e-8,
                                             abs.tol = 1e-10,
                                             subdivisions = 200L) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  if (length(omega) != 3 || length(mu) != 3) {
    stop("`omega` and `mu` must both have length 3 for S^2 distance profiles.")
  }

  if (is.matrix(omega)) {
    n <- nrow(omega)
    if (length(t_values) == 1) t_values <- rep(t_values, n)
    stopifnot(length(t_values) == n)
    return(vapply(seq_len(n), function(i) {
      distance_profile_vmf_s2_integral(
        omega = omega[i, ],
        mu = mu,
        kappa = kappa,
        t_values = t_values[i],
        distance_type = distance_type,
        rel.tol = rel.tol,
        abs.tol = abs.tol,
        subdivisions = subdivisions
      )
    }, numeric(1)))
  }

  omega <- omega / sqrt(sum(omega^2))
  mu <- mu / sqrt(sum(mu^2))
  distance_type <- match.arg(distance_type, choices = c("chordal", "geodesic"))
  t_values <- as.numeric(t_values)

  vapply(t_values, function(t) {
    a <- sphere_distance_to_dot_threshold(t, distance_type)
    if (a <= -1) return(1)
    if (a >= 1) return(0)
    integrate(
      f = function(u) vmf_s2_projected_density(u, omega = omega, mu = mu, kappa = kappa),
      lower = a,
      upper = 1,
      rel.tol = rel.tol,
      abs.tol = abs.tol,
      subdivisions = subdivisions
    )$value
  }, numeric(1))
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
    scaled_bessel <- besselI(
      kappa[positive],
      nu = nu,
      expon.scaled = TRUE
    )

    if (any(!is.finite(scaled_bessel)) || any(scaled_bessel <= 0)) {
      stop("Could not evaluate the scaled Bessel function for the vMF normalising constant.")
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
    stop("The vMF projected density requires finite vectors on S^q with q >= 2.")
  }

  omega_norm <- sqrt(sum(omega^2))
  if (!is.finite(omega_norm) || omega_norm <= 0) {
    stop("`omega` must have strictly positive norm.")
  }
  omega <- omega / omega_norm

  kappa <- sqrt(sum(xi^2))
  a <- sum(xi * omega)
  b_sq <- profile_derivative_nonnegative_square(
    kappa^2 - a^2,
    scale = max(kappa^2, a^2),
    label = "vMF b^2"
  )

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


vmf_projected_density_canonical <- function(s,
                                            xi = NULL,
                                            omega = NULL,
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
      vmf_log_normalizing_constant_intrinsic(
        q = q - 1L,
        kappa = u[interior_or_q2]
      ) +
      state$a * s[interior_or_q2] +
      power_term
  }

  list(
    density = exp(log_density),
    a = state$a,
    b = state$b,
    u = u,
    one_minus_s2 = one_minus_s2,
    omega = state$omega,
    kappa = state$kappa,
    q = q
  )
}


theoretical_distance_profile_vmf <- function(omega, mu, kappa, t_values, distance_type = "chordal") {
  # If omega is a matrix, vectorize over rows
  if (is.matrix(omega)) {
    n <- nrow(omega)
    # If t_values is scalar, repeat
    if (length(t_values) == 1) t_values <- rep(t_values, n)
    stopifnot(length(t_values) == n)
    return(sapply(1:n, function(i) {
      theoretical_distance_profile_vmf(omega[i, ], mu, kappa, t_values[i], distance_type)
    }))
  }
  if (length(mu) == 2) {
    if (distance_type == "chordal") {
      return(theoretical_distance_profile_vmf_s1_chordal(
        omega, mu, kappa, t_values
      ))
    }

    chordal_t <- sqrt(pmax(
      0,
      2 * (1 - cos(as.numeric(t_values)))
    ))
    return(theoretical_distance_profile_vmf_s1_chordal(
      omega, mu, kappa, chordal_t
    ))
  }
  rho <- sum(mu * omega)
  p <- length(mu)
  log_normalizing_constant <- rotasym::c_vMF(
    p = p,
    kappa = kappa,
    log = TRUE
  )
  sapply(t_values, function(t) {
    threshold <- ifelse(distance_type == "chordal", 1 - (t^2)/2, cos(t))
    density_T <- function(s) {
      exp(
        log_normalizing_constant +
          kappa * rho * s +
          ((p - 3) / 2) * log(1 - s^2) -
          rotasym::c_vMF(
            p = p - 1L,
            kappa = kappa * sqrt((1 - s^2) * (1 - rho^2)),
            log = TRUE
          )
      )
    }
    cdf_at_threshold <- integrate(density_T, lower = -1 + 1e-8, upper = threshold,
                                 rel.tol = 1e-8, abs.tol = 1e-10)$value
    return(1 - cdf_at_threshold)
  })
}


theoretical_distance_profile_vmf_s2_fast <- function(omega,
                                                     mu,
                                                     kappa,
                                                     t_values,
                                                     distance_type = "chordal",
                                                     rel.tol = 1e-8,
                                                     abs.tol = 1e-10) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  if (length(omega) != 3L || length(mu) != 3L) {
    stop("`omega` and `mu` must both have length 3 for S^2 vMF distance profiles.")
  }

  omega <- omega / sqrt(sum(omega^2))
  mu <- mu / sqrt(sum(mu^2))
  distance_type <- match.arg(distance_type, choices = c("chordal", "geodesic"))
  t_values <- as.numeric(t_values)

  rho <- sum(mu * omega)
  rho <- pmin(pmax(rho, -1), 1)
  tangential_norm <- sqrt(pmax(0, 1 - rho^2))
  log_c3 <- rotasym::c_vMF(p = 3, kappa = kappa, log = TRUE)

  vapply(t_values, function(t) {
    threshold <- if (identical(distance_type, "chordal")) {
      1 - (t^2) / 2
    } else {
      cos(t)
    }

    if (!is.finite(threshold) || threshold <= -1) {
      return(1)
    }
    if (threshold >= 1) {
      return(0)
    }

    density_u <- function(u) {
      lambda <- kappa * tangential_norm * sqrt(pmax(0, 1 - u^2))
      log_i0 <- ifelse(
        lambda <= 0,
        0,
        log(besselI(lambda, nu = 0, expon.scaled = TRUE)) + lambda
      )
      exp(log_c3 + kappa * rho * u + log(2 * pi) + log_i0)
    }

    cdf_at_threshold <- integrate(
      f = density_u,
      lower = -1 + 1e-8,
      upper = threshold,
      rel.tol = rel.tol,
      abs.tol = abs.tol
    )$value

    1 - cdf_at_threshold
  }, numeric(1))
}


build_vmf_s2_u_grid <- function(n_u = 4097L) {
  n_u <- as.integer(n_u)
  if (!is.finite(n_u) || n_u < 17L || n_u %% 2L != 1L) {
    stop("`n_u` must be an odd integer >= 17.")
  }

  u_grid <- seq(-1, 1, length.out = n_u)
  list(
    u = u_grid,
    du = u_grid[[2]] - u_grid[[1]],
    sqrt_one_minus_u2 = sqrt(pmax(0, 1 - u_grid^2))
  )
}


vmf_s2_projected_density_matrix <- function(rho,
                                            kappa,
                                            u_grid_object) {
  rho <- as.numeric(rho)
  rho <- pmin(pmax(rho, -1), 1)
  n_u <- length(u_grid_object$u)
  n_rho <- length(rho)

  if (n_rho == 0L) {
    return(matrix(0, nrow = n_u, ncol = 0L))
  }

  if (kappa <= 1e-12) {
    return(matrix(0.5, nrow = n_u, ncol = n_rho))
  }

  sqrt_one_minus_rho2 <- sqrt(pmax(0, 1 - rho^2))
  lambda <- kappa * outer(u_grid_object$sqrt_one_minus_u2, sqrt_one_minus_rho2)
  log_i0 <- matrix(0, nrow = n_u, ncol = n_rho)
  positive_lambda <- lambda > 1e-14
  log_i0[positive_lambda] <- log(besselI(
    lambda[positive_lambda],
    nu = 0,
    expon.scaled = TRUE
  )) + lambda[positive_lambda]

  log_sinh_kappa <- kappa + log1p(-exp(-2 * kappa)) - log(2)
  log_const <- log(kappa) - log(2) - log_sinh_kappa
  log_density <- log_const +
    kappa * outer(u_grid_object$u, rho) +
    log_i0

  exp(log_density)
}


build_vmf_s2_projected_cdf_matrix <- function(rho,
                                              kappa,
                                              n_u = 4097L) {
  u_grid_object <- build_vmf_s2_u_grid(n_u)
  density_matrix <- vmf_s2_projected_density_matrix(
    rho = rho,
    kappa = kappa,
    u_grid_object = u_grid_object
  )
  n_u <- nrow(density_matrix)
  n_rho <- ncol(density_matrix)

  if (n_rho == 0L) {
    return(list(
      u = u_grid_object$u,
      cdf = matrix(0, nrow = n_u, ncol = 0L)
    ))
  }

  increments <- 0.5 * (
    density_matrix[-1, , drop = FALSE] +
      density_matrix[-n_u, , drop = FALSE]
  ) * u_grid_object$du
  cdf_matrix <- rbind(rep(0, n_rho), apply(increments, 2, cumsum))
  cdf_matrix <- sweep(cdf_matrix, 2, cdf_matrix[n_u, ], "/", check.margin = FALSE)
  cdf_matrix[n_u, ] <- 1

  list(
    u = u_grid_object$u,
    cdf = cdf_matrix
  )
}


interpolate_vmf_s2_upper_tail <- function(cdf_values,
                                          u_grid,
                                          a_values) {
  a_values <- pmin(pmax(as.numeric(a_values), -1), 1)
  n_u <- length(u_grid)
  if (n_u < 2L) {
    stop("`u_grid` must have length at least 2.")
  }

  du <- u_grid[[2]] - u_grid[[1]]
  scaled_position <- (a_values - u_grid[[1]]) / du
  left_index <- floor(scaled_position) + 1L
  left_index <- pmin(pmax(left_index, 1L), n_u - 1L)
  lambda <- scaled_position - (left_index - 1L)
  lambda <- pmin(pmax(lambda, 0), 1)

  cdf_left <- cdf_values[left_index]
  cdf_right <- cdf_values[left_index + 1L]
  cdf_at_a <- (1 - lambda) * cdf_left + lambda * cdf_right

  cdf_at_a[a_values <= -1] <- 0
  cdf_at_a[a_values >= 1] <- 1
  1 - cdf_at_a
}


distance_profile_vmf_s2_grid <- function(omega_grid,
                                         mu,
                                         kappa,
                                         t_grid,
                                         distance_type = "geodesic",
                                         n_u = 4097L) {
  omega_grid <- as.matrix(omega_grid)
  mu <- as.numeric(mu)

  if (ncol(omega_grid) != 3L || length(mu) != 3L) {
    stop("`omega_grid` must have 3 columns and `mu` must have length 3.")
  }

  omega_norms <- sqrt(rowSums(omega_grid^2))
  if (any(omega_norms <= 0)) {
    stop("`omega_grid` must contain nonzero rows.")
  }
  omega_grid <- omega_grid / omega_norms
  mu <- mu / sqrt(sum(mu^2))
  distance_type <- match.arg(distance_type, choices = c("chordal", "geodesic"))
  t_grid <- as.numeric(t_grid)

  rho <- as.numeric(omega_grid %*% mu)
  cdf_object <- build_vmf_s2_projected_cdf_matrix(
    rho = rho,
    kappa = kappa,
    n_u = n_u
  )
  a_values <- if (identical(distance_type, "geodesic")) {
    cos(t_grid)
  } else {
    1 - (t_grid^2) / 2
  }
  a_values <- pmin(pmax(a_values, -1), 1)

  output <- t(vapply(seq_along(rho), function(i) {
    interpolate_vmf_s2_upper_tail(
      cdf_values = cdf_object$cdf[, i],
      u_grid = cdf_object$u,
      a_values = a_values
    )
  }, numeric(length(t_grid))))

  output[, t_grid <= 0] <- 0
  if (identical(distance_type, "geodesic")) {
    output[, t_grid >= pi] <- 1
  } else {
    output[, t_grid >= 2] <- 1
  }

  output
}


vmf_s2_legendre_coefficients <- function(kappa, l_max) {
  kappa <- as.numeric(kappa)
  l_max <- as.integer(l_max)

  if (length(kappa) != 1L || !is.finite(kappa) || kappa < 0) {
    stop("`kappa` must be a finite nonnegative scalar.")
  }
  if (length(l_max) != 1L || !is.finite(l_max) || l_max < 0L) {
    stop("`l_max` must be a nonnegative integer.")
  }

  key <- paste0(formatC(kappa, digits = 17, format = "fg"), "::", l_max)
  if (exists(key, envir = vmf_s2_legendre_cache, inherits = FALSE)) {
    return(get(key, envir = vmf_s2_legendre_cache, inherits = FALSE))
  }

  coeffs <- numeric(l_max + 1L)
  coeffs[[1L]] <- 1
  if (l_max > 0L && kappa > 0) {
    ell <- 0:l_max
    ive <- besselI(kappa, nu = ell + 0.5, expon.scaled = TRUE)
    i_ell <- sqrt(pi / (2 * kappa)) * exp(kappa) * ive
    coeffs <- (kappa / sinh(kappa)) * (2 * ell + 1) * i_ell
    coeffs[[1L]] <- 1
  }

  assign(key, coeffs, envir = vmf_s2_legendre_cache)
  coeffs
}


select_vmf_s2_legendre_l_max <- function(kappa,
                                         tail_tol = 1e-10,
                                         min_l = 10L,
                                         max_l = 200L,
                                         tail_length = 5L) {
  kappa <- as.numeric(kappa)
  tail_tol <- as.numeric(tail_tol)
  min_l <- as.integer(min_l)
  max_l <- as.integer(max_l)
  tail_length <- as.integer(tail_length)

  if (length(kappa) != 1L || !is.finite(kappa) || kappa < 0) {
    stop("`kappa` must be a finite nonnegative scalar.")
  }
  if (length(tail_tol) != 1L || !is.finite(tail_tol) || tail_tol <= 0) {
    stop("`tail_tol` must be a strictly positive scalar.")
  }
  if (length(min_l) != 1L || !is.finite(min_l) || min_l < 0L) {
    stop("`min_l` must be a nonnegative integer.")
  }
  if (length(max_l) != 1L || !is.finite(max_l) || max_l < min_l) {
    stop("`max_l` must be an integer not smaller than `min_l`.")
  }
  if (length(tail_length) != 1L || !is.finite(tail_length) || tail_length < 1L) {
    stop("`tail_length` must be a strictly positive integer.")
  }

  coeffs <- vmf_s2_legendre_coefficients(kappa = kappa, l_max = max_l + tail_length)
  abs_coeffs <- abs(coeffs)

  for (l_max_candidate in min_l:max_l) {
    tail_idx <- (l_max_candidate + 2L):(l_max_candidate + tail_length + 1L)
    if (max(abs_coeffs[tail_idx]) <= tail_tol) {
      return(l_max_candidate)
    }
  }

  max_l
}


distance_profile_vmf_s2_legendre <- function(omega,
                                             mu,
                                             kappa,
                                             t_values,
                                             distance_type = "geodesic",
                                             l_max = NULL,
                                             tail_tol = 1e-10) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  if (length(omega) != 3L || length(mu) != 3L) {
    stop("`omega` and `mu` must both have length 3 for S^2 Legendre vMF distance profiles.")
  }

  omega <- omega / sqrt(sum(omega^2))
  mu <- mu / sqrt(sum(mu^2))
  distance_type <- match.arg(distance_type, choices = c("chordal", "geodesic"))
  if (is.null(l_max)) {
    l_max <- select_vmf_s2_legendre_l_max(kappa = kappa, tail_tol = tail_tol)
  }
  coeffs <- vmf_s2_legendre_coefficients(kappa = kappa, l_max = l_max)

  rotational_profile_legendre(
    t = t_values,
    omega = omega,
    mu = mu,
    coeffs = coeffs,
    Lmax = l_max,
    distance_type = distance_type
  )
}


distance_profile_vmf_s2_legendre_grid <- function(omega_grid,
                                                  mu,
                                                  kappa,
                                                  t_grid,
                                                  distance_type = "geodesic",
                                                  l_max = NULL,
                                                  tail_tol = 1e-10) {
  omega_grid <- as.matrix(omega_grid)
  mu <- as.numeric(mu)
  if (ncol(omega_grid) != 3L || length(mu) != 3L) {
    stop("`omega_grid` must have 3 columns and `mu` must have length 3.")
  }

  omega_norms <- sqrt(rowSums(omega_grid^2))
  if (any(omega_norms <= 0)) {
    stop("`omega_grid` must contain nonzero rows.")
  }
  omega_grid <- omega_grid / omega_norms
  mu <- mu / sqrt(sum(mu^2))
  distance_type <- match.arg(distance_type, choices = c("chordal", "geodesic"))
  if (is.null(l_max)) {
    l_max <- select_vmf_s2_legendre_l_max(kappa = kappa, tail_tol = tail_tol)
  }
  coeffs <- vmf_s2_legendre_coefficients(kappa = kappa, l_max = l_max)

  rotational_profile_matrix_legendre(
    t_grid = t_grid,
    omega_grid = omega_grid,
    mu = mu,
    coeffs = coeffs,
    Lmax = l_max,
    distance_type = distance_type
  )
}


distance_profile_vmf_s2_legendre_cvm_grid <- function(X,
                                                      mu,
                                                      kappa,
                                                      l_max = NULL,
                                                      tail_tol = 1e-10) {
  X <- as.matrix(X)
  mu <- as.numeric(mu)

  if (ncol(X) != 3L || length(mu) != 3L) {
    stop("`X` must have 3 columns and `mu` must have length 3.")
  }

  X_norms <- sqrt(rowSums(X^2))
  if (any(X_norms <= 0)) {
    stop("`X` must contain nonzero rows.")
  }
  X <- X / X_norms
  mu <- mu / sqrt(sum(mu^2))
  if (is.null(l_max)) {
    l_max <- select_vmf_s2_legendre_l_max(kappa = kappa, tail_tol = tail_tol)
  }
  coeffs <- vmf_s2_legendre_coefficients(kappa = kappa, l_max = l_max)
  dot_products <- pmin(pmax(X %*% t(X), -1), 1)
  r_values <- as.numeric(X %*% mu)

  1 - rotational_projection_cdf_legendre_matrix(
    x_matrix = dot_products,
    r = r_values,
    coefficients = coeffs
  )
}


distance_profile_vmf_s2_cvm_grid <- function(X,
                                             mu,
                                             kappa,
                                             n_u = 4097L) {
  X <- as.matrix(X)
  mu <- as.numeric(mu)

  if (ncol(X) != 3L || length(mu) != 3L) {
    stop("`X` must have 3 columns and `mu` must have length 3.")
  }

  X_norms <- sqrt(rowSums(X^2))
  if (any(X_norms <= 0)) {
    stop("`X` must contain nonzero rows.")
  }
  X <- X / X_norms
  mu <- mu / sqrt(sum(mu^2))

  rho <- as.numeric(X %*% mu)
  a_matrix <- X %*% t(X)
  a_matrix <- pmin(pmax(a_matrix, -1), 1)

  cdf_object <- build_vmf_s2_projected_cdf_matrix(
    rho = rho,
    kappa = kappa,
    n_u = n_u
  )

  t(vapply(seq_along(rho), function(i) {
    interpolate_vmf_s2_upper_tail(
      cdf_values = cdf_object$cdf[, i],
      u_grid = cdf_object$u,
      a_values = a_matrix[i, ]
    )
  }, numeric(nrow(X))))
}


validate_vmf_s2_grid_profile <- function(n_checks = 200,
                                         kappa_values = c(0.5, 2, 5),
                                         n_u = 4097L,
                                         distance_type = "geodesic",
                                         seed = 1) {
  set.seed(seed)
  errors <- numeric(0)

  for (kappa in kappa_values) {
    mu <- stats::rnorm(3)
    mu <- mu / sqrt(sum(mu^2))
    omega_grid <- matrix(stats::rnorm(n_checks * 3), ncol = 3)
    omega_grid <- omega_grid / sqrt(rowSums(omega_grid^2))
    t_max <- if (identical(distance_type, "geodesic")) pi else 2
    t_grid <- stats::runif(n_checks, 0, t_max)

    fast_matrix <- distance_profile_vmf_s2_grid(
      omega_grid = omega_grid,
      mu = mu,
      kappa = kappa,
      t_grid = t_grid,
      distance_type = distance_type,
      n_u = n_u
    )
    fast_values <- diag(fast_matrix)
    exact_values <- vapply(seq_len(n_checks), function(i) {
      distance_profile_vmf_s2_integral(
        omega = omega_grid[i, ],
        mu = mu,
        kappa = kappa,
        t_values = t_grid[i],
        distance_type = distance_type
      )
    }, numeric(1))

    errors <- c(errors, abs(fast_values - exact_values))
  }

  c(
    max_error = max(errors),
    mean_error = mean(errors),
    q95_error = unname(stats::quantile(errors, probs = 0.95, names = FALSE, type = 8))
  )
}


vmf_profile_derivative_table_xi <- function(omega,
                                            xi,
                                            grid_size = 4097L) {
  grid_size <- as.integer(grid_size)
  if (!is.finite(grid_size) || grid_size < 17L || grid_size %% 2L != 1L) {
    stop("The vMF derivative grid size must be an odd integer of at least 17.")
  }
  s_grid <- seq(-1, 1, length.out = grid_size)
  projected <- vmf_projected_density_canonical(s_grid, xi = xi, omega = omega)
  ratio_over_u <- profile_derivative_bessel_ratio_over_argument(
    projected$u,
    q = projected$q
  )
  C <- projected$one_minus_s2 * ratio_over_u
  integrands <- cbind(
    F = projected$density,
    M1 = s_grid * projected$density,
    MC = C * projected$density
  )
  cumulative <- profile_derivative_cumtrapz(s_grid, integrands)
  colnames(cumulative) <- colnames(integrands)

  list(
    grid = s_grid,
    cumulative = cumulative,
    a = projected$a,
    b = projected$b,
    omega = projected$omega,
    xi = as.numeric(xi),
    kappa = projected$kappa,
    mu = if (projected$kappa > 0) {
      as.numeric(xi) / projected$kappa
    } else {
      c(1, rep.int(0, projected$q))
    },
    q = projected$q,
    density = projected$density,
    C = C
  )
}


vmf_profile_and_derivative_xi <- function(omega,
                                          xi,
                                          t_values,
                                          distance_type = c("geodesic", "chordal"),
                                          grid_size = 4097L,
                                          table = NULL) {
  distance_type <- match.arg(distance_type)
  t_values <- as.numeric(t_values)
  if (any(is.na(t_values))) {
    stop("`t_values` cannot contain missing values.")
  }
  if (is.null(table)) {
    table <- vmf_profile_derivative_table_xi(
      omega = omega,
      xi = xi,
      grid_size = grid_size
    )
  }
  threshold <- if (identical(distance_type, "geodesic")) {
    cos(t_values)
  } else {
    1 - t_values^2 / 2
  }
  threshold <- pmin(pmax(threshold, -1), 1)
  lower_moments <- profile_derivative_interpolate_columns(
    table$grid,
    table$cumulative,
    threshold
  )
  totals <- table$cumulative[nrow(table$cumulative), ]
  upper_moments <- matrix(
    totals,
    nrow = nrow(lower_moments),
    ncol = length(totals),
    byrow = TRUE
  ) - lower_moments
  F_value <- upper_moments[, 1L]
  M1 <- upper_moments[, 2L]
  MC <- upper_moments[, 3L]
  A_value <- if (table$kappa == 0) 0 else A_q(table$kappa, table$q)
  derivative <- outer(M1 - table$a * MC, table$omega) +
    outer(table$kappa * MC - A_value * F_value, table$mu)

  below <- !is.finite(t_values) & t_values < 0 | t_values <= 0
  full <- if (identical(distance_type, "geodesic")) {
    t_values >= pi
  } else {
    t_values >= 2
  }
  full[is.infinite(t_values) & t_values > 0] <- TRUE
  if (any(below)) {
    F_value[below] <- 0
    derivative[below, ] <- 0
  }
  if (any(full)) {
    F_value[full] <- 1
    derivative[full, ] <- 0
  }

  list(
    F = pmin(pmax(F_value, 0), 1),
    derivative = derivative,
    M1 = M1,
    MC = MC,
    table = table
  )
}
