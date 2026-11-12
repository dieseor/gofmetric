
logistic_gaussian_ilr_basis <- function(ambient_dim) {
  ambient_dim <- as.integer(ambient_dim)
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) || ambient_dim < 2L) {
    stop("`ambient_dim` must be an integer greater than or equal to 2.")
  }

  basis <- matrix(0, nrow = ambient_dim, ncol = ambient_dim - 1L)
  for (j in seq_len(ambient_dim - 1L)) {
    basis[seq_len(j), j] <- 1 / sqrt(j * (j + 1))
    basis[j + 1L, j] <- -sqrt(j / (j + 1))
  }

  basis
}


row_softmax_matrix <- function(values) {
  values <- as.matrix(values)
  row_max <- apply(values, 1L, max)
  shifted <- sweep(values, 1L, row_max, FUN = "-")
  exp_shifted <- exp(shifted)
  exp_shifted / rowSums(exp_shifted)
}


coerce_logistic_gaussian_simplex_matrix <- function(data) {
  if (inherits(data, "logistic_gaussian_simplex_data")) {
    return(data$simplex)
  }

  if (is.list(data) && is.null(dim(data))) {
    if (length(data) == 0L) {
      stop("`data` cannot be empty.")
    }
    data <- do.call(rbind, lapply(data, as.numeric))
  } else if (is.vector(data)) {
    data <- matrix(as.numeric(data), nrow = 1L)
  } else {
    data <- as.matrix(data)
  }

  if (!is.matrix(data) || nrow(data) == 0L || ncol(data) < 2L) {
    stop("Logistic Gaussian data must be a non-empty matrix with at least two columns.")
  }

  data
}


normalize_logistic_gaussian_data <- function(data, control = list()) {
  if (inherits(data, "logistic_gaussian_simplex_data")) {
    return(data)
  }

  simplex <- coerce_logistic_gaussian_simplex_matrix(data)
  simplex <- matrix(
    as.numeric(simplex),
    nrow = nrow(simplex),
    ncol = ncol(simplex)
  )

  if (any(!is.finite(simplex))) {
    stop("Logistic Gaussian data must be finite.")
  }
  if (any(simplex <= 0)) {
    stop("Logistic Gaussian data must lie in the interior of the simplex.")
  }

  row_sums <- rowSums(simplex)
  tol <- as.numeric(control$logistic_gaussian_simplex_tol %||% 1e-8)
  if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("`control$logistic_gaussian_simplex_tol` must be a strictly positive finite scalar.")
  }
  if (any(abs(row_sums - 1) > tol)) {
    stop("Logistic Gaussian data rows must sum to 1 up to tolerance.")
  }

  simplex <- simplex / row_sums
  log_simplex <- log(simplex)
  clr_matrix <- log_simplex - rowMeans(log_simplex)
  basis <- logistic_gaussian_ilr_basis(ncol(simplex))
  ilr_matrix <- clr_matrix %*% basis

  structure(
    list(
      simplex = simplex,
      ilr = ilr_matrix,
      basis = basis,
      ambient_dim = ncol(simplex),
      ilr_dim = ncol(simplex) - 1L
    ),
    class = c("logistic_gaussian_simplex_data", "list")
  )
}


logistic_gaussian_ilr_matrix <- function(data, control = list()) {
  normalize_logistic_gaussian_data(data, control)$ilr
}


logistic_gaussian_point_to_ilr <- function(point, ambient_dim = NULL, control = list()) {
  normalized <- normalize_logistic_gaussian_data(point, control)
  if (!is.null(ambient_dim) && normalized$ambient_dim != as.integer(ambient_dim)) {
    stop("Logistic Gaussian point has incompatible ambient dimension.")
  }
  as.numeric(normalized$ilr[1L, , drop = TRUE])
}


logistic_gaussian_ilr_to_simplex <- function(z, ambient_dim = NULL) {
  if (is.vector(z)) {
    z <- matrix(as.numeric(z), nrow = 1L)
  } else {
    z <- as.matrix(z)
  }

  if (nrow(z) == 0L || ncol(z) == 0L || any(!is.finite(z))) {
    stop("`z` must be a non-empty finite matrix.")
  }

  ilr_dim <- ncol(z)
  ambient_dim <- ambient_dim %||% (ilr_dim + 1L)
  ambient_dim <- as.integer(ambient_dim)
  if (ambient_dim != ilr_dim + 1L) {
    stop("`ambient_dim` is incompatible with the number of ilr coordinates.")
  }

  basis <- logistic_gaussian_ilr_basis(ambient_dim)
  clr_matrix <- z %*% t(basis)
  row_softmax_matrix(clr_matrix)
}


rlogistic_gaussian_simplex <- function(n, mu_ilr, Sigma_ilr, control = list()) {
  n <- as.integer(n)
  if (length(n) != 1L || !is.finite(n) || n <= 0L) {
    stop("`n` must be a strictly positive integer.")
  }

  theta <- normalize_logistic_gaussian_theta(
    list(mu_ilr = mu_ilr, Sigma_ilr = Sigma_ilr),
    control = control
  )
  z <- mvtnorm::rmvnorm(n = n, mean = theta$mu_ilr, sigma = theta$Sigma_ilr)
  logistic_gaussian_ilr_to_simplex(z, ambient_dim = theta$ambient_dim)
}


normalize_logistic_gaussian_theta <- function(theta,
                                              ambient_dim = NULL,
                                              control = list()) {
  if (!is.list(theta)) {
    stop("Logistic Gaussian theta must be a list.")
  }

  mu_ilr <- as.numeric(theta$mu_ilr %||% theta$mu)
  Sigma_ilr <- theta$Sigma_ilr %||% theta$Sigma

  if (length(mu_ilr) == 0L || any(!is.finite(mu_ilr))) {
    stop("Logistic Gaussian theta requires a finite vector `mu_ilr`.")
  }

  ambient_dim <- ambient_dim %||% theta$ambient_dim %||% (length(mu_ilr) + 1L)
  ambient_dim <- as.integer(ambient_dim)
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) || ambient_dim < 2L) {
    stop("`ambient_dim` must be an integer greater than or equal to 2.")
  }
  if (length(mu_ilr) != ambient_dim - 1L) {
    stop("Logistic Gaussian theta has incompatible ilr dimension.")
  }

  Sigma_ilr <- as.matrix(Sigma_ilr)
  if (!all(dim(Sigma_ilr) == c(length(mu_ilr), length(mu_ilr)))) {
    stop("Logistic Gaussian theta requires a square covariance matrix `Sigma_ilr`.")
  }
  if (any(!is.finite(Sigma_ilr))) {
    stop("Logistic Gaussian covariance must be finite.")
  }

  Sigma_ilr <- 0.5 * (Sigma_ilr + t(Sigma_ilr))
  tol <- as.numeric(control$logistic_gaussian_cov_tol %||% 1e-10)
  if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("`control$logistic_gaussian_cov_tol` must be a strictly positive finite scalar.")
  }

  eigen_sigma <- eigen(Sigma_ilr, symmetric = TRUE)
  if (any(eigen_sigma$values < -tol)) {
    stop("Logistic Gaussian covariance must be positive semidefinite.")
  }

  eigenvalues_full <- pmax(eigen_sigma$values, 0)
  positive_idx <- eigenvalues_full > tol
  basis <- theta$basis %||% logistic_gaussian_ilr_basis(ambient_dim)

  list(
    mu_ilr = mu_ilr,
    Sigma_ilr = Sigma_ilr,
    basis = basis,
    ambient_dim = ambient_dim,
    ilr_dim = ambient_dim - 1L,
    eigenvalues_full = eigenvalues_full,
    eigenvectors_full = eigen_sigma$vectors,
    positive_idx = positive_idx,
    rank = sum(positive_idx)
  )
}


logistic_gaussian_weighted_covariance <- function(z, prob_weights, center) {
  centered <- sweep(z, 2L, center, FUN = "-")
  crossprod(centered * sqrt(prob_weights))
}


fit_logistic_gaussian_theta <- function(data,
                                        weights = NULL,
                                        null,
                                        unknown_param = "both",
                                        control = list()) {
  normalized <- normalize_logistic_gaussian_data(data, control)
  z <- normalized$ilr

  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least the field `type`.")
  }

  if (identical(null$type, "simple")) {
    return(normalize_logistic_gaussian_theta(
      null$theta,
      ambient_dim = normalized$ambient_dim,
      control = control
    ))
  }

  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }

  unknown_param <- tolower(as.character(unknown_param %||% "both"))
  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported `unknown_param` for the Logistic Gaussian model.")
  }

  prob_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(z), nrow(z))
  } else {
    normalize_probability_weights(weights, nrow(z))
  }

  fixed <- null$fixed %||% list()
  fixed_mu_raw <- fixed$mu_ilr %||% fixed$mu
  fixed_sigma_raw <- fixed$Sigma_ilr %||% fixed$Sigma
  weighted_mean <- colSums(z * prob_weights)

  if (identical(unknown_param, "mu")) {
    if (is.null(fixed_sigma_raw)) {
      stop("Composite Logistic Gaussian null with unknown `mu` requires `null$fixed$Sigma_ilr`.")
    }
    theta_out <- list(
      mu_ilr = weighted_mean,
      Sigma_ilr = normalize_logistic_gaussian_theta(
        list(mu_ilr = rep.int(0, normalized$ilr_dim), Sigma_ilr = fixed_sigma_raw),
        ambient_dim = normalized$ambient_dim,
        control = control
      )$Sigma_ilr
    )
    return(normalize_logistic_gaussian_theta(theta_out, ambient_dim = normalized$ambient_dim, control = control))
  }

  if (identical(unknown_param, "sigma")) {
    if (is.null(fixed_mu_raw)) {
      stop("Composite Logistic Gaussian null with unknown `Sigma` requires `null$fixed$mu_ilr`.")
    }
    fixed_mu <- normalize_logistic_gaussian_theta(
      list(mu_ilr = fixed_mu_raw, Sigma_ilr = diag(normalized$ilr_dim)),
      ambient_dim = normalized$ambient_dim,
      control = control
    )$mu_ilr
    theta_out <- list(
      mu_ilr = fixed_mu,
      Sigma_ilr = logistic_gaussian_weighted_covariance(z, prob_weights, fixed_mu)
    )
    return(normalize_logistic_gaussian_theta(theta_out, ambient_dim = normalized$ambient_dim, control = control))
  }

  theta_out <- list(
    mu_ilr = weighted_mean,
    Sigma_ilr = logistic_gaussian_weighted_covariance(z, prob_weights, weighted_mean)
  )
  normalize_logistic_gaussian_theta(theta_out, ambient_dim = normalized$ambient_dim, control = control)
}


prepare_logistic_gaussian_fast_multiplier <- function(spec,
                                                      data,
                                                      theta_hat,
                                                      ks_prep = NULL,
                                                      cvm_prep = NULL,
                                                      control = list(),
                                                      unknown_param = "both") {
  normalized <- normalize_logistic_gaussian_data(data, control)
  theta_hat <- normalize_logistic_gaussian_theta(theta_hat, ambient_dim = normalized$ambient_dim, control = control)
  d <- theta_hat$ilr_dim
  sigma_vech_hat <- fast_multiplier_vech(theta_hat$Sigma_ilr)
  unknown_param <- tolower(as.character(unknown_param %||% "both"))

  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported `unknown_param` for the fast Logistic Gaussian multiplier bootstrap.")
  }

  par0 <- switch(
    unknown_param,
    mu = theta_hat$mu_ilr,
    sigma = sigma_vech_hat,
    both = c(theta_hat$mu_ilr, sigma_vech_hat)
  )

  gaussian_score_matrix_from_ilr <- function(z, theta) {
    gaussian_score_matrix_vech(
      z, theta$mu_ilr, theta$Sigma_ilr, unknown_param = unknown_param
    )
  }

  gaussian_influence_matrix_from_ilr <- function(z, theta) {
    gaussian_mle_influence_matrix_vech(
      z, theta$mu_ilr, theta$Sigma_ilr, unknown_param = unknown_param
    )
  }

  # Score-MC is the production default for the composite logistic-Gaussian
  # model. The quadrature branch below is retained only for explicit
  # reproducibility/diagnostic calls.
  derivative_control <- fast_multiplier_parse_derivative_control(
    control,
    default_method = "score_mc",
    default_mc_size = 10000L
  )
  z_obs <- normalized$ilr
  store_paper_quantities <- isTRUE(control$fast_multiplier_store_paper_quantities)
  paper_score_obs <- if (store_paper_quantities) {
    gaussian_score_matrix_from_ilr(z_obs, theta_hat)
  } else {
    NULL
  }
  paper_Vhat <- if (store_paper_quantities) {
    fast_multiplier_gaussian_paper_vhat(
      theta_hat$Sigma_ilr,
      unknown_param = unknown_param
    )
  } else {
    NULL
  }
  paper_Vhat_diagnostics <- if (store_paper_quantities) {
    fast_multiplier_matrix_condition_diagnostics(paper_Vhat)
  } else {
    NULL
  }
  paper_influence_obs <- gaussian_influence_matrix_from_ilr(z_obs, theta_hat)

  observed_cvm_distance_matrix <- NULL
  if (!is.null(cvm_prep) && !isTRUE(cvm_prep$light)) {
    observed_cvm_distance_matrix <- cvm_prep$distance_matrix
    if (is.null(observed_cvm_distance_matrix)) {
      observed_cvm_distance_matrix <- spec$distance_matrix(normalized, normalized, control)
    }
    observed_cvm_distance_matrix <- as.matrix(observed_cvm_distance_matrix)
  }

  if (identical(derivative_control$derivative_method, "quadrature")) {
    parameter_index <- switch(
      unknown_param,
      mu = seq_len(d),
      sigma = d + seq_len(d * (d + 1L) / 2L),
      both = seq_len(d + d * (d + 1L) / 2L)
    )
    spectral <- list(
      values = theta_hat$eigenvalues_full,
      vectors = theta_hat$eigenvectors_full
    )
    evaluator <- function(omega_ilr, thresholds) {
      result <- gaussian_ball_profile_quadrature(
        omega = omega_ilr,
        mu = theta_hat$mu_ilr,
        Sigma = theta_hat$Sigma_ilr,
        t_values = thresholds,
        control = control,
        spectral = spectral
      )
      result$derivative <- result$derivative[, parameter_index, drop = FALSE]
      result
    }
    table_result <- gaussian_fast_quadrature_tables(
      data_centers = z_obs,
      ks_centers = if (is.null(ks_prep)) NULL else
        normalize_logistic_gaussian_data(ks_prep$omega_grid, control)$ilr,
      ks_prep = ks_prep,
      cvm_prep = cvm_prep,
      observed_distance_matrix = observed_cvm_distance_matrix,
      evaluator = evaluator
    )
    S_obs <- paper_influence_obs
    Vhat <- diag(ncol(S_obs))
    vhat_diagnostics <- fast_multiplier_deterministic_vhat_diagnostics(
      S_obs = S_obs,
      Vhat = Vhat,
      par0 = par0
    )
    information <- gaussian_fisher_information_vech(
      theta_hat$Sigma_ilr, unknown_param
    )
    quadrature_settings <- gaussian_quadrature_settings(control)
    return(list(
      S_obs = S_obs,
      Vhat = Vhat,
      Psi_aux = matrix(numeric(0), nrow = 0L, ncol = ncol(S_obs)),
      correction_representation = "fitted_mle_influence",
      paper_score_obs = gaussian_score_matrix_vech(
        z_obs, theta_hat$mu_ilr, theta_hat$Sigma_ilr, unknown_param
      ),
      paper_Vhat = -information,
      paper_Vhat_inverse = -solve(information),
      paper_Vhat_method = "analytic_expected_score_jacobian",
      paper_Vhat_diagnostics = fast_multiplier_matrix_condition_diagnostics(
        -information
      ),
      paper_influence_obs = paper_influence_obs,
      vhat_method = "fitted_gaussian_influence_reparameterization",
      vhat_diagnostics = vhat_diagnostics,
      observed_cvm_distance_matrix = observed_cvm_distance_matrix,
      derivative_method_requested = derivative_control$derivative_method_requested,
      derivative_method_effective = "quadrature",
      derivative_method_selection_source =
        derivative_control$derivative_method_selection_source,
      derivative_method = "quadrature",
      derivative_mc_size = NA_integer_,
      derivative_mc_seed = NA_integer_,
      quadrature_settings = quadrature_settings,
      quadrature_diagnostics = table_result$diagnostics,
      D_ks = table_result$D_ks,
      D_cvm = table_result$D_cvm
    ))
  }

  if (!is.null(derivative_control$derivative_mc_seed)) {
    set.seed(derivative_control$derivative_mc_seed)
  }
  aux_sample <- rlogistic_gaussian_simplex(
    n = derivative_control$derivative_mc_size,
    mu_ilr = theta_hat$mu_ilr,
    Sigma_ilr = theta_hat$Sigma_ilr,
    control = control
  )
  z_aux <- logistic_gaussian_ilr_matrix(aux_sample, control)
  Psi_aux <- gaussian_score_matrix_from_ilr(z_aux, theta_hat)
  # `S_obs` and `Vhat` are legacy names required by the shared fast engine.
  # They represent the correction in fitted MLE-influence coordinates, rather
  # than psi_{theta_hat} and Vhat in the paper's notation.
  S_obs <- paper_influence_obs
  Vhat <- diag(ncol(S_obs))
  vhat_diagnostics <- fast_multiplier_vhat_diagnostics(
    S_obs = S_obs,
    Psi_aux = Psi_aux,
    Vhat = Vhat,
    par0 = par0
  )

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
      data = normalized,
      cvm_prep = cvm_prep,
      control = control
    )
  }

  list(
    S_obs = S_obs,
    Vhat = Vhat,
    Psi_aux = Psi_aux,
    correction_representation = "fitted_mle_influence",
    paper_score_obs = paper_score_obs,
    paper_Vhat = paper_Vhat,
    paper_Vhat_inverse = if (store_paper_quantities) solve(paper_Vhat) else NULL,
    paper_Vhat_method = "analytic_expected_score_jacobian",
    paper_Vhat_diagnostics = paper_Vhat_diagnostics,
    paper_influence_obs = paper_influence_obs,
    vhat_method = "fitted_gaussian_influence_reparameterization",
    vhat_diagnostics = vhat_diagnostics,
    observed_cvm_distance_matrix = observed_cvm_distance_matrix,
    derivative_method_requested = derivative_control$derivative_method_requested,
    derivative_method_effective = derivative_control$derivative_method_effective,
    derivative_method_selection_source =
      derivative_control$derivative_method_selection_source,
    derivative_method = derivative_control$derivative_method,
    derivative_mc_size = derivative_control$derivative_mc_size,
    derivative_mc_seed = if (is.null(derivative_control$derivative_mc_seed)) NA_integer_ else derivative_control$derivative_mc_seed,
    D_ks = D_ks,
    D_cvm = D_cvm
  )
}


make_logistic_gaussian_spec <- function(unknown_param = "both") {
  new_model_spec(
    name = "logistic_gaussian_aitchison",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_logistic_gaussian_theta(
        data = data,
        weights = weights,
        null = null,
        unknown_param = unknown_param,
        control = control
      )
    },
    distance_matrix = function(data, omega, control = list()) {
      x <- normalize_logistic_gaussian_data(data, control)
      omega_normalized <- normalize_logistic_gaussian_data(omega, control)

      if (x$ambient_dim != omega_normalized$ambient_dim) {
        stop("`data` and `omega` have incompatible ambient dimensions.")
      }

      x_sq <- rowSums(x$ilr^2)
      omega_sq <- rowSums(omega_normalized$ilr^2)
      sq_distances <- outer(x_sq, omega_sq, FUN = "+") - 2 * (x$ilr %*% t(omega_normalized$ilr))
      sqrt(pmax(sq_distances, 0))
    },
    profile_eval = function(omega, t, theta, control = list()) {
      theta <- normalize_logistic_gaussian_theta(theta, control = control)
      omega_ilr <- logistic_gaussian_point_to_ilr(
        omega,
        ambient_dim = theta$ambient_dim,
        control = control
      )
      derivative_method <- tolower(as.character(
        control$derivative_method %||% ""
      ))
      if (derivative_method %in% c("quadrature", "auto", "deterministic")) {
        return(gaussian_ball_profile_quadrature(
          omega = omega_ilr,
          mu = theta$mu_ilr,
          Sigma = theta$Sigma_ilr,
          t_values = as.numeric(t),
          control = control,
          spectral = list(
            values = theta$eigenvalues_full,
            vectors = theta$eigenvectors_full
          ),
          compute_derivative = FALSE
        )$F)
      }
      evaluate_mvnorm_distance_profile(
        shift = theta$mu_ilr - omega_ilr,
        t_values = as.numeric(t),
        eigenvalues_full = theta$eigenvalues_full,
        eigenvectors_full = theta$eigenvectors_full,
        positive_idx = theta$positive_idx,
        control = mvnormal_quadform_with_label(control, "logistic-Gaussian ilr distance profile")
      )
    },
    normalize_data = normalize_logistic_gaussian_data,
    n_obs = function(data, control = list()) {
      nrow(normalize_logistic_gaussian_data(data, control)$simplex)
    },
    observation_at = function(data, idx, control = list()) {
      normalize_logistic_gaussian_data(data, control)$simplex[idx, , drop = TRUE]
    },
    extras = list(
      profile_matrix_eval = function(omega_grid, t_grid, theta, control = list()) {
        theta <- normalize_logistic_gaussian_theta(theta, control = control)
        omega_normalized <- normalize_logistic_gaussian_data(omega_grid, control)
        if (omega_normalized$ambient_dim != theta$ambient_dim) {
          stop("`omega_grid` has incompatible ambient dimension.")
        }

        shift_matrix <- matrix(
          rep(theta$mu_ilr, each = nrow(omega_normalized$ilr)),
          nrow = nrow(omega_normalized$ilr),
          ncol = length(theta$mu_ilr)
        ) - omega_normalized$ilr
        t_matrix <- matrix(
          rep(as.numeric(t_grid), each = nrow(shift_matrix)),
          nrow = nrow(shift_matrix),
          ncol = length(t_grid)
        )
        derivative_method <- tolower(as.character(
          control$derivative_method %||% ""
        ))
        if (derivative_method %in% c("quadrature", "auto", "deterministic")) {
          spectral <- list(
            values = theta$eigenvalues_full,
            vectors = theta$eigenvectors_full
          )
          return(t(vapply(seq_len(nrow(omega_normalized$ilr)), function(i) {
            gaussian_ball_profile_quadrature(
              omega = omega_normalized$ilr[i, ],
              mu = theta$mu_ilr,
              Sigma = theta$Sigma_ilr,
              t_values = t_matrix[i, ],
              control = control,
              spectral = spectral,
              compute_derivative = FALSE
            )$F
          }, numeric(ncol(t_matrix)))))
        }
        evaluate_mvnorm_distance_profile_matrix(
          shift_matrix = shift_matrix,
          t_matrix = t_matrix,
          eigenvalues_full = theta$eigenvalues_full,
          eigenvectors_full = theta$eigenvectors_full,
          positive_idx = theta$positive_idx,
          control = mvnormal_quadform_with_label(control, "logistic-Gaussian ilr distance-profile grid")
        )
      },
      sample_profile_matrix_eval = function(data, distance_matrix, theta, control = list()) {
        theta <- normalize_logistic_gaussian_theta(theta, control = control)
        data_normalized <- normalize_logistic_gaussian_data(data, control)
        if (data_normalized$ambient_dim != theta$ambient_dim) {
          stop("`data` has incompatible ambient dimension.")
        }

        shift_matrix <- matrix(
          rep(theta$mu_ilr, each = nrow(data_normalized$ilr)),
          nrow = nrow(data_normalized$ilr),
          ncol = length(theta$mu_ilr)
        ) - data_normalized$ilr
        derivative_method <- tolower(as.character(
          control$derivative_method %||% ""
        ))
        if (derivative_method %in% c("quadrature", "auto", "deterministic")) {
          spectral <- list(
            values = theta$eigenvalues_full,
            vectors = theta$eigenvectors_full
          )
          return(t(vapply(seq_len(nrow(data_normalized$ilr)), function(i) {
            gaussian_ball_profile_quadrature(
              omega = data_normalized$ilr[i, ],
              mu = theta$mu_ilr,
              Sigma = theta$Sigma_ilr,
              t_values = distance_matrix[i, ],
              control = control,
              spectral = spectral,
              compute_derivative = FALSE
            )$F
          }, numeric(ncol(distance_matrix)))))
        }
        evaluate_mvnorm_distance_profile_matrix(
          shift_matrix = shift_matrix,
          t_matrix = distance_matrix,
          eigenvalues_full = theta$eigenvalues_full,
          eigenvectors_full = theta$eigenvectors_full,
          positive_idx = theta$positive_idx,
          control = mvnormal_quadform_with_label(control, "logistic-Gaussian ilr sample distance-profile grid")
        )
      },
      score_matrix = function(data, theta, control = list()) {
        theta <- normalize_logistic_gaussian_theta(theta, control = control)
        gaussian_score_matrix_vech(
          logistic_gaussian_ilr_matrix(data, control),
          theta$mu_ilr,
          theta$Sigma_ilr,
          unknown_param = unknown_param
        )
      },
      fisher_information = function(theta, control = list()) {
        theta <- normalize_logistic_gaussian_theta(theta, control = control)
        gaussian_fisher_information_vech(
          theta$Sigma_ilr, unknown_param = unknown_param
        )
      },
      unknown_param = unknown_param,
      distance_type = "aitchison",
      weighted_mle = TRUE,
      fast_multiplier_prepare = function(data,
                                         theta_hat,
                                         ks_prep = NULL,
                                         cvm_prep = NULL,
                                         control = list()) {
        prepare_logistic_gaussian_fast_multiplier(
          spec = make_logistic_gaussian_spec(unknown_param = unknown_param),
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


logistic_gaussian_ar1_covariance <- function(ilr_dim, rho) {
  d <- as.integer(ilr_dim)
  rho <- as.numeric(rho)

  if (length(d) != 1L || !is.finite(d) || d < 1L) {
    stop("`ilr_dim` must be a strictly positive integer.")
  }
  if (length(rho) != 1L || !is.finite(rho) || abs(rho) >= 1) {
    stop("AR(1) parameter `rho` must be a finite scalar in (-1, 1).")
  }

  idx <- seq_len(d)
  rho ^ abs(outer(idx, idx, "-"))
}


logistic_gaussian_ar1_covariance_derivative <- function(ilr_dim, rho) {
  d <- as.integer(ilr_dim)
  rho <- as.numeric(rho)

  if (length(d) != 1L || !is.finite(d) || d < 1L) {
    stop("`ilr_dim` must be a strictly positive integer.")
  }
  if (length(rho) != 1L || !is.finite(rho) || abs(rho) >= 1) {
    stop("AR(1) parameter `rho` must be a finite scalar in (-1, 1).")
  }

  idx <- seq_len(d)
  lag <- abs(outer(idx, idx, "-"))
  out <- matrix(0, nrow = d, ncol = d)
  nz <- lag > 0
  out[nz] <- lag[nz] * rho ^ (lag[nz] - 1)
  out
}


normalize_logistic_gaussian_ar1_theta <- function(theta,
                                                   ambient_dim = NULL,
                                                   control = list()) {
  if (!is.list(theta)) {
    stop("Logistic-Gaussian AR(1) theta must contain `mu_ilr` and `rho`.")
  }

  mu_ilr <- as.numeric(theta$mu_ilr %||% theta$mu)
  rho <- suppressWarnings(as.numeric(theta$rho))

  if (!length(mu_ilr) || any(!is.finite(mu_ilr))) {
    stop("Logistic-Gaussian AR(1) theta requires a finite `mu_ilr` vector.")
  }
  if (length(rho) != 1L || !is.finite(rho) || abs(rho) >= 1) {
    stop("Logistic-Gaussian AR(1) `rho` must lie in (-1, 1).")
  }

  ambient_dim <- as.integer(
    ambient_dim %||% theta$ambient_dim %||% (length(mu_ilr) + 1L)
  )
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) ||
      ambient_dim < 2L || length(mu_ilr) != ambient_dim - 1L) {
    stop("Logistic-Gaussian AR(1) theta has incompatible dimension.")
  }

  d <- ambient_dim - 1L
  Sigma_ilr <- logistic_gaussian_ar1_covariance(d, rho)

  base <- normalize_logistic_gaussian_theta(
    list(mu_ilr = mu_ilr, Sigma_ilr = Sigma_ilr),
    ambient_dim = ambient_dim,
    control = control
  )

  c(base, list(
    rho = rho,
    dSigma_drho = logistic_gaussian_ar1_covariance_derivative(d, rho)
  ))
}


rlogistic_gaussian_ar1 <- function(n, mu_ilr, rho, control = list()) {
  theta <- normalize_logistic_gaussian_ar1_theta(
    list(mu_ilr = mu_ilr, rho = rho),
    control = control
  )

  rlogistic_gaussian_simplex(
    n = n,
    mu_ilr = theta$mu_ilr,
    Sigma_ilr = theta$Sigma_ilr,
    control = control
  )
}


logistic_gaussian_ar1_loglik <- function(data, theta, weights = NULL,
                                          control = list()) {
  normalized <- normalize_logistic_gaussian_data(data, control)
  z <- normalized$ilr

  theta <- normalize_logistic_gaussian_ar1_theta(
    theta,
    ambient_dim = normalized$ambient_dim,
    control = control
  )

  probability_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(z), nrow(z))
  } else {
    normalize_probability_weights(weights, nrow(z))
  }

  centered <- sweep(z, 2L, theta$mu_ilr, FUN = "-")
  Sigma_inv <- solve(theta$Sigma_ilr)
  quadratic <- rowSums((centered %*% Sigma_inv) * centered)
  logdet <- as.numeric(
    determinant(theta$Sigma_ilr, logarithm = TRUE)$modulus
  )

  sum(probability_weights * (
    -0.5 * theta$ilr_dim * log(2 * pi) -
      0.5 * logdet -
      0.5 * quadratic
  ))
}


logistic_gaussian_ar1_score_matrix <- function(data, theta, control = list()) {
  normalized <- normalize_logistic_gaussian_data(data, control)
  z <- normalized$ilr

  theta <- normalize_logistic_gaussian_ar1_theta(
    theta,
    ambient_dim = normalized$ambient_dim,
    control = control
  )

  centered <- sweep(z, 2L, theta$mu_ilr, FUN = "-")
  Sigma_inv <- solve(theta$Sigma_ilr)
  D <- theta$dSigma_drho

  score_mu <- centered %*% Sigma_inv

  A <- Sigma_inv %*% D %*% Sigma_inv
  trace_term <- sum(diag(Sigma_inv %*% D))
  quadratic_term <- rowSums((centered %*% A) * centered)

  score_rho <- -0.5 * trace_term + 0.5 * quadratic_term

  out <- cbind(score_mu, rho = score_rho)
  colnames(out)[seq_len(theta$ilr_dim)] <-
    paste0("mu", seq_len(theta$ilr_dim))
  out
}


logistic_gaussian_ar1_fisher_information <- function(theta, control = list()) {
  theta <- normalize_logistic_gaussian_ar1_theta(theta, control = control)

  d <- theta$ilr_dim
  Sigma_inv <- solve(theta$Sigma_ilr)
  D <- theta$dSigma_drho

  information <- matrix(0, nrow = d + 1L, ncol = d + 1L)
  information[seq_len(d), seq_len(d)] <- Sigma_inv

  K <- Sigma_inv %*% D
  information[d + 1L, d + 1L] <-
    0.5 * sum(diag(K %*% K))

  information
}


logistic_gaussian_ar1_score_jacobian_V <- function(theta, control = list()) {
  -logistic_gaussian_ar1_fisher_information(theta, control = control)
}


logistic_gaussian_ar1_profile_moments <- function(centered,
                                                     probability_weights) {
  centered <- as.matrix(centered)
  probability_weights <- as.numeric(probability_weights)

  n <- nrow(centered)
  d <- ncol(centered)

  if (d < 2L) {
    stop("The AR(1) correlation parameter requires ilr dimension d >= 2.")
  }
  if (length(probability_weights) != n ||
      any(!is.finite(probability_weights)) ||
      any(probability_weights < 0)) {
    stop("Invalid probability weights in AR(1) profile likelihood.")
  }

  weight_sum <- sum(probability_weights)
  if (!is.finite(weight_sum) || weight_sum <= 0) {
    stop("AR(1) profile-likelihood weights must have positive total mass.")
  }
  probability_weights <- probability_weights / weight_sum

  A <- sum(
    probability_weights * rowSums(centered^2)
  )

  B <- sum(
    probability_weights *
      rowSums(
        centered[, seq_len(d - 1L), drop = FALSE] *
          centered[, 2:d, drop = FALSE]
      )
  )

  C <- if (d > 2L) {
    sum(
      probability_weights *
        rowSums(centered[, 2:(d - 1L), drop = FALSE]^2)
    )
  } else {
    0
  }

  list(
    d = d,
    A = A,
    B = B,
    C = C
  )
}


logistic_gaussian_ar1_profile_loglik_from_moments <- function(rho, moments) {
  rho <- as.numeric(rho)

  if (length(rho) != 1L || !is.finite(rho) || abs(rho) >= 1) {
    return(-Inf)
  }

  d <- moments$d
  A <- moments$A
  B <- moments$B
  C <- moments$C

  one_minus_rho2 <- 1 - rho^2

  -0.5 * (
    (d - 1L) * log1p(-rho^2) +
      (A + rho^2 * C - 2 * rho * B) / one_minus_rho2
  )
}


fit_logistic_gaussian_ar1_rho_optimize <- function(
    centered,
    probability_weights,
    rho_bound = 0.995,
    rho_tol = 1e-9) {

  centered <- as.matrix(centered)
  d <- ncol(centered)

  profile_loglik <- function(rho) {
    Sigma <- logistic_gaussian_ar1_covariance(d, rho)
    Sigma_inv <- solve(Sigma)
    logdet <- as.numeric(
      determinant(Sigma, logarithm = TRUE)$modulus
    )
    quadratic <- rowSums((centered %*% Sigma_inv) * centered)

    sum(
      probability_weights *
        (-0.5 * logdet - 0.5 * quadratic)
    )
  }

  opt <- stats::optimize(
    f = profile_loglik,
    interval = c(-rho_bound, rho_bound),
    maximum = TRUE,
    tol = rho_tol
  )

  list(
    rho = opt$maximum,
    objective = opt$objective,
    method = "profile_optimize_1d"
  )
}


fit_logistic_gaussian_ar1_rho_global <- function(
    centered,
    probability_weights,
    rho_bound = 0.995,
    root_imag_tol = 1e-9) {

  centered <- as.matrix(centered)
  d <- ncol(centered)

  if (d < 2L) {
    stop("The AR(1) correlation parameter requires ilr dimension d >= 2.")
  }

  rho_bound <- as.numeric(rho_bound)
  if (length(rho_bound) != 1L || !is.finite(rho_bound) ||
      rho_bound <= 0 || rho_bound >= 1) {
    stop("`rho_bound` must lie in (0,1).")
  }

  root_imag_tol <- as.numeric(root_imag_tol)
  if (length(root_imag_tol) != 1L || !is.finite(root_imag_tol) ||
      root_imag_tol <= 0) {
    stop("`root_imag_tol` must be strictly positive.")
  }

  moments <- logistic_gaussian_ar1_profile_moments(
    centered = centered,
    probability_weights = probability_weights
  )

  A <- moments$A
  B <- moments$B
  C <- moments$C

  # polyroot() expects coefficients in increasing powers:
  # a0 + a1*rho + a2*rho^2 + a3*rho^3.
  coefficients <- c(
    B,
    (d - 1L) - (A + C),
    B,
    -(d - 1L)
  )

  roots <- polyroot(coefficients)

  real_roots <- Re(roots[
    abs(Im(roots)) <= root_imag_tol *
      pmax(1, abs(Re(roots)))
  ])

  interior_roots <- real_roots[
    real_roots > -rho_bound &
      real_roots < rho_bound
  ]

  candidates <- unique(c(
    -rho_bound,
    interior_roots,
    rho_bound
  ))

  objectives <- vapply(
    candidates,
    logistic_gaussian_ar1_profile_loglik_from_moments,
    numeric(1),
    moments = moments
  )

  best <- which.max(objectives)

  list(
    rho = candidates[[best]],
    objective = objectives[[best]],
    method = "global_profile_cubic_roots",
    stationary_roots = sort(interior_roots),
    candidates = candidates,
    candidate_objectives = objectives,
    at_boundary = abs(candidates[[best]]) >= rho_bound - 1e-12,
    moments = moments
  )
}


fit_logistic_gaussian_ar1_theta <- function(data, weights = NULL, null,
                                             control = list()) {
  normalized <- normalize_logistic_gaussian_data(data, control)
  z <- normalized$ilr

  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least `type`.")
  }

  if (identical(null$type, "simple")) {
    return(normalize_logistic_gaussian_ar1_theta(
      null$theta,
      ambient_dim = normalized$ambient_dim,
      control = control
    ))
  }

  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }

  if (normalized$ilr_dim < 2L) {
    stop("The Logistic-Gaussian AR(1) model with unknown rho requires d >= 2.")
  }

  probability_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(z), nrow(z))
  } else {
    normalize_probability_weights(weights, nrow(z))
  }

  # Exact profiled MLE:
  # for every fixed rho, the Gaussian MLE of mu is the weighted mean.
  mu_hat <- colSums(z * probability_weights)
  centered <- sweep(z, 2L, mu_hat, FUN = "-")

  rho_bound <- as.numeric(
    control$logistic_gaussian_ar1_fit_bound %||% 0.995
  )
  if (length(rho_bound) != 1L || !is.finite(rho_bound) ||
      rho_bound <= 0 || rho_bound >= 1) {
    stop("`control$logistic_gaussian_ar1_fit_bound` must lie in (0,1).")
  }

  root_imag_tol <- as.numeric(
    control$logistic_gaussian_ar1_root_imag_tol %||% 1e-9
  )
  if (length(root_imag_tol) != 1L || !is.finite(root_imag_tol) ||
      root_imag_tol <= 0) {
    stop("`control$logistic_gaussian_ar1_root_imag_tol` must be positive.")
  }

  rho_fit <- fit_logistic_gaussian_ar1_rho_global(
    centered = centered,
    probability_weights = probability_weights,
    rho_bound = rho_bound,
    root_imag_tol = root_imag_tol
  )

  rho_hat <- rho_fit$rho

  fit <- normalize_logistic_gaussian_ar1_theta(
    list(mu_ilr = mu_hat, rho = rho_hat),
    ambient_dim = normalized$ambient_dim,
    control = control
  )

  fit$loglik <- logistic_gaussian_ar1_loglik(
    normalized,
    fit,
    probability_weights,
    control
  )

  fit$fit_diagnostics <- list(
    weighted = !is.null(weights),
    optimizer = rho_fit$method,
    covariance_shape = "AR1",
    rho_bound = rho_bound,
    rho_at_boundary = rho_fit$at_boundary,
    rho_stationary_roots = rho_fit$stationary_roots,
    rho_candidate_objectives = rho_fit$candidate_objectives
  )

  fit
}


prepare_logistic_gaussian_ar1_fast_multiplier <- function(spec, data, theta_hat,
                                                           ks_prep = NULL,
                                                           cvm_prep = NULL,
                                                           control = list()) {
  normalized <- normalize_logistic_gaussian_data(data, control)

  theta_hat <- normalize_logistic_gaussian_ar1_theta(
    theta_hat,
    ambient_dim = normalized$ambient_dim,
    control = control
  )

  d <- theta_hat$ilr_dim
  par0 <- c(theta_hat$mu_ilr, theta_hat$rho)

  state_from_par <- function(par) {
    par <- as.numeric(par)
    if (length(par) != d + 1L) {
      stop("Logistic-Gaussian AR(1) parameter vector has incompatible dimension.")
    }

    normalize_logistic_gaussian_ar1_theta(
      list(
        mu_ilr = par[seq_len(d)],
        rho = par[[d + 1L]]
      ),
      ambient_dim = normalized$ambient_dim,
      control = control
    )
  }

  score_matrix_fn <- function(sample, par) {
    logistic_gaussian_ar1_score_matrix(
      sample,
      state_from_par(par),
      control = control
    )
  }

  sample_fn <- function(n_aux, par) {
    state <- state_from_par(par)

    rlogistic_gaussian_ar1(
      n = n_aux,
      mu_ilr = state$mu_ilr,
      rho = state$rho,
      control = control
    )
  }

  fisher_hat <- logistic_gaussian_ar1_fisher_information(
    theta_hat,
    control
  )

  prepared <- prepare_fast_multiplier_score_model(
    spec = spec,
    data = normalized$simplex,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control,
    par0 = par0,
    score_matrix_fn = score_matrix_fn,
    sample_fn = sample_fn,
    vhat_fn = function(data, par0, S_obs, aux_sample, Psi_aux) fisher_hat
  )

  prepared$vhat_method <- "logistic_gaussian_ar1_analytic_fisher"
  prepared$paper_Vhat <- -fisher_hat
  prepared$paper_Vhat_inverse <- solve(-fisher_hat)
  prepared$paper_Vhat_method <- "analytic_ar1_score_jacobian"
  prepared$paper_Vhat_diagnostics <-
    fast_multiplier_matrix_condition_diagnostics(-fisher_hat)
  prepared$score_parameterization <- "beta=(mu_ilr,rho)"
  prepared$auxiliary_sampler <- "logistic_gaussian_ar1"
  prepared$covariance_shape <- theta_hat$Sigma_ilr

  prepared
}


make_logistic_gaussian_ar1_spec <- function() {
  # Reuse the existing Aitchison-distance and LG profile machinery.
  spec <- make_logistic_gaussian_spec(unknown_param = "both")

  base_profile_eval <- spec$profile_eval
  base_profile_matrix_eval <- spec$profile_matrix_eval
  base_sample_profile_matrix_eval <- spec$sample_profile_matrix_eval

  spec$name <- "logistic_gaussian_ar1_aitchison"

  spec$fit_theta <- function(data, weights = NULL, null, control = list()) {
    fit_logistic_gaussian_ar1_theta(data, weights, null, control)
  }

  spec$normalize_data <- normalize_logistic_gaussian_data

  spec$profile_eval <- function(omega, t, theta, control = list()) {
    fitted <- normalize_logistic_gaussian_ar1_theta(
      theta,
      control = control
    )

    base_profile_eval(
      omega,
      t,
      list(
        mu_ilr = fitted$mu_ilr,
        Sigma_ilr = fitted$Sigma_ilr
      ),
      control
    )
  }

  if (is.function(base_profile_matrix_eval)) {
    spec$profile_matrix_eval <- function(omega_grid, t_grid, theta,
                                         control = list()) {
      fitted <- normalize_logistic_gaussian_ar1_theta(
        theta,
        control = control
      )

      base_profile_matrix_eval(
        omega_grid,
        t_grid,
        list(
          mu_ilr = fitted$mu_ilr,
          Sigma_ilr = fitted$Sigma_ilr
        ),
        control
      )
    }
  }

  if (is.function(base_sample_profile_matrix_eval)) {
    spec$sample_profile_matrix_eval <- function(data, distance_matrix, theta,
                                                control = list()) {
      fitted <- normalize_logistic_gaussian_ar1_theta(
        theta,
        control = control
      )

      base_sample_profile_matrix_eval(
        data,
        distance_matrix,
        list(
          mu_ilr = fitted$mu_ilr,
          Sigma_ilr = fitted$Sigma_ilr
        ),
        control
      )
    }
  }

  spec$score_matrix <- logistic_gaussian_ar1_score_matrix
  spec$fisher_information <- logistic_gaussian_ar1_fisher_information
  spec$score_jacobian_V <- logistic_gaussian_ar1_score_jacobian_V
  spec$weighted_mle <- TRUE

  spec$fast_multiplier_prepare <- function(data, theta_hat,
                                            ks_prep = NULL,
                                            cvm_prep = NULL,
                                            control = list()) {
    prepare_logistic_gaussian_ar1_fast_multiplier(
      spec = make_logistic_gaussian_ar1_spec(),
      data = data,
      theta_hat = theta_hat,
      ks_prep = ks_prep,
      cvm_prep = cvm_prep,
      control = control
    )
  }

  validate_model_spec(spec)
  spec
}
