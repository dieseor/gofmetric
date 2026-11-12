
normalize_normal_data <- function(data, control = list()) {
  if (is.matrix(data) || is.data.frame(data)) {
    if (ncol(as.matrix(data)) != 1L) {
      stop("Normal data must be a numeric vector or a one-column matrix/data frame.")
    }
    data <- as.matrix(data)[, 1]
  }

  data <- as.numeric(data)
  if (length(data) == 0) {
    stop("`data` cannot be empty.")
  }
  if (any(!is.finite(data))) {
    stop("Normal data must be finite.")
  }

  data
}


normalize_normal_theta <- function(theta) {
  if (is.numeric(theta) && length(theta) == 2L && is.null(names(theta))) {
    theta <- list(mu = theta[[1]], sigma = theta[[2]])
  }

  if (!is.list(theta)) {
    stop("Normal theta must be a list with entries `mu` and `sigma`.")
  }

  mu <- as.numeric(theta$mu)
  sigma <- as.numeric(theta$sigma)

  if (length(mu) != 1L || !is.finite(mu)) {
    stop("Normal theta requires a finite scalar `mu`.")
  }
  if (length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) {
    stop("Normal theta requires a strictly positive finite scalar `sigma`.")
  }

  list(mu = mu, sigma = sigma)
}


fit_normal_theta <- function(data,
                             weights = NULL,
                             null,
                             unknown_param = NULL,
                             control = list()) {
  x <- normalize_normal_data(data, control)

  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least the field `type`.")
  }

  if (identical(null$type, "simple")) {
    return(normalize_normal_theta(null$theta))
  }

  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }

  if (is.null(unknown_param)) {
    stop("Normal composite null requires `unknown_param` in the spec.")
  }

  fixed <- null$fixed %||% list()
  prob_weights <- if (is.null(weights)) {
    rep.int(1 / length(x), length(x))
  } else {
    normalize_probability_weights(weights, length(x))
  }

  weighted_mean <- function(values) {
    sum(prob_weights * values)
  }

  weighted_sigma <- function(values, center) {
    sqrt(sum(prob_weights * (values - center)^2))
  }

  if (identical(unknown_param, "mu")) {
    sigma_fixed <- as.numeric(fixed$sigma)
    if (length(sigma_fixed) != 1L || !is.finite(sigma_fixed) || sigma_fixed <= 0) {
      stop("Composite normal null with unknown `mu` requires `null$fixed$sigma`.")
    }
    return(list(mu = weighted_mean(x), sigma = sigma_fixed))
  }

  if (identical(unknown_param, "sigma")) {
    mu_fixed <- as.numeric(fixed$mu)
    if (length(mu_fixed) != 1L || !is.finite(mu_fixed)) {
      stop("Composite normal null with unknown `sigma` requires `null$fixed$mu`.")
    }
    return(list(mu = mu_fixed, sigma = weighted_sigma(x, mu_fixed)))
  }

  if (identical(unknown_param, "both")) {
    mu_hat <- weighted_mean(x)
    return(list(mu = mu_hat, sigma = weighted_sigma(x, mu_hat)))
  }

  stop("Unsupported `unknown_param` for the normal model.")
}


prepare_normal_fast_multiplier <- function(spec,
                                           data,
                                           theta_hat,
                                           ks_prep = NULL,
                                           cvm_prep = NULL,
                                           control = list(),
                                           unknown_param = "both") {
  x <- normalize_normal_data(data, control)
  theta_hat <- normalize_normal_theta(theta_hat)
  unknown_param <- tolower(as.character(unknown_param %||% "both"))

  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported `unknown_param` for the fast normal multiplier bootstrap.")
  }

  par0 <- switch(
    unknown_param,
    mu = c(theta_hat$mu),
    sigma = c(log(theta_hat$sigma)),
    both = c(theta_hat$mu, log(theta_hat$sigma))
  )

  state_from_par <- function(par) {
    if (identical(unknown_param, "mu")) {
      normalize_normal_theta(list(mu = par[[1L]], sigma = theta_hat$sigma))
    } else if (identical(unknown_param, "sigma")) {
      normalize_normal_theta(list(mu = theta_hat$mu, sigma = exp(par[[1L]])))
    } else {
      normalize_normal_theta(list(mu = par[[1L]], sigma = exp(par[[2L]])))
    }
  }

  score_matrix_fn <- function(sample, par) {
    theta <- state_from_par(par)
    sample <- normalize_normal_data(sample)
    centered <- sample - theta$mu
    sigma_sq <- theta$sigma^2

    if (identical(unknown_param, "mu")) {
      return(matrix(centered / sigma_sq, ncol = 1L))
    }
    if (identical(unknown_param, "sigma")) {
      return(matrix(-1 + (centered^2) / sigma_sq, ncol = 1L))
    }

    cbind(
      centered / sigma_sq,
      -1 + (centered^2) / sigma_sq
    )
  }

  sample_fn <- function(n_aux, par) {
    theta <- state_from_par(par)
    stats::rnorm(n_aux, mean = theta$mu, sd = theta$sigma)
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


make_normal_spec <- function(unknown_param = NULL) {
  new_model_spec(
    name = "normal",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_normal_theta(
        data = data,
        weights = weights,
        null = null,
        unknown_param = unknown_param,
        control = control
      )
    },
    distance_matrix = function(data, omega, control = list()) {
      x <- normalize_normal_data(data, control)
      omega_vec <- as.numeric(omega)
      if (length(omega_vec) == 0) {
        stop("`omega` cannot be empty.")
      }
      abs(outer(x, omega_vec, FUN = "-"))
    },
    profile_eval = function(omega, t, theta, control = list()) {
      theta <- normalize_normal_theta(theta)
      theoretical_distance_profile_normal(
        omega = as.numeric(omega),
        mu = theta$mu,
        sigma = theta$sigma,
        t_values = as.numeric(t)
      )
    },
    normalize_data = normalize_normal_data,
    n_obs = function(data, control = list()) {
      length(normalize_normal_data(data, control))
    },
    observation_at = function(data, idx, control = list()) {
      normalize_normal_data(data, control)[[idx]]
    },
    extras = list(
      profile_matrix_eval = function(omega_grid, t_grid, theta, control = list()) {
        if (!identical(distance_profile_backend_current(), "cpp")) return(NULL)
        theta <- normalize_normal_theta(theta)
        omega_vec <- as.numeric(omega_grid)
        t_matrix <- matrix(
          rep(as.numeric(t_grid), each = length(omega_vec)),
          nrow = length(omega_vec),
          ncol = length(t_grid)
        )
        distance_profile_cpp_call(
          "cpp_dp_normal_profile_matrix",
          omega_vec,
          t_matrix,
          theta$mu,
          theta$sigma
        )
      },
      sample_profile_matrix_eval = function(data, distance_matrix, theta, control = list()) {
        if (!identical(distance_profile_backend_current(), "cpp")) return(NULL)
        theta <- normalize_normal_theta(theta)
        x <- normalize_normal_data(data, control)
        distance_profile_cpp_call(
          "cpp_dp_normal_profile_matrix",
          x,
          as.matrix(distance_matrix),
          theta$mu,
          theta$sigma
        )
      },
      unknown_param = unknown_param,
      fast_multiplier_prepare = function(data,
                                         theta_hat,
                                         ks_prep = NULL,
                                         cvm_prep = NULL,
                                         control = list()) {
        if (is.null(unknown_param)) {
          stop("The fast normal multiplier bootstrap requires `unknown_param` in the model spec.")
        }
        prepare_normal_fast_multiplier(
          spec = make_normal_spec(unknown_param = unknown_param),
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


normalize_mvnormal_data <- function(data, control = list()) {
  if (is.vector(data)) {
    data <- matrix(as.numeric(data), nrow = 1L)
  } else {
    data <- as.matrix(data)
  }

  if (!is.matrix(data) || nrow(data) == 0L || ncol(data) == 0L) {
    stop("Multivariate normal data must be a non-empty matrix.")
  }

  data <- matrix(
    as.numeric(data),
    nrow = nrow(data),
    ncol = ncol(data)
  )

  if (any(!is.finite(data))) {
    stop("Multivariate normal data must be finite.")
  }

  data
}


normalize_mvnormal_theta <- function(theta,
                                     ambient_dim = NULL,
                                     control = list()) {
  if (!is.list(theta)) {
    stop("Multivariate normal theta must be a list containing `mu` and `Sigma`.")
  }

  mu <- as.numeric(theta$mu)
  Sigma <- theta$Sigma

  if (length(mu) == 0L || any(!is.finite(mu))) {
    stop("Multivariate normal theta requires a finite vector `mu`.")
  }

  ambient_dim <- ambient_dim %||% theta$ambient_dim %||% length(mu)
  ambient_dim <- as.integer(ambient_dim)
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) || ambient_dim < 1L) {
    stop("`ambient_dim` must be a strictly positive integer.")
  }
  if (length(mu) != ambient_dim) {
    stop("Multivariate normal theta has incompatible dimension.")
  }

  Sigma <- as.matrix(Sigma)
  if (!all(dim(Sigma) == c(ambient_dim, ambient_dim))) {
    stop("Multivariate normal theta requires a square covariance matrix `Sigma`.")
  }
  if (any(!is.finite(Sigma))) {
    stop("Multivariate normal covariance must be finite.")
  }

  Sigma <- 0.5 * (Sigma + t(Sigma))
  tol <- as.numeric(control$mvnormal_cov_tol %||% control$logistic_gaussian_cov_tol %||% 1e-10)
  if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("`control$mvnormal_cov_tol` must be a strictly positive finite scalar.")
  }

  eigen_sigma <- eigen(Sigma, symmetric = TRUE)
  if (any(eigen_sigma$values < -tol)) {
    stop("Multivariate normal covariance must be positive semidefinite.")
  }

  eigenvalues_full <- pmax(eigen_sigma$values, 0)
  positive_idx <- eigenvalues_full > tol

  list(
    mu = mu,
    Sigma = Sigma,
    ambient_dim = ambient_dim,
    eigenvalues_full = eigenvalues_full,
    eigenvectors_full = eigen_sigma$vectors,
    positive_idx = positive_idx,
    rank = sum(positive_idx)
  )
}


mvnormal_weighted_covariance <- function(x, prob_weights, center) {
  centered <- sweep(x, 2L, center, FUN = "-")
  crossprod(centered * sqrt(prob_weights))
}


rmvnormal_euclidean <- function(n, mu, Sigma, control = list()) {
  n <- as.integer(n)
  if (length(n) != 1L || !is.finite(n) || n <= 0L) {
    stop("`n` must be a strictly positive integer.")
  }

  theta <- normalize_mvnormal_theta(
    list(mu = mu, Sigma = Sigma),
    control = control
  )

  mvtnorm::rmvnorm(n = n, mean = theta$mu, sigma = theta$Sigma)
}


fit_mvnormal_theta <- function(data,
                               weights = NULL,
                               null,
                               unknown_param = "both",
                               control = list()) {
  x <- normalize_mvnormal_data(data, control)

  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least the field `type`.")
  }

  if (identical(null$type, "simple")) {
    return(normalize_mvnormal_theta(
      null$theta,
      ambient_dim = ncol(x),
      control = control
    ))
  }

  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }

  unknown_param <- tolower(as.character(unknown_param %||% "both"))
  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported `unknown_param` for the multivariate normal model.")
  }

  prob_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights, nrow(x))
  }

  fixed <- null$fixed %||% list()
  fixed_mu_raw <- fixed$mu
  fixed_sigma_raw <- fixed$Sigma
  weighted_mean <- colSums(x * prob_weights)

  if (identical(unknown_param, "mu")) {
    if (is.null(fixed_sigma_raw)) {
      stop("Composite multivariate normal null with unknown `mu` requires `null$fixed$Sigma`.")
    }
    theta_out <- list(
      mu = weighted_mean,
      Sigma = normalize_mvnormal_theta(
        list(mu = rep.int(0, ncol(x)), Sigma = fixed_sigma_raw),
        ambient_dim = ncol(x),
        control = control
      )$Sigma
    )
    return(normalize_mvnormal_theta(theta_out, ambient_dim = ncol(x), control = control))
  }

  if (identical(unknown_param, "sigma")) {
    if (is.null(fixed_mu_raw)) {
      stop("Composite multivariate normal null with unknown `Sigma` requires `null$fixed$mu`.")
    }
    fixed_mu <- normalize_mvnormal_theta(
      list(mu = fixed_mu_raw, Sigma = diag(ncol(x))),
      ambient_dim = ncol(x),
      control = control
    )$mu
    theta_out <- list(
      mu = fixed_mu,
      Sigma = mvnormal_weighted_covariance(x, prob_weights, fixed_mu)
    )
    return(normalize_mvnormal_theta(theta_out, ambient_dim = ncol(x), control = control))
  }

  theta_out <- list(
    mu = weighted_mean,
    Sigma = mvnormal_weighted_covariance(x, prob_weights, weighted_mean)
  )
  normalize_mvnormal_theta(theta_out, ambient_dim = ncol(x), control = control)
}


prepare_mvnormal_fast_multiplier <- function(spec,
                                             data,
                                             theta_hat,
                                             ks_prep = NULL,
                                             cvm_prep = NULL,
                                             control = list(),
                                             unknown_param = "both") {
  normalized <- normalize_mvnormal_data(data, control)
  theta_hat <- normalize_mvnormal_theta(theta_hat, ambient_dim = ncol(normalized), control = control)
  d <- theta_hat$ambient_dim
  sigma_vech_hat <- fast_multiplier_vech(theta_hat$Sigma)
  unknown_param <- tolower(as.character(unknown_param %||% "both"))

  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported `unknown_param` for the fast multivariate normal multiplier bootstrap.")
  }

  par0 <- switch(
    unknown_param,
    mu = theta_hat$mu,
    sigma = sigma_vech_hat,
    both = c(theta_hat$mu, sigma_vech_hat)
  )

  gaussian_score_matrix_from_matrix <- function(x, theta) {
    gaussian_score_matrix_vech(
      x, theta$mu, theta$Sigma, unknown_param = unknown_param
    )
  }

  gaussian_influence_matrix_from_matrix <- function(x, theta) {
    gaussian_mle_influence_matrix_vech(
      x, theta$mu, theta$Sigma, unknown_param = unknown_param
    )
  }

  # Score-MC is the production default for the composite multivariate-normal
  # model. The quadrature branch below is retained only for explicit
  # reproducibility/diagnostic calls.
  derivative_control <- fast_multiplier_parse_derivative_control(
    control,
    default_method = "score_mc",
    default_mc_size = 10000L
  )
  store_paper_quantities <- isTRUE(control$fast_multiplier_store_paper_quantities)
  paper_score_obs <- if (store_paper_quantities) {
    gaussian_score_matrix_from_matrix(normalized, theta_hat)
  } else {
    NULL
  }
  paper_Vhat <- if (store_paper_quantities) {
    fast_multiplier_gaussian_paper_vhat(
      theta_hat$Sigma,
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
  paper_influence_obs <- gaussian_influence_matrix_from_matrix(normalized, theta_hat)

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
    evaluator <- function(omega, thresholds) {
      result <- gaussian_ball_profile_quadrature(
        omega = omega,
        mu = theta_hat$mu,
        Sigma = theta_hat$Sigma,
        t_values = thresholds,
        control = control,
        spectral = spectral
      )
      result$derivative <- result$derivative[, parameter_index, drop = FALSE]
      result
    }
    table_result <- gaussian_fast_quadrature_tables(
      data_centers = normalized,
      ks_centers = if (is.null(ks_prep)) NULL else
        normalize_mvnormal_data(ks_prep$omega_grid, control),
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
    quadrature_settings <- gaussian_quadrature_settings(control)
    return(list(
      S_obs = S_obs,
      Vhat = Vhat,
      Psi_aux = matrix(numeric(0), nrow = 0L, ncol = ncol(S_obs)),
      correction_representation = "fitted_mle_influence",
      paper_score_obs = gaussian_score_matrix_vech(
        normalized, theta_hat$mu, theta_hat$Sigma, unknown_param
      ),
      paper_Vhat = -gaussian_fisher_information_vech(
        theta_hat$Sigma, unknown_param
      ),
      paper_Vhat_inverse = -solve(gaussian_fisher_information_vech(
        theta_hat$Sigma, unknown_param
      )),
      paper_Vhat_method = "analytic_expected_score_jacobian",
      paper_Vhat_diagnostics = fast_multiplier_matrix_condition_diagnostics(
        -gaussian_fisher_information_vech(theta_hat$Sigma, unknown_param)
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
  aux_sample <- rmvnormal_euclidean(
    n = derivative_control$derivative_mc_size,
    mu = theta_hat$mu,
    Sigma = theta_hat$Sigma,
    control = control
  )
  Psi_aux <- gaussian_score_matrix_from_matrix(aux_sample, theta_hat)
  # The generic fast engine predates the paper notation.  Its `S_obs` and
  # `Vhat` fields encode the correction in influence coordinates.  They are
  # not respectively psi_{theta_hat} and Vhat from the paper: explicitly,
  # S_obs = - paper_Vhat^{-1} paper_score_obs and the internal metric is I.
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


make_mvnormal_spec <- function(unknown_param = "both") {
  new_model_spec(
    name = "mvnormal_euclidean",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_mvnormal_theta(
        data = data,
        weights = weights,
        null = null,
        unknown_param = unknown_param,
        control = control
      )
    },
    distance_matrix = function(data, omega, control = list()) {
      x <- normalize_mvnormal_data(data, control)
      omega_matrix <- normalize_mvnormal_data(omega, control)

      if (ncol(x) != ncol(omega_matrix)) {
        stop("`data` and `omega` have incompatible ambient dimensions.")
      }

      x_sq <- rowSums(x^2)
      omega_sq <- rowSums(omega_matrix^2)
      sq_distances <- outer(x_sq, omega_sq, FUN = "+") - 2 * (x %*% t(omega_matrix))
      sqrt(pmax(sq_distances, 0))
    },
    profile_eval = function(omega, t, theta, control = list()) {
      theta <- normalize_mvnormal_theta(theta, control = control)
      omega_vec <- as.numeric(normalize_mvnormal_data(omega, control)[1L, , drop = TRUE])
      derivative_method <- tolower(as.character(
        control$derivative_method %||% ""
      ))
      if (derivative_method %in% c("quadrature", "auto", "deterministic")) {
        return(gaussian_ball_profile_quadrature(
          omega = omega_vec,
          mu = theta$mu,
          Sigma = theta$Sigma,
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
        shift = theta$mu - omega_vec,
        t_values = as.numeric(t),
        eigenvalues_full = theta$eigenvalues_full,
        eigenvectors_full = theta$eigenvectors_full,
        positive_idx = theta$positive_idx,
        control = mvnormal_quadform_with_label(control, "multivariate-normal distance profile")
      )
    },
    normalize_data = normalize_mvnormal_data,
    n_obs = function(data, control = list()) {
      nrow(normalize_mvnormal_data(data, control))
    },
    observation_at = function(data, idx, control = list()) {
      normalize_mvnormal_data(data, control)[idx, , drop = TRUE]
    },
    extras = list(
      profile_matrix_eval = function(omega_grid, t_grid, theta, control = list()) {
        theta <- normalize_mvnormal_theta(theta, control = control)
        omega_matrix <- normalize_mvnormal_data(omega_grid, control)
        if (ncol(omega_matrix) != theta$ambient_dim) {
          stop("`omega_grid` has incompatible ambient dimension.")
        }

        shift_matrix <- matrix(
          rep(theta$mu, each = nrow(omega_matrix)),
          nrow = nrow(omega_matrix),
          ncol = length(theta$mu)
        ) - omega_matrix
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
          return(t(vapply(seq_len(nrow(omega_matrix)), function(i) {
            gaussian_ball_profile_quadrature(
              omega = omega_matrix[i, ],
              mu = theta$mu,
              Sigma = theta$Sigma,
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
          control = mvnormal_quadform_with_label(control, "multivariate-normal distance-profile grid")
        )
      },
      sample_profile_matrix_eval = function(data, distance_matrix, theta, control = list()) {
        theta <- normalize_mvnormal_theta(theta, control = control)
        x <- normalize_mvnormal_data(data, control)
        if (ncol(x) != theta$ambient_dim) {
          stop("`data` has incompatible ambient dimension.")
        }

        shift_matrix <- matrix(
          rep(theta$mu, each = nrow(x)),
          nrow = nrow(x),
          ncol = length(theta$mu)
        ) - x
        derivative_method <- tolower(as.character(
          control$derivative_method %||% ""
        ))
        if (derivative_method %in% c("quadrature", "auto", "deterministic")) {
          spectral <- list(
            values = theta$eigenvalues_full,
            vectors = theta$eigenvectors_full
          )
          return(t(vapply(seq_len(nrow(x)), function(i) {
            gaussian_ball_profile_quadrature(
              omega = x[i, ],
              mu = theta$mu,
              Sigma = theta$Sigma,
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
          control = mvnormal_quadform_with_label(control, "multivariate-normal sample distance-profile grid")
        )
      },
      score_matrix = function(data, theta, control = list()) {
        theta <- normalize_mvnormal_theta(theta, control = control)
        gaussian_score_matrix_vech(
          normalize_mvnormal_data(data, control),
          theta$mu,
          theta$Sigma,
          unknown_param = unknown_param
        )
      },
      fisher_information = function(theta, control = list()) {
        theta <- normalize_mvnormal_theta(theta, control = control)
        gaussian_fisher_information_vech(
          theta$Sigma, unknown_param = unknown_param
        )
      },
      unknown_param = unknown_param,
      distance_type = "euclidean",
      weighted_mle = TRUE,
      fast_multiplier_prepare = function(data,
                                         theta_hat,
                                         ks_prep = NULL,
                                         cvm_prep = NULL,
                                         control = list()) {
        prepare_mvnormal_fast_multiplier(
          spec = make_mvnormal_spec(unknown_param = unknown_param),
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


normalize_normal_sigma_Id_data <- function(data, control = list()) {
  normalize_mvnormal_data(data, control)
}


normalize_normal_sigma_Id_theta <- function(theta,
                                              ambient_dim = NULL,
                                              control = list()) {
  if (!is.list(theta)) {
    stop("Normal-sigma-Id theta must be a list containing `mu` and `sigma`.")
  }
  mu <- as.numeric(theta$mu %||% theta$theta)
  sigma <- suppressWarnings(as.numeric(theta$sigma))
  if (!length(mu) || any(!is.finite(mu))) {
    stop("Normal-sigma-Id theta requires a finite, non-empty `mu` vector.")
  }
  ambient_dim <- as.integer(ambient_dim %||% theta$ambient_dim %||% length(mu))
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) || ambient_dim < 1L ||
      length(mu) != ambient_dim) {
    stop("Normal-sigma-Id theta has incompatible ambient dimension.")
  }
  if (length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) {
    stop("Normal-sigma-Id `sigma` must be a strictly positive finite scalar.")
  }
  base <- normalize_mvnormal_theta(
    list(mu = mu, Sigma = diag(sigma^2, ambient_dim)),
    ambient_dim = ambient_dim,
    control = control
  )
  c(base, list(sigma = sigma, sigma2 = sigma^2))
}


rnormal_sigma_Id <- function(n, mu, sigma, control = list()) {
  n <- as.integer(n)
  if (length(n) != 1L || !is.finite(n) || n <= 0L) {
    stop("`n` must be a strictly positive integer.")
  }
  theta <- normalize_normal_sigma_Id_theta(list(mu = mu, sigma = sigma), control = control)
  mvtnorm::rmvnorm(n, mean = theta$mu, sigma = theta$Sigma)
}


normal_sigma_Id_loglik <- function(data, theta, weights = NULL,
                                    control = list()) {
  x <- normalize_normal_sigma_Id_data(data, control)
  theta <- normalize_normal_sigma_Id_theta(theta, ambient_dim = ncol(x), control = control)
  probability_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights, nrow(x))
  }
  z <- sweep(x, 2L, theta$mu, FUN = "-")
  sum(probability_weights * (
    -0.5 * ncol(x) * log(2 * pi * theta$sigma2) -
      rowSums(z^2) / (2 * theta$sigma2)
  ))
}


normal_sigma_Id_score_matrix <- function(data, theta, control = list()) {
  x <- normalize_normal_sigma_Id_data(data, control)
  theta <- normalize_normal_sigma_Id_theta(theta, ambient_dim = ncol(x), control = control)
  z <- sweep(x, 2L, theta$mu, FUN = "-")
  cbind(
    z / theta$sigma2,
    sigma = -ncol(x) / theta$sigma + rowSums(z^2) / theta$sigma^3
  )
}


normal_sigma_Id_fisher_information <- function(theta, control = list()) {
  theta <- normalize_normal_sigma_Id_theta(theta, control = control)
  d <- theta$ambient_dim
  information <- diag(c(rep.int(1 / theta$sigma2, d), 2 * d / theta$sigma2))
  information
}


normal_sigma_Id_score_jacobian_V <- function(theta, control = list()) {
  -normal_sigma_Id_fisher_information(theta, control = control)
}


fit_normal_sigma_Id_theta <- function(data, weights = NULL, null,
                                       control = list()) {
  x <- normalize_normal_sigma_Id_data(data, control)
  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least the field `type`.")
  }
  if (identical(null$type, "simple")) {
    return(normalize_normal_sigma_Id_theta(
      null$theta, ambient_dim = ncol(x), control = control
    ))
  }
  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }
  probability_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights, nrow(x))
  }
  mu_hat <- colSums(x * probability_weights)
  z <- sweep(x, 2L, mu_hat, FUN = "-")
  sigma2_hat <- sum(probability_weights * rowSums(z^2)) / ncol(x)
  if (!is.finite(sigma2_hat) || sigma2_hat <= 0) {
    stop("Normal-sigma-Id MLE stopped: the fitted variance is not strictly positive.")
  }
  fit <- normalize_normal_sigma_Id_theta(
    list(mu = mu_hat, sigma = sqrt(sigma2_hat)),
    ambient_dim = ncol(x), control = control
  )
  fit$loglik <- normal_sigma_Id_loglik(x, fit, probability_weights, control)
  fit$fit_diagnostics <- list(weighted = !is.null(weights), optimizer = "closed_form_mle")
  fit
}


prepare_normal_sigma_Id_fast_multiplier <- function(spec, data, theta_hat,
                                                      ks_prep = NULL,
                                                      cvm_prep = NULL,
                                                      control = list()) {
  x <- normalize_normal_sigma_Id_data(data, control)
  theta_hat <- normalize_normal_sigma_Id_theta(
    theta_hat, ambient_dim = ncol(x), control = control
  )
  d <- theta_hat$ambient_dim
  par0 <- c(theta_hat$mu, theta_hat$sigma)
  state_from_par <- function(par) {
    par <- as.numeric(par)
    if (length(par) != d + 1L) {
      stop("Normal-sigma-Id fast-multiplier parameters have incompatible dimension.")
    }
    normalize_normal_sigma_Id_theta(
      list(mu = par[seq_len(d)], sigma = par[[d + 1L]]),
      ambient_dim = d, control = control
    )
  }
  score_matrix_fn <- function(sample, par) {
    normal_sigma_Id_score_matrix(sample, state_from_par(par), control = control)
  }
  sample_fn <- function(n_aux, par) {
    state <- state_from_par(par)
    rnormal_sigma_Id(n_aux, state$mu, state$sigma, control = control)
  }
  fisher_hat <- normal_sigma_Id_fisher_information(theta_hat, control)
  prepared <- prepare_fast_multiplier_score_model(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control,
    par0 = par0,
    score_matrix_fn = score_matrix_fn,
    sample_fn = sample_fn,
    vhat_fn = function(data, par0, S_obs, aux_sample, Psi_aux) fisher_hat
  )
  prepared$vhat_method <- "normal_sigma_Id_analytic_fisher"
  prepared$paper_Vhat <- -fisher_hat
  prepared$paper_Vhat_inverse <- solve(-fisher_hat)
  prepared$paper_Vhat_method <- "analytic_spherical_score_jacobian"
  prepared$paper_Vhat_diagnostics <- fast_multiplier_matrix_condition_diagnostics(-fisher_hat)
  prepared$score_parameterization <- "beta=(mu,sigma)"
  prepared$auxiliary_sampler <- "normal_sigma_Id"
  prepared
}


make_normal_sigma_Id_spec <- function() {
  # The general-Gaussian adapter already owns the Euclidean distance and the
  # noncentral-chi-square distance-profile evaluation.  Reusing it avoids any
  # second implementation of the same profile formula.
  spec <- make_mvnormal_spec(unknown_param = "both")
  base_profile_eval <- spec$profile_eval
  base_profile_matrix_eval <- spec$profile_matrix_eval
  base_sample_profile_matrix_eval <- spec$sample_profile_matrix_eval
  spec$name <- "normal_sigma_Id_euclidean"
  spec$fit_theta <- function(data, weights = NULL, null, control = list()) {
    fit_normal_sigma_Id_theta(data, weights, null, control)
  }
  spec$normalize_data <- normalize_normal_sigma_Id_data
  spec$profile_eval <- function(omega, t, theta, control = list()) {
    fitted <- normalize_normal_sigma_Id_theta(theta, control = control)
    base_profile_eval(omega, t, list(mu = fitted$mu, Sigma = fitted$Sigma), control)
  }
  spec$profile_matrix_eval <- function(omega_grid, t_grid, theta, control = list()) {
    fitted <- normalize_normal_sigma_Id_theta(theta, control = control)
    base_profile_matrix_eval(
      omega_grid, t_grid, list(mu = fitted$mu, Sigma = fitted$Sigma), control
    )
  }
  spec$sample_profile_matrix_eval <- function(data, distance_matrix, theta,
                                               control = list()) {
    fitted <- normalize_normal_sigma_Id_theta(theta, control = control)
    base_sample_profile_matrix_eval(
      data, distance_matrix, list(mu = fitted$mu, Sigma = fitted$Sigma), control
    )
  }
  spec$score_matrix <- normal_sigma_Id_score_matrix
  spec$fisher_information <- normal_sigma_Id_fisher_information
  spec$score_jacobian_V <- normal_sigma_Id_score_jacobian_V
  spec$weighted_mle <- TRUE
  spec$fast_multiplier_prepare <- function(data, theta_hat,
                                            ks_prep = NULL,
                                            cvm_prep = NULL,
                                            control = list()) {
    prepare_normal_sigma_Id_fast_multiplier(
      spec = make_normal_sigma_Id_spec(), data = data, theta_hat = theta_hat,
      ks_prep = ks_prep, cvm_prep = cvm_prep, control = control
    )
  }
  validate_model_spec(spec)
  spec
}


restricted_spiked_normal_radius_tolerance <- function(x) {
  x <- as.matrix(x)
  if (!length(x) || any(!is.finite(x))) {
    stop("Cannot determine the numerical radius tolerance from non-finite data.")
  }
  # This is solely a floating-point diagnostic threshold.  It is not a model
  # constraint or a regularisation: a fit below it is stopped explicitly.
  sqrt(.Machine$double.eps) * max(1, sqrt(mean(rowSums(x^2))))
}


normalize_restricted_spiked_normal_data <- function(data, control = list()) {
  normalize_mvnormal_data(data, control)
}


normalize_restricted_spiked_normal_theta <- function(theta,
                                                      ambient_dim = NULL,
                                                      control = list()) {
  if (!is.list(theta)) {
    stop("Restricted-spiked normal theta must be a list containing `theta` and `lambda`.")
  }
  theta_vector <- as.numeric(theta$theta %||% theta$mu)
  lambda <- suppressWarnings(as.numeric(theta$lambda))
  allow_boundary_lambda_zero <-
    isTRUE(theta$allow_boundary_lambda_zero) ||
    isTRUE(control$restricted_spiked_allow_boundary_lambda_zero)
  if (!length(theta_vector) || any(!is.finite(theta_vector))) {
    stop("Restricted-spiked normal theta requires a finite non-empty `theta` vector.")
  }
  ambient_dim <- as.integer(ambient_dim %||% theta$ambient_dim %||% length(theta_vector))
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) || ambient_dim < 1L ||
      length(theta_vector) != ambient_dim) {
    stop("Restricted-spiked normal theta has incompatible ambient dimension.")
  }
  if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0 ||
      (lambda == 0 && !allow_boundary_lambda_zero)) {
    stop("Restricted-spiked normal `lambda` must be a strictly positive finite scalar.")
  }
  radius <- sqrt(sum(theta_vector^2))
  if (!is.finite(radius) || radius == 0) {
    stop("Restricted-spiked normal theta must be non-zero.")
  }
  u <- theta_vector / radius
  Sigma <- diag(ambient_dim) + lambda * tcrossprod(u)
  list(
    theta = theta_vector,
    mu = theta_vector,
    lambda = lambda,
    allow_boundary_lambda_zero = allow_boundary_lambda_zero,
    u = u,
    radius = radius,
    Sigma = Sigma,
    ambient_dim = ambient_dim
  )
}


restricted_spiked_normal_covariance <- function(theta, lambda = NULL,
                                                 ambient_dim = NULL,
                                                 control = list()) {
  theta_input <- if (is.list(theta)) theta else list(theta = theta, lambda = lambda)
  normalize_restricted_spiked_normal_theta(
    theta_input,
    ambient_dim = ambient_dim,
    control = control
  )$Sigma
}


rrestricted_spiked_normal <- function(n, theta, lambda, control = list()) {
  n <- as.integer(n)
  if (length(n) != 1L || !is.finite(n) || n <= 0L) {
    stop("`n` must be a strictly positive integer.")
  }
  normalized <- normalize_restricted_spiked_normal_theta(
    list(theta = theta, lambda = lambda), control = control
  )
  mvtnorm::rmvnorm(n, mean = normalized$theta, sigma = normalized$Sigma)
}


restricted_spiked_normal_loglik <- function(data, theta, weights = NULL,
                                             control = list()) {
  x <- normalize_restricted_spiked_normal_data(data, control)
  normalized <- normalize_restricted_spiked_normal_theta(
    theta, ambient_dim = ncol(x), control = control
  )
  prob_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights, nrow(x))
  }
  centered <- sweep(x, 2L, normalized$theta, FUN = "-")
  projections <- drop(centered %*% normalized$u)
  quadratic <- rowSums(centered^2) -
    normalized$lambda / (1 + normalized$lambda) * projections^2
  sum(prob_weights * (
    -0.5 * (ncol(x) * log(2 * pi) + log1p(normalized$lambda) + quadratic)
  ))
}


restricted_spiked_normal_score_matrix <- function(data, theta,
                                                   control = list()) {
  x <- normalize_restricted_spiked_normal_data(data, control)
  normalized <- normalize_restricted_spiked_normal_theta(
    theta, ambient_dim = ncol(x), control = control
  )
  y <- sweep(x, 2L, normalized$theta, FUN = "-")
  s <- drop(y %*% normalized$u)
  perpendicular_y <- y - tcrossprod(s, normalized$u)
  lambda <- normalized$lambda
  score_theta <- y + lambda / (1 + lambda) * (
    perpendicular_y * (s / normalized$radius) - tcrossprod(s, normalized$u)
  )
  score_lambda <- -0.5 / (1 + lambda) + 0.5 * s^2 / (1 + lambda)^2
  cbind(score_theta, lambda = score_lambda)
}


restricted_spiked_normal_fisher_information <- function(theta,
                                                        control = list()) {
  fitted <- normalize_restricted_spiked_normal_theta(theta, control = control)
  d <- fitted$ambient_dim
  lambda <- fitted$lambda
  uu <- tcrossprod(fitted$u)
  P <- diag(d) - uu
  information_theta <-
    uu / (1 + lambda) +
    (1 + lambda^2 / ((1 + lambda) * fitted$radius^2)) * P
  information <- matrix(0, nrow = d + 1L, ncol = d + 1L)
  information[seq_len(d), seq_len(d)] <- information_theta
  information[d + 1L, d + 1L] <- 1 / (2 * (1 + lambda)^2)
  0.5 * (information + t(information))
}


restricted_spiked_normal_score_jacobian_V <- function(theta,
                                                       control = list()) {
  -restricted_spiked_normal_fisher_information(theta, control = control)
}


restricted_spiked_normal_fast_state_from_par <- function(par,
                                                          ambient_dim,
                                                          control = list()) {
  par <- as.numeric(par)
  if (length(par) != ambient_dim + 1L) {
    stop("Restricted-spiked fast-multiplier parameters have incompatible dimension.")
  }
  normalize_restricted_spiked_normal_theta(
    list(theta = par[seq_len(ambient_dim)], lambda = par[[ambient_dim + 1L]]),
    ambient_dim = ambient_dim,
    control = control
  )
}


prepare_restricted_spiked_normal_fast_multiplier <- function(spec,
                                                              data,
                                                              theta_hat,
                                                              ks_prep = NULL,
                                                              cvm_prep = NULL,
                                                              control = list()) {
  x <- normalize_restricted_spiked_normal_data(data, control)
  theta_hat <- normalize_restricted_spiked_normal_theta(
    theta_hat, ambient_dim = ncol(x), control = control
  )
  d <- theta_hat$ambient_dim
  par0 <- c(theta_hat$theta, theta_hat$lambda)

  state_from_par <- function(par) {
    restricted_spiked_normal_fast_state_from_par(
      par, ambient_dim = d, control = control
    )
  }
  score_matrix_fn <- function(sample, par) {
    state <- state_from_par(par)
    restricted_spiked_normal_score_matrix(sample, state, control = control)
  }
  sample_fn <- function(n_aux, par) {
    state <- state_from_par(par)
    rrestricted_spiked_normal(
      n = n_aux,
      theta = state$theta,
      lambda = state$lambda,
      control = control
    )
  }
  fisher_hat <- restricted_spiked_normal_fisher_information(theta_hat, control)
  paper_Vhat <- -fisher_hat

  # `prepare_fast_multiplier_score_model()` represents the same correction as
  # the paper with a positive information matrix: its internal expression is
  # y - psi I^{-1} dotF.  Since V_paper = -I, this equals
  # y + dotF^T V_paper^{-1} psi after transposition.
  prepared <- prepare_fast_multiplier_score_model(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control,
    par0 = par0,
    score_matrix_fn = score_matrix_fn,
    sample_fn = sample_fn,
    vhat_fn = function(data, par0, S_obs, aux_sample, Psi_aux) fisher_hat
  )
  prepared$vhat_method <- "restricted_spiked_analytic_fisher"
  prepared$paper_Vhat <- paper_Vhat
  prepared$paper_Vhat_inverse <- solve(paper_Vhat)
  prepared$paper_Vhat_method <- "analytic_restricted_score_jacobian"
  prepared$paper_Vhat_diagnostics <- fast_multiplier_matrix_condition_diagnostics(
    paper_Vhat
  )
  prepared$score_parameterization <- "beta=(theta,lambda)"
  prepared$auxiliary_sampler <- "restricted_spiked_normal"
  prepared
}


restricted_spiked_normal_profile_at_tau <- function(tau, xbar, S) {
  tau <- as.numeric(tau)
  if (length(tau) != 1L || !is.finite(tau) || tau < 0) {
    stop("The restricted-spiked profile coordinate `tau` must be finite and non-negative.")
  }
  c_tau <- -expm1(-tau)
  A <- tcrossprod(xbar) + c_tau * S
  eig <- eigen(0.5 * (A + t(A)), symmetric = TRUE)
  u <- eig$vectors[, 1L]
  projection <- drop(crossprod(u, xbar))
  if (projection < 0) u <- -u
  list(
    tau = tau,
    lambda = expm1(tau),
    value = eig$values[[1L]] - tau,
    u = u,
    r = drop(crossprod(u, xbar)),
    leading_eigenvalue = eig$values[[1L]]
  )
}


restricted_spiked_normal_profile_upper_tau <- function(xbar, S) {
  q0 <- sum(xbar^2)
  C <- eigen(0.5 * (tcrossprod(xbar) + S + t(tcrossprod(xbar) + S)),
             symmetric = TRUE, only.values = TRUE)$values[[1L]]
  # Q(tau) <= C - tau while Q(0) = q0.  The displayed upper endpoint
  # therefore puts the entire remaining tail at least five log-likelihood
  # units below the boundary candidate.
  tau_upper <- max(1, C - q0 + 5)
  if (!is.finite(tau_upper) || tau_upper >= log(.Machine$double.xmax)) {
    stop("The restricted-spiked profile requires a lambda beyond floating-point range.")
  }
  list(tau_upper = tau_upper, q0 = q0, tail_bound_constant = C)
}


restricted_spiked_normal_profile_maximize <- function(xbar, S,
                                                       grid_size = 401L,
                                                       tol = sqrt(.Machine$double.eps)) {
  grid_size <- as.integer(grid_size)
  if (length(grid_size) != 1L || !is.finite(grid_size) || grid_size < 5L) {
    stop("`grid_size` must be an integer of at least five profile points.")
  }
  if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("`tol` must be a strictly positive finite scalar.")
  }
  bound <- restricted_spiked_normal_profile_upper_tau(xbar, S)
  # A linear scan resolves interior maxima, while the quadratic scan also
  # diagnoses a profile maximum at the excluded boundary lambda = 0.  This is
  # necessary because a narrow positive-lambda maximum can lie before the
  # first point of a purely linear grid.
  grid_fraction <- seq(0, 1, length.out = grid_size)
  tau_grid <- sort(c(
    bound$tau_upper * grid_fraction,
    bound$tau_upper * grid_fraction^2
  ))
  tau_grid <- tau_grid[c(
    TRUE,
    diff(tau_grid) > sqrt(.Machine$double.eps) * max(1, bound$tau_upper)
  )]
  n_grid <- length(tau_grid)
  profile_grid <- lapply(tau_grid, restricted_spiked_normal_profile_at_tau,
                         xbar = xbar, S = S)
  values <- vapply(profile_grid, `[[`, numeric(1L), "value")
  candidate_idx <- unique(c(
    1L,
    n_grid,
    which(values[2:(n_grid - 1L)] >= values[1:(n_grid - 2L)] &
            values[2:(n_grid - 1L)] >= values[3:n_grid]) + 1L
  ))
  refined <- lapply(candidate_idx, function(index) {
    if (index %in% c(1L, n_grid)) return(profile_grid[[index]])
    optimum <- stats::optimize(
      f = function(tau) -restricted_spiked_normal_profile_at_tau(tau, xbar, S)$value,
      interval = c(tau_grid[[index - 1L]], tau_grid[[index + 1L]]),
      tol = tol
    )
    restricted_spiked_normal_profile_at_tau(optimum$minimum, xbar, S)
  })
  all_candidates <- c(profile_grid[candidate_idx], refined)
  candidate_values <- vapply(all_candidates, `[[`, numeric(1L), "value")
  best <- all_candidates[[which.max(candidate_values)]]
  list(
    best = best,
    tau_grid = tau_grid,
    profile_values = values,
    local_candidate_indices = candidate_idx,
    candidate_values = candidate_values,
    tau_upper = bound$tau_upper,
    q0 = bound$q0,
    tail_bound_constant = bound$tail_bound_constant,
    grid_size = grid_size,
    profile_points_evaluated = n_grid,
    tol = tol
  )
}


fit_restricted_spiked_normal_theta <- function(data, weights = NULL, null,
                                               control = list()) {
  x <- normalize_restricted_spiked_normal_data(data, control)
  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least the field `type`.")
  }
  if (identical(null$type, "simple")) {
    return(normalize_restricted_spiked_normal_theta(
      null$theta, ambient_dim = ncol(x), control = control
    ))
  }
  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }
  prob_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights, nrow(x))
  }
  xbar <- colSums(x * prob_weights)
  S <- mvnormal_weighted_covariance(x, prob_weights, xbar)
  profile <- restricted_spiked_normal_profile_maximize(
    xbar = xbar,
    S = S,
    grid_size = control$restricted_spiked_profile_grid_size %||% 401L,
    tol = control$restricted_spiked_profile_tol %||% sqrt(.Machine$double.eps)
  )
  radius_tolerance <- restricted_spiked_normal_radius_tolerance(x)
  if (!is.finite(profile$best$r) || profile$best$r <= radius_tolerance) {
    stop(sprintf(
      paste0(
        "Restricted-spiked normal MLE stopped: the profiled radius r = u^T xbar ",
        "is numerically too close to zero (r = %.6e; tolerance = %.6e)."
      ),
      profile$best$r, radius_tolerance
    ))
  }
  allow_boundary_lambda_zero <-
    isTRUE(control$restricted_spiked_allow_boundary_lambda_zero)
  if (!is.finite(profile$best$lambda) || profile$best$lambda < 0 ||
      (profile$best$lambda == 0 && !allow_boundary_lambda_zero)) {
    stop(sprintf(
      paste0(
        "Restricted-spiked normal MLE stopped: the profiled lambda is numerically ",
        "at the excluded boundary lambda = 0 (lambda = %.6e)."
      ),
      profile$best$lambda
    ))
  }
  theta_hat <- profile$best$r * profile$best$u
  fitted <- normalize_restricted_spiked_normal_theta(
    list(
      theta = theta_hat,
      lambda = profile$best$lambda,
      allow_boundary_lambda_zero =
        allow_boundary_lambda_zero && profile$best$lambda == 0
    ),
    ambient_dim = ncol(x), control = control
  )
  fitted$loglik <- restricted_spiked_normal_loglik(x, fitted, prob_weights, control)
  fitted$fit_diagnostics <- list(
    optimizer = "profile_grid_local_refinement",
    profile_tau = profile$best$tau,
    profile_value = profile$best$value,
    profile_grid_size = profile$grid_size,
    profile_tolerance = profile$tol,
    profile_tau_upper = profile$tau_upper,
    profile_tail_bound_constant = profile$tail_bound_constant,
    profile_boundary_value = profile$q0,
    profile_local_candidate_indices = profile$local_candidate_indices,
    profile_candidate_values = profile$candidate_values,
    profiled_radius = profile$best$r,
    radius_tolerance = radius_tolerance,
    weighted = !is.null(weights)
  )
  fitted
}


make_restricted_spiked_normal_spec <- function() {
  new_model_spec(
    name = "restricted_spiked_normal_euclidean",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_restricted_spiked_normal_theta(data, weights, null, control)
    },
    distance_matrix = function(data, omega, control = list()) {
      x <- normalize_restricted_spiked_normal_data(data, control)
      omega_matrix <- normalize_restricted_spiked_normal_data(omega, control)
      if (ncol(x) != ncol(omega_matrix)) {
        stop("`data` and `omega` have incompatible ambient dimensions.")
      }
      sqrt(pmax(
        outer(rowSums(x^2), rowSums(omega_matrix^2), FUN = "+") -
          2 * (x %*% t(omega_matrix)),
        0
      ))
    },
    profile_eval = function(omega, t, theta, control = list()) {
      fitted <- normalize_restricted_spiked_normal_theta(theta, control = control)
      omega <- as.numeric(normalize_restricted_spiked_normal_data(omega, control)[1L, ])
      spectral <- eigen(fitted$Sigma, symmetric = TRUE)
      evaluate_mvnorm_distance_profile(
        shift = fitted$theta - omega,
        t_values = as.numeric(t),
        eigenvalues_full = spectral$values,
        eigenvectors_full = spectral$vectors,
        positive_idx = rep(TRUE, fitted$ambient_dim),
        control = mvnormal_quadform_with_label(control, "restricted-spiked normal distance profile")
      )
    },
    normalize_data = normalize_restricted_spiked_normal_data,
    n_obs = function(data, control = list()) nrow(normalize_restricted_spiked_normal_data(data, control)),
    observation_at = function(data, idx, control = list()) {
      normalize_restricted_spiked_normal_data(data, control)[idx, , drop = TRUE]
    },
    extras = list(
      profile_matrix_eval = function(omega_grid, t_grid, theta, control = list()) {
        fitted <- normalize_restricted_spiked_normal_theta(theta, control = control)
        omega_matrix <- normalize_restricted_spiked_normal_data(omega_grid, control)
        if (ncol(omega_matrix) != fitted$ambient_dim) {
          stop("`omega_grid` has incompatible ambient dimension.")
        }
        spectral <- eigen(fitted$Sigma, symmetric = TRUE)
        shift_matrix <- matrix(
          rep(fitted$theta, each = nrow(omega_matrix)),
          nrow = nrow(omega_matrix), ncol = fitted$ambient_dim
        ) - omega_matrix
        t_matrix <- matrix(
          rep(as.numeric(t_grid), each = nrow(omega_matrix)),
          nrow = nrow(omega_matrix), ncol = length(t_grid)
        )
        evaluate_mvnorm_distance_profile_matrix(
          shift_matrix = shift_matrix,
          t_matrix = t_matrix,
          eigenvalues_full = spectral$values,
          eigenvectors_full = spectral$vectors,
          positive_idx = rep(TRUE, fitted$ambient_dim),
          control = mvnormal_quadform_with_label(
            control, "restricted-spiked normal distance-profile grid"
          )
        )
      },
      sample_profile_matrix_eval = function(data, distance_matrix, theta,
                                             control = list()) {
        fitted <- normalize_restricted_spiked_normal_theta(theta, control = control)
        x <- normalize_restricted_spiked_normal_data(data, control)
        if (ncol(x) != fitted$ambient_dim) {
          stop("`data` has incompatible ambient dimension.")
        }
        spectral <- eigen(fitted$Sigma, symmetric = TRUE)
        shift_matrix <- matrix(
          rep(fitted$theta, each = nrow(x)),
          nrow = nrow(x), ncol = fitted$ambient_dim
        ) - x
        evaluate_mvnorm_distance_profile_matrix(
          shift_matrix = shift_matrix,
          t_matrix = as.matrix(distance_matrix),
          eigenvalues_full = spectral$values,
          eigenvectors_full = spectral$vectors,
          positive_idx = rep(TRUE, fitted$ambient_dim),
          control = mvnormal_quadform_with_label(
            control, "restricted-spiked normal sample distance-profile grid"
          )
        )
      },
      distance_type = "euclidean",
      weighted_mle = TRUE,
      score_matrix = restricted_spiked_normal_score_matrix,
      fisher_information = restricted_spiked_normal_fisher_information,
      score_jacobian_V = restricted_spiked_normal_score_jacobian_V,
      fast_multiplier_prepare = function(data,
                                         theta_hat,
                                         ks_prep = NULL,
                                         cvm_prep = NULL,
                                         control = list()) {
        prepare_restricted_spiked_normal_fast_multiplier(
          spec = make_restricted_spiked_normal_spec(),
          data = data,
          theta_hat = theta_hat,
          ks_prep = ks_prep,
          cvm_prep = cvm_prep,
          control = control
        )
      }
    )
  )
}


theoretical_distance_profile_normal <- function(omega, mu, sigma, t_values,
                                                backend = distance_profile_backend_current()) {
  backend <- normalize_distance_profile_backend(backend)
  n <- max(length(omega), length(t_values))
  omega <- rep(omega, length.out = n)
  t_values <- rep(t_values, length.out = n)
  result <- numeric(n)
  valid_t <- t_values > 0
  if (any(valid_t)) {
    if (identical(backend, "cpp") &&
        length(mu) == 1L && length(sigma) == 1L) {
      return(distance_profile_cpp_call(
        "cpp_dp_normal_profile",
        as.numeric(omega),
        as.numeric(t_values),
        as.numeric(mu),
        as.numeric(sigma)
      ))
    }
    upper_bound <- (omega[valid_t] + t_values[valid_t] - mu) / sigma
    lower_bound <- (omega[valid_t] - t_values[valid_t] - mu) / sigma
    result[valid_t] <- pnorm(upper_bound) - pnorm(lower_bound)
  }
  return(result)
}
