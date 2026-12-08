
normalize_normal_data <- function(data, control = list()) {
  if (is.matrix(data) || is.data.frame(data)) {
    if (ncol(as.matrix(data)) != 1L) {
      stop("Normal data must be a numeric vector or a one-column matrix/data ",
           "frame.")
    }
    data <- as.matrix(data)[, 1]
  }

  if (!is.numeric(data) || is.complex(data)) {
    stop("Normal data must have real numeric coordinates.")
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
fit_normal_theta <- function(data, weights = NULL, null, unknown_param = NULL,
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
    if (length(sigma_fixed) != 1L || !is.finite(sigma_fixed) ||
        sigma_fixed <= 0) {
      stop("Composite normal null with unknown `mu` requires ",
           "`null$fixed$sigma`.")
    }
    return(list(mu = weighted_mean(x), sigma = sigma_fixed))
  }

  if (identical(unknown_param, "sigma")) {
    mu_fixed <- as.numeric(fixed$mu)
    if (length(mu_fixed) != 1L || !is.finite(mu_fixed)) {
      stop("Composite normal null with unknown `sigma` requires ",
           "`null$fixed$mu`.")
    }
    return(list(mu = mu_fixed, sigma = weighted_sigma(x, mu_fixed)))
  }

  if (identical(unknown_param, "both")) {
    mu_hat <- weighted_mean(x)
    return(list(mu = mu_hat, sigma = weighted_sigma(x, mu_hat)))
  }

  stop("Unsupported `unknown_param` for the normal model.")
}
prepare_normal_fast_multiplier <- function(spec, data, theta_hat, ks_prep = NULL,
                             cvm_prep = NULL, control = list(),
                             unknown_param = "both") {
  x <- normalize_normal_data(data, control)
  theta_hat <- normalize_normal_theta(theta_hat)
  unknown_param <- tolower(as.character(unknown_param %||% "both"))

  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported `unknown_param` for the fast normal multiplier ",
         "bootstrap.")
  }

  par0 <- switch(unknown_param, mu = c(theta_hat$mu),
                 sigma = c(log(theta_hat$sigma)),
                 both = c(theta_hat$mu, log(theta_hat$sigma)))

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

    cbind(centered / sigma_sq, -1 + (centered^2) / sigma_sq)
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
      fit_normal_theta(data = data, weights = weights, null = null,
                       unknown_param = unknown_param, control = control)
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
      theoretical_distance_profile_normal(omega = as.numeric(omega), mu = theta$mu,
                     sigma = theta$sigma, t_values = as.numeric(t))
    },
    normalize_data = normalize_normal_data,
    n_obs = function(data, control = list()) {
      length(normalize_normal_data(data, control))
    },
    observation_at = function(data, idx, control = list()) {
      normalize_normal_data(data, control)[[idx]]
    },
    extras = list(
      unknown_param = unknown_param,
      fast_multiplier_prepare = function(data, theta_hat, ks_prep = NULL,
                                         cvm_prep = NULL, control = list()) {
        if (is.null(unknown_param)) {
          stop("The fast normal multiplier bootstrap requires ",
               "`unknown_param` in the model spec.")
        }
        prepare_normal_fast_multiplier(spec = make_normal_spec(unknown_param = unknown_param),
                         data = data, theta_hat = theta_hat, ks_prep = ks_prep,
                         cvm_prep = cvm_prep, control = control,
                         unknown_param = unknown_param)
      }
    )
  )
}

# Mathematical and numerical helpers: normal.

theoretical_distance_profile_normal <- function(omega, mu, sigma, t_values) {
  n <- max(length(omega), length(t_values))
  omega <- rep(omega, length.out = n)
  t_values <- rep(t_values, length.out = n)
  result <- numeric(n)
  valid_t <- t_values > 0
  if (any(valid_t)) {
    upper_bound <- (omega[valid_t] + t_values[valid_t] - mu) / sigma
    lower_bound <- (omega[valid_t] - t_values[valid_t] - mu) / sigma
    result[valid_t] <- pnorm(upper_bound) - pnorm(lower_bound)
  }
  return(result)
}


normalize_normal_sigma_Id_data <- function(data, control = list()) {
  normalize_mvnormal_data(data, control)
}
normalize_normal_sigma_Id_theta <- function(theta, ambient_dim = NULL, control = list()) {
  if (!is.list(theta)) {
    stop("Normal-sigma-Id theta must be a list containing `mu` and `sigma`.")
  }
  mu <- as.numeric(theta$mu %||% theta$theta)
  sigma <- suppressWarnings(as.numeric(theta$sigma))
  if (!length(mu) || any(!is.finite(mu))) {
    stop("Normal-sigma-Id theta requires a finite, non-empty `mu` vector.")
  }
  ambient_dim <- as.integer(ambient_dim %||% theta$ambient_dim %||% length(mu))
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) ||
      ambient_dim < 1L ||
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
normal_sigma_Id_loglik <- function(data, theta, weights = NULL, control = list()) {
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
  cbind(z / theta$sigma2,
        sigma = -ncol(x) / theta$sigma + rowSums(z^2) / theta$sigma^3)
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
fit_normal_sigma_Id_theta <- function(data, weights = NULL, null, control = list()) {
  x <- normalize_normal_sigma_Id_data(data, control)
  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least the field `type`.")
  }
  if (identical(null$type, "simple")) {
    return(normalize_normal_sigma_Id_theta(null$theta, ambient_dim = ncol(x),
                               control = control))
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
    stop("Normal-sigma-Id MLE stopped: the fitted variance is not strictly ",
         "positive.")
  }
  fit <- normalize_normal_sigma_Id_theta(list(mu = mu_hat, sigma = sqrt(sigma2_hat)),
                             ambient_dim = ncol(x), control = control)
  fit$loglik <- normal_sigma_Id_loglik(x, fit, probability_weights, control)
  fit$fit_diagnostics <- list(weighted = !is.null(weights),
                              optimizer = "closed_form_mle")
  fit
}
prepare_normal_sigma_Id_fast_multiplier <- function(spec, data, theta_hat, ks_prep = NULL,
                          cvm_prep = NULL, control = list()) {
  x <- normalize_normal_sigma_Id_data(data, control)
  theta_hat <- normalize_normal_sigma_Id_theta(theta_hat, ambient_dim = ncol(x),
                                   control = control)
  d <- theta_hat$ambient_dim
  par0 <- c(theta_hat$mu, theta_hat$sigma)
  state_from_par <- function(par) {
    par <- as.numeric(par)
    if (length(par) != d + 1L) {
      stop("Normal-sigma-Id fast-multiplier parameters have incompatible ",
           "dimension.")
    }
    normalize_normal_sigma_Id_theta(list(mu = par[seq_len(d)], sigma = par[[d + 1L]]),
                        ambient_dim = d, control = control)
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
    base_profile_eval(omega, t, list(mu = fitted$mu, Sigma = fitted$Sigma),
                      control)
  }
  spec$profile_matrix_eval <- function(omega_grid, t_grid, theta,
                                       control = list()) {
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
  spec$fast_multiplier_prepare <- function(data, theta_hat, ks_prep = NULL,
                                           cvm_prep = NULL, control = list()) {
    prepare_normal_sigma_Id_fast_multiplier(spec = make_normal_sigma_Id_spec(), data = data,
                  theta_hat = theta_hat, ks_prep = ks_prep, cvm_prep = cvm_prep,
                  control = control)
  }
  validate_model_spec(spec)
  spec
}
