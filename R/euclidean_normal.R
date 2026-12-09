normalize_normal_data <- function(data, control = list()) {
  if (is.matrix(data) || is.data.frame(data)) {
    if (ncol(as.matrix(data)) != 1L) {
      stop("Normal data must be a numeric vector or a one-column matrix/data ",
           "frame.")
    }
    data <- as.matrix(data)[, 1]
  }

  if (!is.numeric(data)) {
    stop("Normal data must have real numeric coordinates.")
  }
  data <- as.numeric(data)
  if (length(data) == 0) {
    stop("data cannot be empty.")
  }
  if (any(!is.finite(data))) {
    stop("Normal data must be finite.")
  }

  data
}
normalize_normal_theta <- function(theta) {
  if (!is.list(theta)) {
    stop("Normal theta must be a list with entries mu and sigma.")
  }

  mu <- as.numeric(theta$mu)
  sigma <- as.numeric(theta$sigma)

  if (length(mu) != 1L || !is.finite(mu)) {
    stop("Normal theta requires a finite scalar mu.")
  }
  if (length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) {
    stop("Normal theta requires a strictly positive finite scalar sigma.")
  }

  list(mu = mu, sigma = sigma)
}
fit_normal_theta <- function(
  data,
  weights = NULL,
  null,
  unknown_param = NULL,
  control = list()
) {
  x <- data

  if (null$type == "simple") {
    return(normalize_normal_theta(null$theta))
  }

  fixed <- null$fixed %||% list()
  prob_weights <- if (is.null(weights)) {
    rep.int(1 / length(x), length(x))
  } else {
    normalize_probability_weights(weights)
  }

  weighted_mean <- function(values) {
    sum(prob_weights * values)
  }

  weighted_sigma <- function(values, center) {
    sqrt(sum(prob_weights * (values - center)^2))
  }

  if (unknown_param == "mu") {
    sigma_fixed <- as.numeric(fixed$sigma)
    if (length(sigma_fixed) != 1L || !is.finite(sigma_fixed) ||
        sigma_fixed <= 0) {
      stop("Composite normal null with unknown mu requires ",
           "null$fixed$sigma.")
    }
    return(list(mu = weighted_mean(x), sigma = sigma_fixed))
  }

  if (unknown_param == "sigma") {
    mu_fixed <- as.numeric(fixed$mu)
    if (length(mu_fixed) != 1L || !is.finite(mu_fixed)) {
      stop("Composite normal null with unknown sigma requires ",
           "null$fixed$mu.")
    }
    return(list(mu = mu_fixed, sigma = weighted_sigma(x, mu_fixed)))
  }

  mu_hat <- weighted_mean(x)
  list(mu = mu_hat, sigma = weighted_sigma(x, mu_hat))
}
prep_normal_fast <- function(
  spec,
  data,
  theta_hat,
  ks_prep = NULL,
  cvm_prep = NULL,
  control = list(),
  unknown_param = "both"
) {
  par0 <- switch(
    unknown_param,
    mu = c(theta_hat$mu),
    sigma = c(log(theta_hat$sigma)),
    both = c(theta_hat$mu, log(theta_hat$sigma))
  )

  state_from_par <- function(par) {
    if (unknown_param == "mu") {
      list(mu = par[[1L]], sigma = theta_hat$sigma)
    } else if (unknown_param == "sigma") {
      list(mu = theta_hat$mu, sigma = exp(par[[1L]]))
    } else {
      list(mu = par[[1L]], sigma = exp(par[[2L]]))
    }
  }

  score_matrix_fn <- function(sample, par) {
    theta <- state_from_par(par)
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

  prep_fast_score_model(
    spec = spec,
    data = data,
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
      abs(outer(data, as.numeric(omega), FUN = "-"))
    },
    profile_eval = function(omega, t, theta, control = list()) {
      profile_normal(
        omega = as.numeric(omega),
        mu = theta$mu,
        sigma = theta$sigma,
        t_values = as.numeric(t)
      )
    },
    normalize_data = normalize_normal_data,
    n_obs = length,
    observation_at = function(data, idx) data[[idx]],
    extras = list(
      fast_multiplier_prepare = function(data, theta_hat, ks_prep = NULL,
                                         cvm_prep = NULL, control = list()) {
        prep_normal_fast(spec = make_normal_spec(unknown_param = unknown_param),
                         data = data, theta_hat = theta_hat, ks_prep = ks_prep,
                         cvm_prep = cvm_prep, control = control,
                         unknown_param = unknown_param)
      }
    )
  )
}

normalize_normal_sigma_Id_theta <- function(theta, ambient_dim = NULL, control = list()) {
  if (!is.list(theta)) {
    stop("Normal-sigma-Id theta must be a list containing mu and sigma.")
  }
  mu <- as.numeric(theta$mu)
  sigma <- as.numeric(theta$sigma)
  if (!length(mu) || any(!is.finite(mu))) {
    stop("Normal-sigma-Id theta requires a finite, non-empty mu vector.")
  }
  ambient_dim <- as.integer(ambient_dim %||% theta$ambient_dim %||% length(mu))
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) ||
      ambient_dim < 1L ||
      length(mu) != ambient_dim) {
    stop("Normal-sigma-Id theta has incompatible ambient dimension.")
  }
  if (length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) {
    stop("Normal-sigma-Id sigma must be a strictly positive finite scalar.")
  }
  base <- normalize_mvnormal_theta(
    list(mu = mu, Sigma = diag(sigma^2, ambient_dim)),
    ambient_dim = ambient_dim,
    control = control
  )
  c(base, list(sigma = sigma, sigma2 = sigma^2))
}
rnormal_sigma_Id <- function(n, mu, sigma) {
  mvtnorm::rmvnorm(n, mean = mu, sigma = diag(sigma^2, length(mu)))
}
normal_sigma_Id_loglik <- function(x, theta, weights = NULL) {
  probability_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights)
  }
  z <- sweep(x, 2L, theta$mu, FUN = "-")
  sum(probability_weights * (
    -0.5 * ncol(x) * log(2 * pi * theta$sigma2) -
      rowSums(z^2) / (2 * theta$sigma2)
  ))
}
normal_sigma_Id_score_matrix <- function(x, theta) {
  z <- sweep(x, 2L, theta$mu, FUN = "-")
  cbind(
    z / theta$sigma2,
    sigma = -ncol(x) / theta$sigma + rowSums(z^2) / theta$sigma^3
  )
}
normal_sigma_Id_fisher_information <- function(theta) {
  d <- theta$ambient_dim
  information <- diag(c(rep.int(1 / theta$sigma2, d), 2 * d / theta$sigma2))
  information
}
fit_normal_sigma_Id_theta <- function(data, weights = NULL, null, control = list()) {
  x <- data
  if (null$type == "simple") {
    return(normalize_normal_sigma_Id_theta(
      null$theta,
      ambient_dim = ncol(x),
      control = control
    ))
  }
  probability_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights)
  }
  mu_hat <- colSums(x * probability_weights)
  z <- sweep(x, 2L, mu_hat, FUN = "-")
  sigma2_hat <- sum(probability_weights * rowSums(z^2)) / ncol(x)
  fit <- normalize_normal_sigma_Id_theta(
    list(mu = mu_hat, sigma = sqrt(sigma2_hat)),
    ambient_dim = ncol(x),
    control = control
  )
  fit$loglik <- normal_sigma_Id_loglik(x, fit, probability_weights)
  fit$fit_diagnostics <- list(weighted = !is.null(weights),
                              optimizer = "closed_form_mle")
  fit
}
prep_normal_sigma_Id_fast <- function(spec, data, theta_hat, ks_prep = NULL,
                          cvm_prep = NULL, control = list()) {
  d <- theta_hat$ambient_dim
  par0 <- c(theta_hat$mu, theta_hat$sigma)
  state_from_par <- function(par) {
    sigma <- par[[d + 1L]]
    list(mu = par[seq_len(d)], sigma = sigma, sigma2 = sigma^2)
  }
  score_matrix_fn <- function(sample, par) {
    normal_sigma_Id_score_matrix(sample, state_from_par(par))
  }
  sample_fn <- function(n_aux, par) {
    state <- state_from_par(par)
    rnormal_sigma_Id(n_aux, state$mu, state$sigma)
  }
  fisher_hat <- normal_sigma_Id_fisher_information(theta_hat)
  prep_fast_score_model(
    spec = spec,
    data = data,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control,
    par0 = par0,
    score_matrix_fn = score_matrix_fn,
    sample_fn = sample_fn,
    Vhat = fisher_hat,
    vhat_method = "normal_sigma_Id_analytic_fisher",
    default_mc_size = 10000L
  )
}
make_normal_sigma_Id_spec <- function() {
  # The general-Gaussian adapter already owns the Euclidean distance and the
  # noncentral-chi-square distance-profile evaluation.  Reusing it avoids any
  # second implementation of the same profile formula.
  spec <- make_mvnormal_spec(unknown_param = "both")
  spec$name <- "normal_sigma_Id_euclidean"
  spec$fit_theta <- function(data, weights = NULL, null, control = list()) {
    fit_normal_sigma_Id_theta(data, weights, null, control)
  }
  spec$fast_multiplier_prepare <- function(data, theta_hat, ks_prep = NULL,
                                           cvm_prep = NULL, control = list()) {
    prep_normal_sigma_Id_fast(spec = make_normal_sigma_Id_spec(), data = data,
                  theta_hat = theta_hat, ks_prep = ks_prep, cvm_prep = cvm_prep,
                  control = control)
  }
  spec
}
