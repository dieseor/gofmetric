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
# A fixed mu or sigma comes from null$fixed and is validated here; a fitted
# sigma may be zero
fit_normal_theta <- function(data, weights = NULL, null,
                             unknown_param = NULL) {
  if (null$type == "simple") {
    return(normalize_normal_theta(null$theta))
  }
  prob_weights <- probability_weights(weights, length(data))
  fixed <- null$fixed %||% list()
  mu <- if (unknown_param == "sigma") as.numeric(fixed$mu) else
    sum(prob_weights * data)
  if (unknown_param == "mu") {
    return(normalize_normal_theta(list(mu = mu, sigma = fixed$sigma)))
  }
  if (length(mu) != 1L || !is.finite(mu)) {
    stop("Composite normal null with unknown sigma requires null$fixed$mu.")
  }
  list(mu = mu, sigma = sqrt(sum(prob_weights * (data - mu)^2)))
}
prep_normal_fast <- function(data, theta_hat, control, unknown_param) {
  mu <- theta_hat$mu
  # The auxiliary draws depend on the exp(log(sigma)) round trip of a fitted
  # sigma
  sigma <- theta_hat$sigma
  if (unknown_param != "mu") sigma <- exp(log(sigma))
  free <- switch(unknown_param, mu = 1L, sigma = 2L, both = 1:2)
  prep_fast_score_model(data, control, function(sample) {
    centered <- sample - mu
    cbind(centered / sigma^2, -1 + centered^2 / sigma^2)[, free, drop = FALSE]
  }, function(n_aux) rnorm(n_aux, mean = mu, sd = sigma))
}
make_normal_spec <- function(unknown_param) {
  new_model_spec(
    name = "normal",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_normal_theta(data = data, weights = weights, null = null,
                       unknown_param = unknown_param)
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
    observation_at = function(data, idx) data[[idx]],
    fast_multiplier_prepare = function(...) {
      prep_normal_fast(..., unknown_param = unknown_param)
    }
  )
}

normalize_normal_sigma_Id_theta <- function(theta, ambient_dim = NULL) {
  if (!is.list(theta)) {
    stop("Normal-sigma-Id theta must be a list containing mu and sigma.")
  }
  sigma <- as.numeric(theta$sigma)
  if (length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) {
    stop("Normal-sigma-Id sigma must be a strictly positive finite scalar.")
  }
  mu <- as.numeric(theta$mu)
  base <- normalize_mvnormal_theta(
    list(mu = mu, Sigma = diag(sigma^2, length(mu))), ambient_dim,
    "Normal-sigma-Id")
  c(base, list(sigma = sigma, sigma2 = sigma^2))
}
# N(mu, sigma^2 I) as a Gaussian restricted to (mu, sigma)
normal_sigma_Id_gaussian <- function(theta) {
  d <- length(theta$mu)
  c(theta, list(M = cbind(diag(d), sigma = 0),
                dSigma = lapply(c(rep(0, d), 2 * theta$sigma), `*`, diag(d))))
}
fit_normal_sigma_Id_theta <- function(data, weights = NULL, null, control = list()) {
  x <- data
  if (null$type == "simple") {
    return(normalize_normal_sigma_Id_theta(
      null$theta,
      ambient_dim = ncol(x)
    ))
  }
  prob_weights <- probability_weights(weights, nrow(x))
  mu_hat <- colSums(x * prob_weights)
  z <- sweep(x, 2L, mu_hat, FUN = "-")
  sigma2_hat <- sum(prob_weights * rowSums(z^2)) / ncol(x)
  normalize_normal_sigma_Id_theta(
    list(mu = mu_hat, sigma = sqrt(sigma2_hat)),
    ambient_dim = ncol(x)
  )
}
make_normal_sigma_Id_spec <- function() {
  # N(mu, sigma^2 I) is a multivariate normal: reuse its distance and profiles
  modifyList(make_mvnormal_spec(), list(
    name = "normal_sigma_Id_euclidean",
    fit_theta = fit_normal_sigma_Id_theta,
    fast_multiplier_prepare = function(data, theta_hat, control) {
      prep_restricted_gaussian_fast(data, normal_sigma_Id_gaussian(theta_hat),
                                    control, "normal_sigma_Id_analytic_fisher")
    }
  ))
}
