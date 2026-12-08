
normalize_mvnormal_data <- function(data, control = list()) {
  if (is.vector(data)) {
    data <- matrix(data, nrow = 1L)
  } else {
    data <- as.matrix(data)
  }

  if (!is.matrix(data) || nrow(data) == 0L || ncol(data) == 0L) {
    stop("Multivariate normal data must be a non-empty matrix.")
  }

  if (!is.numeric(data) || is.complex(data)) {
    stop("Multivariate normal data must have real numeric coordinates.")
  }
  data <- matrix(as.numeric(data), nrow = nrow(data), ncol = ncol(data))

  if (any(!is.finite(data))) {
    stop("Multivariate normal data must be finite.")
  }

  data
}
normalize_mvnormal_theta <- function(theta, ambient_dim = NULL,
                                     control = list(),
                                     label = "Multivariate normal") {
  if (!is.list(theta)) {
    stop(label, " theta must be a list containing `mu` and `Sigma`.")
  }

  mu <- as.numeric(theta$mu)
  Sigma <- theta$Sigma

  if (length(mu) == 0L || any(!is.finite(mu))) {
    stop(label, " theta requires a finite vector `mu`.")
  }

  ambient_dim <- ambient_dim %||% theta$ambient_dim %||% length(mu)
  ambient_dim <- as.integer(ambient_dim)
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) ||
      ambient_dim < 1L) {
    stop("`ambient_dim` must be a strictly positive integer.")
  }
  if (length(mu) != ambient_dim) {
    stop(label, " theta has incompatible dimension.")
  }

  Sigma <- as.matrix(Sigma)
  if (!all(dim(Sigma) == c(ambient_dim, ambient_dim))) {
    stop(label, " theta requires a square covariance matrix `Sigma`.")
  }
  if (any(!is.finite(Sigma))) {
    stop(label, " covariance must be finite.")
  }

  Sigma <- 0.5 * (Sigma + t(Sigma))
  tol <- as.numeric(control$covariance_tol %||% 1e-10)
  if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("`control$covariance_tol` must be a strictly positive finite scalar.")
  }

  eigen_sigma <- eigen(Sigma, symmetric = TRUE)
  if (any(eigen_sigma$values < -tol)) {
    stop(label, " covariance must be positive semidefinite.")
  }

  eigenvalues_full <- pmax(eigen_sigma$values, 0)
  positive_idx <- eigenvalues_full > tol

  list(mu = mu, Sigma = Sigma, ambient_dim = ambient_dim,
       eigenvalues_full = eigenvalues_full,
       eigenvectors_full = eigen_sigma$vectors, positive_idx = positive_idx,
       rank = sum(positive_idx))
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

  theta <- normalize_mvnormal_theta(list(mu = mu, Sigma = Sigma),
                                    control = control)

  mvtnorm::rmvnorm(n = n, mean = theta$mu, sigma = theta$Sigma)
}
fit_mvnormal_theta <- function(data, weights = NULL, null,
                               unknown_param = "both", control = list(),
                               label = "Multivariate normal") {
  x <- normalize_mvnormal_data(data, control)

  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least the field `type`.")
  }

  if (identical(null$type, "simple")) {
    return(normalize_mvnormal_theta(null$theta, ambient_dim = ncol(x),
                                    control = control, label = label))
  }

  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }

  unknown_param <- tolower(as.character(unknown_param %||% "both"))
  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported `unknown_param` for the ", label, " model.")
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
      stop("Composite ", label,
           " null with unknown `mu` requires `null$fixed$Sigma`.")
    }
    theta_out <- list(
      mu = weighted_mean,
      Sigma = normalize_mvnormal_theta(
        list(mu = rep.int(0, ncol(x)), Sigma = fixed_sigma_raw),
        ambient_dim = ncol(x),
        control = control, label = label
      )$Sigma
    )
    return(normalize_mvnormal_theta(theta_out, ambient_dim = ncol(x),
                                    control = control, label = label))
  }

  if (identical(unknown_param, "sigma")) {
    if (is.null(fixed_mu_raw)) {
      stop("Composite ", label,
           " null with unknown `Sigma` requires `null$fixed$mu`.")
    }
    fixed_mu <- normalize_mvnormal_theta(
      list(mu = fixed_mu_raw, Sigma = diag(ncol(x))),
      ambient_dim = ncol(x),
      control = control, label = label
    )$mu
    theta_out <- list(
      mu = fixed_mu,
      Sigma = mvnormal_weighted_covariance(x, prob_weights, fixed_mu)
    )
    return(normalize_mvnormal_theta(theta_out, ambient_dim = ncol(x),
                                    control = control, label = label))
  }

  theta_out <- list(
    mu = weighted_mean,
    Sigma = mvnormal_weighted_covariance(x, prob_weights, weighted_mean)
  )
  normalize_mvnormal_theta(theta_out, ambient_dim = ncol(x), control = control,
                           label = label)
}
prepare_mvnormal_fast_multiplier <- function(spec, data, theta_hat, ks_prep = NULL,
                               cvm_prep = NULL, control = list(),
                               unknown_param = "both") {
  normalized <- normalize_mvnormal_data(data, control)
  theta_hat <- normalize_mvnormal_theta(theta_hat,
                                        ambient_dim = ncol(normalized),
                                        control = control)
  gaussian_fast_prep(
    spec, normalized, normalized, theta_hat,
    ks_coordinates = function(omega) normalize_mvnormal_data(omega, control),
    sample_aux = function(n) {
      x <- rmvnormal_euclidean(n, mu = theta_hat$mu, Sigma = theta_hat$Sigma,
                               control = control)
      list(sample = x, z = x)
    },
    ks_prep = ks_prep, cvm_prep = cvm_prep, control = control, unknown_param = unknown_param
  )
}
make_mvnormal_spec <- function(unknown_param = "both") {
  make_gaussian_spec(
    name = "mvnormal_euclidean",
    label = "multivariate-normal",
    distance_type = "euclidean",
    unknown_param = unknown_param,
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_mvnormal_theta(data = data, weights = weights, null = null,
                         unknown_param = unknown_param, control = control)
    },
    normalize_theta = normalize_mvnormal_theta,
    gauss = identity,
    coords = normalize_mvnormal_data,
    point = function(omega, theta, control) {
      as.numeric(normalize_mvnormal_data(omega, control)[1L, , drop = TRUE])
    },
    distance_matrix = function(data, omega, control = list()) {
      euclidean_distance_matrix(normalize_mvnormal_data(data, control),
                                normalize_mvnormal_data(omega, control))
    },
    normalize_data = normalize_mvnormal_data,
    n_obs = function(data, control = list()) nrow(normalize_mvnormal_data(
      data, control)),
    observation_at = function(data, idx, control = list()) {
      normalize_mvnormal_data(data, control)[idx, , drop = TRUE]
    },
    fast_prepare = function(data, theta_hat, ks_prep = NULL, cvm_prep = NULL,
                            control = list()) {
      prepare_mvnormal_fast_multiplier(
        spec = make_mvnormal_spec(unknown_param = unknown_param), data = data,
        theta_hat = theta_hat, ks_prep = ks_prep, cvm_prep = cvm_prep,
        control = control, unknown_param = unknown_param)
    }
  )
}
