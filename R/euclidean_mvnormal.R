normalize_mvnormal_data <- function(data, control = list()) {
  if (is.vector(data)) {
    data <- matrix(data, nrow = 1L)
  } else {
    data <- as.matrix(data)
  }

  if (nrow(data) == 0L || ncol(data) == 0L) {
    stop("Multivariate normal data must be a non-empty matrix.")
  }

  if (!is.numeric(data)) {
    stop("Multivariate normal data must have real numeric coordinates.")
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
normalize_mvnormal_theta <- function(theta, ambient_dim = NULL,
                                     control = list(),
                                     label = "Multivariate normal") {
  if (!is.list(theta)) {
    stop(label, " theta must be a list containing mu and Sigma.")
  }

  mu <- as.numeric(theta$mu)
  Sigma <- theta$Sigma

  if (length(mu) == 0L || any(!is.finite(mu))) {
    stop(label, " theta requires a finite vector mu.")
  }

  ambient_dim <- ambient_dim %||% theta$ambient_dim %||% length(mu)
  ambient_dim <- as.integer(ambient_dim)
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) ||
      ambient_dim < 1L) {
    stop("ambient_dim must be a strictly positive integer.")
  }
  if (length(mu) != ambient_dim) {
    stop(label, " theta has incompatible dimension.")
  }

  Sigma <- as.matrix(Sigma)
  if (!all(dim(Sigma) == c(ambient_dim, ambient_dim))) {
    stop(label, " theta requires a square covariance matrix Sigma.")
  }
  if (any(!is.finite(Sigma))) {
    stop(label, " covariance must be finite.")
  }

  Sigma <- 0.5 * (Sigma + t(Sigma))

  # Relative tolerances, as in mvtnorm (semidefiniteness) and
  # Matrix::rankMatrix (rank), so the test is invariant to x -> c x
  eigen_sigma <- eigen(Sigma, symmetric = TRUE)
  lambda_max <- max(eigen_sigma$values[1L], 0)
  if (any(eigen_sigma$values < -sqrt(.Machine$double.eps) * lambda_max)) {
    stop(label, " covariance must be positive semidefinite.")
  }

  eigenvalues_full <- pmax(eigen_sigma$values, 0)
  positive_idx <- eigenvalues_full > ambient_dim * .Machine$double.eps * lambda_max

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
fit_mvnormal_theta <- function(
  data,
  weights = NULL,
  null,
  unknown_param = "both",
  control = list(),
  label = "Multivariate normal"
) {
  x <- data

  if (null$type == "simple") {
    return(normalize_mvnormal_theta(
      null$theta,
      ambient_dim = ncol(x),
      control = control,
      label = label
    ))
  }

  prob_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights)
  }

  # A fixed mean or covariance comes from null$fixed and is validated here
  fixed <- null$fixed %||% list()
  weighted_mean <- colSums(x * prob_weights)

  if (unknown_param == "mu") {
    theta <- normalize_mvnormal_theta(
      list(mu = weighted_mean, Sigma = fixed$Sigma),
      ambient_dim = ncol(x), control = control, label = label
    )
    # The composite null needs a nonsingular Sigma (score and information)
    if (theta$rank < ncol(x)) {
      stop(label, " fixed covariance Sigma must be positive definite in a ",
           "composite null.", call. = FALSE)
    }
    return(theta)
  }

  if (unknown_param == "sigma") {
    fixed_mu <- as.numeric(fixed$mu)
    if (length(fixed_mu) != ncol(x) || any(!is.finite(fixed_mu))) {
      stop(label, " fixed mean mu must be a finite vector of length ",
           ncol(x), ".", call. = FALSE)
    }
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
prep_mvnormal_fast <- function(spec, data, theta_hat, ks_prep = NULL,
                               cvm_prep = NULL, control = list(),
                               unknown_param = "both") {
  gaussian_fast_prep(
    spec, data, data, theta_hat,
    ks_coordinates = function(omega) normalize_mvnormal_data(omega, control),
    sample_aux = function(n) {
      x <- mvtnorm::rmvnorm(n = n, mean = theta_hat$mu, sigma = theta_hat$Sigma)
      list(sample = x, z = x)
    },
    ks_prep = ks_prep, cvm_prep = cvm_prep, control = control, unknown_param = unknown_param
  )
}
make_mvnormal_spec <- function(unknown_param = "both") {
  make_gaussian_spec(
    name = "mvnormal_euclidean",
    label = "multivariate-normal",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_mvnormal_theta(data = data, weights = weights, null = null,
                         unknown_param = unknown_param, control = control)
    },
    gauss = identity,
    coords = normalize_mvnormal_data,
    point = function(omega, theta, control) as.numeric(omega),
    distance_matrix = function(data, omega, control = list()) {
      cpp_euclidean_distance_matrix(data, normalize_mvnormal_data(omega, control))
    },
    normalize_data = normalize_mvnormal_data,
    n_obs = nrow,
    observation_at = function(data, idx) data[idx, , drop = TRUE],
    fast_prepare = function(
      data,
      theta_hat,
      ks_prep = NULL,
      cvm_prep = NULL,
      control = list()
    ) {
      prep_mvnormal_fast(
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
}
