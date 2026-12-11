normalize_mvnormal_data <- function(data, control = list()) {
  data <- as_row_matrix(data)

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
                                     label = "Multivariate normal") {
  if (!is.list(theta)) {
    stop(label, " theta must be a list containing mu and Sigma.")
  }

  mu <- as.numeric(theta$mu)
  Sigma <- theta$Sigma
  ambient_dim <- ambient_dim %||% length(mu)

  if (length(mu) == 0L || any(!is.finite(mu))) {
    stop(label, " theta requires a finite vector mu.")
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
# A fixed mean or covariance comes from null$fixed and is validated here
fit_mvnormal_theta <- function(data, weights = NULL, null,
                               unknown_param = "both",
                               label = "Multivariate normal") {
  if (null$type == "simple") {
    return(normalize_mvnormal_theta(null$theta, ncol(data), label))
  }
  prob_weights <- probability_weights(weights, nrow(data))
  fixed <- null$fixed %||% list()
  mu <- if (unknown_param == "sigma") as.numeric(fixed$mu) else
    colSums(data * prob_weights)
  if (length(mu) != ncol(data) || any(!is.finite(mu))) {
    stop(label, " fixed mean mu must be a finite vector of length ",
         ncol(data), ".", call. = FALSE)
  }
  Sigma <- if (unknown_param == "mu") fixed$Sigma else
    mvnormal_weighted_covariance(data, prob_weights, mu)
  theta <- normalize_mvnormal_theta(list(mu = mu, Sigma = Sigma), ncol(data),
                                    label)
  # The composite null needs a nonsingular Sigma (score and information); a
  # weighted refit may be singular
  if (theta$rank < ncol(data) && (unknown_param == "mu" || is.null(weights))) {
    stop(label, if (unknown_param == "mu") " fixed" else " fitted",
         " covariance Sigma must be positive definite in a composite null.",
         call. = FALSE)
  }
  theta
}
make_mvnormal_spec <- function(unknown_param = "both") {
  make_gaussian_spec(
    name = "mvnormal_euclidean",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_mvnormal_theta(data, weights, null, unknown_param)
    },
    unknown_param = unknown_param
  )
}
