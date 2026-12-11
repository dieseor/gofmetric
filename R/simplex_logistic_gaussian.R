logistic_gaussian_ilr_basis <- function(ambient_dim) {
  ambient_dim <- as.integer(ambient_dim)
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
      stop("data cannot be empty.")
    }
    if (length(unique(lengths(data))) != 1L) {
      stop("Logistic Gaussian observations must have the same dimension.")
    }
    data <- do.call(rbind, data)
  } else {
    data <- as_row_matrix(data)
  }

  if (!is.matrix(data) || nrow(data) == 0L || ncol(data) < 2L) {
    stop("Logistic Gaussian data must be a non-empty matrix with at least ",
         "two columns.")
  }

  data
}
normalize_logistic_gaussian_data <- function(data, common_scale = FALSE) {
  if (inherits(data, "logistic_gaussian_simplex_data")) {
    return(data)
  }

  simplex <- coerce_logistic_gaussian_simplex_matrix(data)
  if (!is.numeric(simplex) || any(!is.finite(simplex))) {
    stop("Logistic Gaussian data must have finite numeric coordinates.")
  }
  simplex <- matrix(
    as.numeric(simplex),
    nrow = nrow(simplex),
    ncol = ncol(simplex)
  )

  if (any(simplex <= 0)) {
    stop("Logistic Gaussian data must lie in the interior of the simplex.")
  }

  row_sums <- rowSums(simplex)
  if (any(!is.finite(row_sums))) {
    stop("Logistic Gaussian data rows must have finite sums.", call. = FALSE)
  }
  tol <- 1e-8
  if (common_scale) {
    if (!all(abs(row_sums - 1) <= tol) &&
        1 - min(row_sums) / max(row_sums) > tol) {
      stop("Logistic Gaussian observations must have a common row sum.",
           call. = FALSE)
    }
  } else if (any(abs(row_sums - 1) > tol)) {
    stop("Logistic Gaussian data rows must sum to 1 up to tolerance.")
  }

  simplex <- simplex / row_sums
  log_simplex <- log(simplex)
  clr_matrix <- log_simplex - rowMeans(log_simplex)
  ilr_matrix <- clr_matrix %*% logistic_gaussian_ilr_basis(ncol(simplex))

  structure(
    list(
      simplex = simplex,
      ilr = ilr_matrix,
      ambient_dim = ncol(simplex),
      ilr_dim = ncol(simplex) - 1L
    ),
    class = c("logistic_gaussian_simplex_data", "list")
  )
}
logistic_gaussian_ilr_matrix <- function(data) {
  normalize_logistic_gaussian_data(data)$ilr
}
logistic_gaussian_ilr_to_simplex <- function(z, ambient_dim = NULL) {
  z <- as_row_matrix(z)
  basis <- logistic_gaussian_ilr_basis(ambient_dim %||% (ncol(z) + 1L))
  clr_matrix <- z %*% t(basis)
  row_softmax_matrix(clr_matrix)
}
rlogistic_gaussian_simplex <- function(n, mu_ilr, Sigma_ilr) {
  z <- mvtnorm::rmvnorm(n = n, mean = mu_ilr, sigma = Sigma_ilr)
  logistic_gaussian_ilr_to_simplex(z)
}
# In ilr coordinates the model is the multivariate normal
normalize_logistic_gaussian_theta <- function(theta, ilr_dim = NULL) {
  if (!is.list(theta)) {
    stop("Logistic Gaussian theta must be a list.")
  }
  lg_theta_from_mvnormal(normalize_mvnormal_theta(
    list(mu = theta[["mu_ilr"]], Sigma = theta[["Sigma_ilr"]]), ilr_dim,
    "Logistic Gaussian"))
}
lg_theta_from_mvnormal <- function(ilr) {
  c(list(mu_ilr = ilr$mu, Sigma_ilr = ilr$Sigma,
         ambient_dim = ilr$ambient_dim + 1L, ilr_dim = ilr$ambient_dim),
    ilr[c("eigenvalues_full", "eigenvectors_full", "positive_idx")])
}
fit_logistic_gaussian_theta <- function(data, weights = NULL, null,
                                        unknown_param = "both") {
  if (null$type == "simple") {
    return(normalize_logistic_gaussian_theta(null$theta, data$ilr_dim))
  }

  # Composite null: fit the multivariate normal to the ilr coordinates
  fixed <- null$fixed %||% list()
  null$fixed <- list(mu = fixed$mu_ilr, Sigma = fixed$Sigma_ilr)
  ilr <- fit_mvnormal_theta(data$ilr, weights = weights, null = null,
                            unknown_param = unknown_param,
                            label = "Logistic Gaussian")
  lg_theta_from_mvnormal(ilr)
}
make_logistic_gaussian_spec <- function(unknown_param = "both") {
  make_gaussian_spec(
    name = "logistic_gaussian_aitchison",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_logistic_gaussian_theta(data, weights, null, unknown_param)
    },
    unknown_param = unknown_param,
    gauss = function(theta) {
      c(list(mu = theta$mu_ilr, Sigma = theta$Sigma_ilr), theta)
    },
    coords = logistic_gaussian_ilr_matrix,
    from_gauss = logistic_gaussian_ilr_to_simplex,
    # The derivatives are centered at the re-closed observations, as the
    # observed profiles
    centers = function(data) logistic_gaussian_ilr_matrix(data$simplex),
    normalize_data = function(data, control) {
      normalize_logistic_gaussian_data(data, common_scale = TRUE)
    },
    observation_at = function(data, idx) data$simplex[idx, , drop = TRUE]
  )
}
