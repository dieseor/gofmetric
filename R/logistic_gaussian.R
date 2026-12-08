
logistic_gaussian_ilr_basis <- function(ambient_dim) {
  ambient_dim <- as.integer(ambient_dim)
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) ||
      ambient_dim < 2L) {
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
    if (length(unique(lengths(data))) != 1L) {
      stop("Logistic Gaussian observations must have the same dimension.")
    }
    data <- do.call(rbind, data)
  } else if (is.vector(data)) {
    data <- matrix(data, nrow = 1L)
  } else {
    data <- as.matrix(data)
  }

  if (!is.matrix(data) || nrow(data) == 0L || ncol(data) < 2L) {
    stop("Logistic Gaussian data must be a non-empty matrix with at least ",
         "two columns.")
  }

  data
}
normalize_logistic_gaussian_data <- function(data, control = list(), common_scale = FALSE,
                              reference_scale = NULL, keep_scale = FALSE) {
  if (inherits(data, "logistic_gaussian_simplex_data")) {
    if (keep_scale) attr(data, "input_scale") <- 1
    return(data)
  }

  simplex <- coerce_logistic_gaussian_simplex_matrix(data)
  if (!is.numeric(simplex) || is.complex(simplex) || any(!is.finite(simplex))) {
    stop("Logistic Gaussian data must have finite numeric coordinates.")
  }
  simplex <- matrix(as.numeric(simplex), nrow = nrow(simplex),
                    ncol = ncol(simplex))

  if (any(simplex <= 0)) {
    stop("Logistic Gaussian data must lie in the interior of the simplex.")
  }

  row_sums <- rowSums(simplex)
  tol <- 1e-8
  if (any(!is.finite(row_sums))) {
    stop("Logistic Gaussian data rows must have finite sums.", call. = FALSE)
  }
  if (!is.null(reference_scale)) {
    check_fixed_center_scale(row_sums, reference_scale, tol)
  } else if (common_scale) {
    if (!all(abs(row_sums - 1) <= tol) && !has_common_scale(row_sums, tol)) {
      stop("Logistic Gaussian observations must have a common row sum.",
           call. = FALSE)
    }
  } else if (any(abs(row_sums - 1) > tol)) {
    stop("Logistic Gaussian data rows must sum to 1 up to tolerance.")
  }

  simplex <- simplex / row_sums
  log_simplex <- log(simplex)
  clr_matrix <- log_simplex - rowMeans(log_simplex)
  basis <- logistic_gaussian_ilr_basis(ncol(simplex))
  ilr_matrix <- clr_matrix %*% basis

  normalized <- structure(
    list(simplex = simplex, ilr = ilr_matrix, basis = basis,
         ambient_dim = ncol(simplex), ilr_dim = ncol(simplex) - 1L),
    class = c("logistic_gaussian_simplex_data", "list")
  )
  if (keep_scale) attr(normalized, "input_scale") <- max(row_sums)
  normalized
}
logistic_gaussian_ilr_matrix <- function(data, control = list()) {
  normalize_logistic_gaussian_data(data, control)$ilr
}
logistic_gaussian_point_to_ilr <- function(point, ambient_dim = NULL, control = list()) {
  normalized <- normalize_logistic_gaussian_data(point, control)
  if (!is.null(ambient_dim) &&
      normalized$ambient_dim != as.integer(ambient_dim)) {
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

  theta <- normalize_logistic_gaussian_theta(list(mu_ilr = mu_ilr, Sigma_ilr = Sigma_ilr),
                              control = control)
  z <- mvtnorm::rmvnorm(n = n, mean = theta$mu_ilr, sigma = theta$Sigma_ilr)
  logistic_gaussian_ilr_to_simplex(z, ambient_dim = theta$ambient_dim)
}
normalize_logistic_gaussian_theta <- function(theta, ambient_dim = NULL, control = list()) {
  if (!is.list(theta)) {
    stop("Logistic Gaussian theta must be a list.")
  }
  mu_ilr <- as.numeric(theta$mu_ilr %||% theta$mu)
  ambient_dim <-
    as.integer(ambient_dim %||% theta$ambient_dim %||% (length(mu_ilr) + 1L))
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) ||
      ambient_dim < 2L) {
    stop("`ambient_dim` must be an integer greater than or equal to 2.")
  }

  # In ilr coordinates the model is the multivariate normal
  ilr <- normalize_mvnormal_theta(
    list(mu = mu_ilr, Sigma = theta$Sigma_ilr %||% theta$Sigma),
    ambient_dim = ambient_dim - 1L, control = control,
    label = "Logistic Gaussian")
  lg_theta_from_mvnormal(ilr, basis = theta$basis)
}
lg_theta_from_mvnormal <- function(ilr, basis = NULL) {
  ambient_dim <- ilr$ambient_dim + 1L
  list(mu_ilr = ilr$mu, Sigma_ilr = ilr$Sigma,
       basis = basis %||% logistic_gaussian_ilr_basis(ambient_dim), ambient_dim = ambient_dim,
       ilr_dim = ilr$ambient_dim, eigenvalues_full = ilr$eigenvalues_full,
       eigenvectors_full = ilr$eigenvectors_full,
       positive_idx = ilr$positive_idx, rank = ilr$rank)
}
fit_logistic_gaussian_theta <- function(data, weights = NULL, null, unknown_param = "both",
                         control = list()) {
  normalized <- normalize_logistic_gaussian_data(data, control)
  if (is.list(null) && identical(null$type, "simple")) {
    return(normalize_logistic_gaussian_theta(null$theta, ambient_dim = normalized$ambient_dim,
                              control = control))
  }

  # Composite null: fit the multivariate normal to the ilr coordinates
  if (is.list(null)) {
    fixed <- null$fixed %||% list()
    null$fixed <- list(mu = fixed$mu_ilr %||% fixed$mu,
                       Sigma = fixed$Sigma_ilr %||% fixed$Sigma)
  }
  ilr <- fit_mvnormal_theta(normalized$ilr, weights = weights, null = null,
                            unknown_param = unknown_param, control = control,
                            label = "Logistic Gaussian")
  lg_theta_from_mvnormal(ilr)
}
prepare_logistic_gaussian_fast_multiplier <- function(spec, data, theta_hat, ks_prep = NULL, cvm_prep = NULL,
                         control = list(), unknown_param = "both") {
  normalized <- normalize_logistic_gaussian_data(data, control)
  theta_hat <- normalize_logistic_gaussian_theta(theta_hat,
                                  ambient_dim = normalized$ambient_dim,
                                  control = control)
  ilr_theta <- list(mu = theta_hat$mu_ilr, Sigma = theta_hat$Sigma_ilr,
                    eigenvalues_full = theta_hat$eigenvalues_full,
                    eigenvectors_full = theta_hat$eigenvectors_full)
  gaussian_fast_prep(
    spec, normalized, normalized$ilr, ilr_theta,
    ks_coordinates = function(omega) normalize_logistic_gaussian_data(omega, control)$ilr,
    sample_aux = function(n) {
      x <- rlogistic_gaussian_simplex(n, mu_ilr = theta_hat$mu_ilr,
                       Sigma_ilr = theta_hat$Sigma_ilr, control = control)
      list(sample = x, z = logistic_gaussian_ilr_matrix(x, control))
    },
    ks_prep = ks_prep, cvm_prep = cvm_prep, control = control, unknown_param = unknown_param
  )
}
make_logistic_gaussian_spec <- function(unknown_param = "both") {
  make_gaussian_spec(
    name = "logistic_gaussian_aitchison",
    label = "logistic-Gaussian ilr",
    distance_type = "aitchison",
    unknown_param = unknown_param,
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_logistic_gaussian_theta(data = data, weights = weights, null = null,
                   unknown_param = unknown_param, control = control)
    },
    normalize_theta = normalize_logistic_gaussian_theta,
    gauss = function(theta) {
      list(mu = theta$mu_ilr, Sigma = theta$Sigma_ilr,
           eigenvalues_full = theta$eigenvalues_full,
           eigenvectors_full = theta$eigenvectors_full,
           positive_idx = theta$positive_idx)
    },
    coords = logistic_gaussian_ilr_matrix,
    point = function(omega, theta, control) {
      logistic_gaussian_point_to_ilr(omega, ambient_dim = theta$ambient_dim, control = control)
    },
    distance_matrix = function(data, omega, control = list()) {
      x <- normalize_logistic_gaussian_data(data, control)
      # Sample centers are already closed. Reuse their ilr coordinates to
      # avoid rounding the same observations twice at their own centers.
      centers <- if (identical(omega, x$simplex)) x else
        normalize_logistic_gaussian_data(omega, control)
      euclidean_distance_matrix(x$ilr, centers$ilr)
    },
    normalize_data = function(data, control, keep_scale = FALSE) {
      normalize_logistic_gaussian_data(data, control, common_scale = TRUE,
                        keep_scale = keep_scale)
    },
    n_obs = function(data, control = list()) nrow(normalize_logistic_gaussian_data(data, control)$simplex),
    observation_at = function(data, idx, control = list()) {
      normalize_logistic_gaussian_data(data, control)$simplex[idx, , drop = TRUE]
    },
    fast_prepare = function(data, theta_hat, ks_prep = NULL, cvm_prep = NULL,
                            control = list()) {
      prepare_logistic_gaussian_fast_multiplier(
        spec = make_logistic_gaussian_spec(unknown_param = unknown_param),
        data = data, theta_hat = theta_hat, ks_prep = ks_prep,
        cvm_prep = cvm_prep, control = control, unknown_param = unknown_param)
    },
    extras = list(
      normalize_centers = function(omega, control, reference_scale) {
        normalize_logistic_gaussian_data(omega, control, reference_scale = reference_scale)
      }
    )
  )
}
