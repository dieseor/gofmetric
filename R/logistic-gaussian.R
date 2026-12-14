# Orthonormal basis of the clr hyperplane (Helmert contrasts)
logistic_gaussian_ilr_basis <- function(ambient_dim) {
  ambient_dim <- as.integer(ambient_dim)
  basis <- matrix(0, nrow = ambient_dim, ncol = ambient_dim - 1L)
  for (j in seq_len(ambient_dim - 1L)) {
    basis[seq_len(j), j] <- 1 / sqrt(j * (j + 1))
    basis[j + 1L, j] <- -sqrt(j / (j + 1))
  }

  basis
}
# Check compositional data and store them with their ilr coordinates
normalize_logistic_gaussian_data <- function(data, common_scale = FALSE) {
  if (inherits(data, "logistic_gaussian_simplex_data")) {
    return(data)
  }

  if (is.list(data) && !is.data.frame(data)) {
    stop("Logistic Gaussian data must be a matrix or numeric data frame.")
  }
  simplex <- as_row_matrix(data)
  if (nrow(simplex) == 0L || ncol(simplex) < 2L) {
    stop("Logistic Gaussian data need at least one row and two columns.")
  }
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
      ilr_dim = ncol(simplex) - 1L
    ),
    class = c("logistic_gaussian_simplex_data", "list")
  )
}
# ilr coordinates of compositional data
logistic_gaussian_ilr_matrix <- function(data) {
  normalize_logistic_gaussian_data(data)$ilr
}
# Map ilr coordinates back to the simplex
logistic_gaussian_ilr_to_simplex <- function(z) {
  z <- as_row_matrix(z)
  basis <- logistic_gaussian_ilr_basis(ncol(z) + 1L)
  clr_matrix <- z %*% t(basis)
  # Softmax of the clr rows, shifted by their maxima to avoid overflow
  row_max <- do.call(pmax.int, lapply(seq_len(ncol(clr_matrix)),
                                      function(j) clr_matrix[, j]))
  exp_shifted <- exp(sweep(clr_matrix, 1L, row_max, FUN = "-"))
  exp_shifted / rowSums(exp_shifted)
}
# Check a logistic Gaussian parameter: in ilr coordinates, the model is
# multivariate normal
normalize_logistic_gaussian_theta <- function(theta, ilr_dim = NULL) {
  if (!is.list(theta)) {
    stop("Logistic Gaussian theta must be a list.")
  }
  logistic_gaussian_theta_from_mvnormal(normalize_mvnormal_theta(
    list(mu = theta[["mu_ilr"]], Sigma = theta[["Sigma_ilr"]]), ilr_dim,
    "Logistic Gaussian"))
}
# Express a normal parameter of the ilr coordinates as a logistic Gaussian
# parameter
logistic_gaussian_theta_from_mvnormal <- function(ilr) {
  c(list(mu_ilr = ilr$mu, Sigma_ilr = ilr$Sigma,
         ambient_dim = ilr$ambient_dim + 1L, ilr_dim = ilr$ambient_dim),
    ilr[c("eigenvalues_full", "eigenvectors_full")])
}
# Return the specified logistic Gaussian parameter (simple null) or fit the
# model (composite null)
fit_logistic_gaussian_theta <- function(data, weights = NULL, null,
                                        unknown_param) {
  if (null$type == "simple") {
    return(normalize_logistic_gaussian_theta(null$theta, data$ilr_dim))
  }

  # Composite null: fit the multivariate normal to the ilr coordinates
  fixed <- null$fixed %||% list()
  null$fixed <- list(mu = fixed[["mu_ilr"]], Sigma = fixed[["Sigma_ilr"]])
  ilr <- fit_mvnormal_theta(data$ilr, weights = weights, null = null,
                            unknown_param = unknown_param,
                            label = "Logistic Gaussian")
  logistic_gaussian_theta_from_mvnormal(ilr)
}
# Build the model spec of the logistic Gaussian model on the simplex, with the
# Aitchison distance
make_logistic_gaussian_spec <- function(unknown_param) {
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
    normalize_data = function(data, control) {
      normalize_logistic_gaussian_data(data, common_scale = TRUE)
    },
    observation_at = function(data, idx) data$simplex[idx, , drop = TRUE]
  )
}

# AR(1) correlation matrix with entries rho^|i - j|
logistic_gaussian_ar1_covariance <- function(ilr_dim, rho) {
  stats::toeplitz(rho^(seq_len(ilr_dim) - 1L))
}
# Derivative in rho of the AR(1) correlation matrix
logistic_gaussian_ar1_covariance_deriv <- function(ilr_dim, rho) {
  lag <- seq_len(ilr_dim) - 1L
  stats::toeplitz(lag * rho^pmax(lag - 1, 0))
}
# Check a logistic Gaussian AR(1) parameter list(mu_ilr, rho)
normalize_logistic_gaussian_ar1_theta <- function(theta, ilr_dim = NULL) {
  if (!is.list(theta)) {
    stop("Logistic-Gaussian AR(1) theta must contain mu_ilr and rho.")
  }
  rho <- as.numeric(theta[["rho"]])
  if (length(rho) != 1L || !is.finite(rho) || abs(rho) >= 1) {
    stop("Logistic-Gaussian AR(1) rho must lie in (-1, 1).")
  }
  mu_ilr <- as.numeric(theta[["mu_ilr"]])
  base <- normalize_logistic_gaussian_theta(
    list(mu_ilr = mu_ilr,
         Sigma_ilr = logistic_gaussian_ar1_covariance(length(mu_ilr), rho)),
    ilr_dim)
  c(base, list(rho = rho))
}
# Express the ilr model as a structured Gaussian model with free parameters
# (mu_ilr, rho)
logistic_gaussian_ar1_gaussian <- function(theta) {
  d <- theta$ilr_dim
  list(mu = theta$mu_ilr, Sigma = theta$Sigma_ilr,
       M = cbind(diag(d), rho = 0),
       dSigma = lapply(c(rep(0, d), 1), `*`,
                       logistic_gaussian_ar1_covariance_deriv(d, theta$rho)))
}
# Weighted moments of the centered ilr coordinates on which the AR(1) profile
# likelihood depends
logistic_gaussian_ar1_loglik_moments <- function(
  centered,
  probability_weights
) {
  d <- ncol(centered)
  probability_weights <- probability_weights / sum(probability_weights)
  list(
    d = d,
    A = sum(probability_weights * rowSums(centered^2)),
    B = sum(probability_weights *
              rowSums(centered[, -d, drop = FALSE] *
                        centered[, -1L, drop = FALSE])),
    C = sum(probability_weights *
              rowSums(centered[, -c(1L, d), drop = FALSE]^2))
  )
}
# AR(1) profile log-likelihood in rho, up to a constant
logistic_gaussian_ar1_profile_loglik <- function(rho, moments) {
  m <- moments
  -0.5 * ((m$d - 1L) * log1p(-rho^2) +
            (m$A + rho^2 * m$C - 2 * rho * m$B) / (1 - rho^2))
}
# Global maximizer in rho of the AR(1) profile likelihood
fit_logistic_gaussian_ar1_rho_global <- function(
  centered,
  probability_weights
) {
  # rho is searched in [-0.995, 0.995]: a bound is the estimate when no
  # interior stationary root has a larger profile likelihood.
  rho_bound <- 0.995
  m <- logistic_gaussian_ar1_loglik_moments(centered, probability_weights)
  # The stationary points of the profile likelihood are the roots of a cubic
  # in rho (coefficients in increasing powers for polyroot)
  roots <- polyroot(c(m$B, (m$d - 1L) - (m$A + m$C), m$B, -(m$d - 1L)))
  real_roots <- Re(roots[abs(Im(roots)) <= 1e-9 * pmax(1, abs(Re(roots)))])
  candidates <- unique(c(-rho_bound, real_roots[abs(real_roots) < rho_bound],
                         rho_bound))
  objectives <- vapply(candidates,
                       logistic_gaussian_ar1_profile_loglik,
                       numeric(1), moments = m)
  candidates[[which.max(objectives)]]
}
# Return the specified AR(1) parameter (simple null) or fit it by weighted
# maximum likelihood
fit_logistic_gaussian_ar1_theta <- function(data, weights = NULL, null, control = list()) {
  if (null$type == "simple") {
    return(normalize_logistic_gaussian_ar1_theta(null$theta, data$ilr_dim))
  }
  if (data$ilr_dim < 2L) {
    stop("The Logistic-Gaussian AR(1) model with unknown rho requires d >= 2.")
  }
  prob_weights <- probability_weights(weights, nrow(data$ilr))
  # Exact profile MLE: for every fixed rho, the MLE of mu is the weighted mean
  mu_hat <- colSums(data$ilr * prob_weights)
  rho_hat <- fit_logistic_gaussian_ar1_rho_global(
    sweep(data$ilr, 2L, mu_hat, FUN = "-"), prob_weights)
  normalize_logistic_gaussian_ar1_theta(list(mu_ilr = mu_hat, rho = rho_hat),
                                        data$ilr_dim)
}
# Build the model spec of the logistic Gaussian AR(1) model
make_logistic_gaussian_ar1_spec <- function() {
  modifyList(make_logistic_gaussian_spec("both"), list(
    name = "logistic_gaussian_ar1_aitchison",
    fit_theta = fit_logistic_gaussian_ar1_theta,
    fast_multiplier_prepare = function(data, theta_hat, control) {
      prep_restricted_gaussian_fast(
        data$simplex, logistic_gaussian_ar1_gaussian(theta_hat), control,
        "logistic_gaussian_ar1_analytic_fisher",
        coords = logistic_gaussian_ilr_matrix,
        from_gauss = logistic_gaussian_ilr_to_simplex)
    }
  ))
}
