# Logistic Gaussian models on the simplex with the Aitchison distance. In ilr
# coordinates they are normal models with the Euclidean distance, so the data
# are transformed once and the test works in those coordinates.

# Compute an orthonormal basis for the ilr transformation.
logistic_gaussian_ilr_basis <- function(ambient_dim) {
  ambient_dim <- as.integer(ambient_dim)
  basis <- matrix(0, nrow = ambient_dim, ncol = ambient_dim - 1L)
  for (j in seq_len(ambient_dim - 1L)) {
    basis[seq_len(j), j] <- 1 / sqrt(j * (j + 1))
    basis[j + 1L, j] <- -sqrt(j / (j + 1))
  }

  basis
}
# Check compositional data and return their ilr coordinates
logistic_gaussian_ilr_matrix <- function(data) {
  simplex <- unname(normalize_data_matrix(data, 2L))
  if (any(simplex <= 0)) {
    stop("Logistic Gaussian data must lie in the interior of the simplex.")
  }

  row_sums <- rowSums(simplex)
  if (any(!is.finite(row_sums))) {
    stop("Logistic Gaussian data rows must have finite sums.", call. = FALSE)
  }
  tol <- 1e-8
  if (!all(abs(row_sums - 1) <= tol) &&
      1 - min(row_sums) / max(row_sums) > tol) {
    stop("Logistic Gaussian observations must have a common row sum.",
         call. = FALSE)
  }

  simplex <- simplex / row_sums
  log_simplex <- log(simplex)
  clr_matrix <- log_simplex - rowMeans(log_simplex)
  clr_matrix %*% logistic_gaussian_ilr_basis(ncol(simplex))
}
# Express the normal parameter of the ilr coordinates as a logistic Gaussian
# parameter, with the dimensions of the simplex and of the coordinates
logistic_gaussian_theta_from_mvnormal <- function(ilr) {
  c(ilr[c("mu", "Sigma")],
    list(ambient_dim = ilr$ambient_dim + 1L, ilr_dim = ilr$ambient_dim),
    ilr[c("eigenvalues_full", "eigenvectors_full")])
}
# Build the model spec of the logistic Gaussian model on the simplex, with the
# Aitchison distance: a multivariate normal model of the ilr coordinates
make_logistic_gaussian_spec <- function(unknown_param) {
  modifyList(make_mvnormal_spec(unknown_param), list(
    name = "logistic_gaussian_aitchison",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      logistic_gaussian_theta_from_mvnormal(
        fit_mvnormal_theta(data, weights, null, unknown_param))
    },
    normalize_data = logistic_gaussian_ilr_matrix
  ))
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
# Check a logistic Gaussian AR(1) parameter list(mu, rho)
normalize_logistic_gaussian_ar1_theta <- function(theta, ilr_dim) {
  rho <- check_number_argument(as.numeric(theta[["rho"]]), "rho", -1, 1)
  Sigma <- logistic_gaussian_ar1_covariance(ilr_dim, rho)
  base <- normalize_mvnormal_theta(list(mu = theta[["mu"]], Sigma = Sigma),
                                   ilr_dim)
  c(logistic_gaussian_theta_from_mvnormal(base), list(rho = rho))
}
# Express the ilr model as a structured Gaussian model with free parameters
# (mu, rho)
logistic_gaussian_ar1_gaussian <- function(theta) {
  d <- theta$ilr_dim
  c(theta, list(
    M = cbind(diag(d), rho = 0),
    dSigma = lapply(c(rep(0, d), 1), `*`,
                    logistic_gaussian_ar1_covariance_deriv(d, theta$rho))))
}
# Global maximizer in rho of the AR(1) profile likelihood, which depends on the
# centered ilr coordinates through their weighted moments A, B and C
fit_logistic_gaussian_ar1_rho <- function(centered, prob_weights) {
  d <- ncol(centered)
  A <- sum(prob_weights * rowSums(centered^2))
  B <- sum(prob_weights * rowSums(centered[, -d, drop = FALSE] *
                                    centered[, -1L, drop = FALSE]))
  C <- sum(prob_weights * rowSums(centered[, -c(1L, d), drop = FALSE]^2))
  # The stationary points of the profile likelihood are the roots of a cubic
  # in rho (coefficients in increasing powers for polyroot)
  roots <- polyroot(c(B, (d - 1L) - (A + C), B, -(d - 1L)))
  real_roots <- Re(roots[abs(Im(roots)) <= 1e-9 * pmax(1, abs(Re(roots)))])
  # Maximize the profile likelihood over [-0.995, 0.995], allowing boundary
  # solutions.
  rho_bound <- 0.995
  rho <- unique(c(-rho_bound, real_roots[abs(real_roots) < rho_bound],
                  rho_bound))
  loglik <- -0.5 * ((d - 1L) * log1p(-rho^2) +
                      (A + rho^2 * C - 2 * rho * B) / (1 - rho^2))
  rho[[which.max(loglik)]]
}
# Return the specified AR(1) parameter (simple null) or fit it by weighted
# maximum likelihood
fit_logistic_gaussian_ar1_theta <- function(data, weights = NULL, null, control = list()) {
  if (null$type == "simple") {
    return(normalize_logistic_gaussian_ar1_theta(null$theta, ncol(data)))
  }
  if (ncol(data) < 2L) {
    stop("The Logistic-Gaussian AR(1) model with unknown rho requires d >= 2.")
  }
  prob_weights <- probability_weights(weights, nrow(data))
  # Exact profile MLE: for every fixed rho, the MLE of mu is the weighted mean
  mu_hat <- colSums(data * prob_weights)
  rho_hat <- fit_logistic_gaussian_ar1_rho(
    sweep(data, 2L, mu_hat, FUN = "-"), prob_weights)
  normalize_logistic_gaussian_ar1_theta(list(mu = mu_hat, rho = rho_hat),
                                        ncol(data))
}
# Build the model spec of the logistic Gaussian AR(1) model
make_logistic_gaussian_ar1_spec <- function() {
  modifyList(make_logistic_gaussian_spec("both"), list(
    name = "logistic_gaussian_ar1_aitchison",
    fit_theta = fit_logistic_gaussian_ar1_theta,
    fast_multiplier_prepare = function(data, theta_hat, control) {
      prep_restricted_gaussian_fast(
        data, logistic_gaussian_ar1_gaussian(theta_hat), control,
        "logistic_gaussian_ar1_analytic_fisher")
    }
  ))
}
