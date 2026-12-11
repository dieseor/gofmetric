logistic_gaussian_ar1_covariance <- function(ilr_dim, rho) {
  idx <- seq_len(ilr_dim)
  rho ^ abs(outer(idx, idx, "-"))
}
logistic_gaussian_ar1_covariance_deriv <- function(ilr_dim, rho) {
  lag <- abs(outer(seq_len(ilr_dim), seq_len(ilr_dim), "-"))
  lag * rho^pmax(lag - 1, 0)
}
normalize_logistic_gaussian_ar1_theta <- function(theta, ilr_dim = NULL) {
  if (!is.list(theta)) {
    stop("Logistic-Gaussian AR(1) theta must contain mu_ilr and rho.")
  }
  rho <- as.numeric(theta$rho)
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
rlogistic_gaussian_ar1 <- function(n, mu_ilr, rho) {
  rlogistic_gaussian_simplex(
    n = n,
    mu_ilr = mu_ilr,
    Sigma_ilr = logistic_gaussian_ar1_covariance(length(mu_ilr), rho)
  )
}
# The ilr model as a Gaussian restricted to (mu_ilr, rho)
logistic_gaussian_ar1_gaussian <- function(theta) {
  d <- theta$ilr_dim
  list(mu = theta$mu_ilr, Sigma = theta$Sigma_ilr,
       M = cbind(diag(d), rho = 0),
       dSigma = lapply(c(rep(0, d), 1), `*`,
                       logistic_gaussian_ar1_covariance_deriv(d, theta$rho)))
}
logistic_gaussian_ar1_profile_moments <- function(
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
logistic_gaussian_ar1_profile_loglik_from_moments <- function(rho, moments) {
  m <- moments
  -0.5 * ((m$d - 1L) * log1p(-rho^2) +
            (m$A + rho^2 * m$C - 2 * rho * m$B) / (1 - rho^2))
}
fit_logistic_gaussian_ar1_rho_global <- function(
  centered,
  probability_weights
) {
  # rho is searched in [-0.995, 0.995]: a bound is the estimate when no
  # interior stationary root has a larger profile likelihood.
  rho_bound <- 0.995
  m <- logistic_gaussian_ar1_profile_moments(centered, probability_weights)
  # polyroot() expects coefficients in increasing powers:
  # a0 + a1*rho + a2*rho^2 + a3*rho^3.
  roots <- polyroot(c(m$B, (m$d - 1L) - (m$A + m$C), m$B, -(m$d - 1L)))
  real_roots <- Re(roots[abs(Im(roots)) <= 1e-9 * pmax(1, abs(Re(roots)))])
  candidates <- unique(c(-rho_bound, real_roots[abs(real_roots) < rho_bound],
                         rho_bound))
  objectives <- vapply(candidates,
                       logistic_gaussian_ar1_profile_loglik_from_moments,
                       numeric(1), moments = m)
  candidates[[which.max(objectives)]]
}
fit_logistic_gaussian_ar1_theta <- function(data, weights = NULL, null, control = list()) {
  if (null$type == "simple") {
    return(normalize_logistic_gaussian_ar1_theta(null$theta, data$ilr_dim))
  }
  if (data$ilr_dim < 2L) {
    stop("The Logistic-Gaussian AR(1) model with unknown rho requires d >= 2.")
  }
  prob_weights <- probability_weights(weights, nrow(data$ilr))
  # Exact profiled MLE:
  # for every fixed rho, the Gaussian MLE of mu is the weighted mean.
  mu_hat <- colSums(data$ilr * prob_weights)
  rho_hat <- fit_logistic_gaussian_ar1_rho_global(
    sweep(data$ilr, 2L, mu_hat, FUN = "-"), prob_weights)
  normalize_logistic_gaussian_ar1_theta(list(mu_ilr = mu_hat, rho = rho_hat),
                                        data$ilr_dim)
}
make_logistic_gaussian_ar1_spec <- function() {
  modifyList(make_logistic_gaussian_spec(), list(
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
