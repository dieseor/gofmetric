# Symmetric matrix from its vech (lower triangle by columns).
ivech <- function(values, q) {
  out <- matrix(0, q, q)
  out[lower.tri(out, diag = TRUE)] <- values
  out[upper.tri(out)] <- t(out)[upper.tri(out)]
  out
}

# R reference for the compiled joint (sphere-time) profile: sums the weighted
# small-circle CDFs over the temporal quadrature nodes.
spherical_time_profile_block_r <- function(radii, rho, center_s, time_nodes,
                                           time_weights, coefficients) {
  radii <- as.matrix(radii)
  rho <- pmin(pmax(rho, -1), 1)
  out <- matrix(0, nrow(radii), ncol(radii))
  for (q in seq_along(time_nodes)) {
    sphere_radius <- pi * pmin(
      pmax(2 * radii - abs(center_s - time_nodes[q]), 0), 1)
    cdf <- small_circle_projection_cdf_legendre(x_matrix = cos(sphere_radius),
                                             r = rho,
                                             coefficients = coefficients[q, ],
                                             enforce_bounds = TRUE)
    out <- out + time_weights[q] * (1 - cdf)
  }
  pmin(pmax(out, 0), 1)
}

# Mean Gaussian log-likelihood of the rows of x under N(theta$mu, theta$Sigma):
# the reference for the analytic scores of the restricted Gaussian models.
gaussian_mean_loglik <- function(x, theta) {
  mean(mvtnorm::dmvnorm(x, theta$mu, theta$Sigma, log = TRUE))
}

# Restricted single-spiked normal sample: N(theta, I + lambda u u'), with
# u = theta / |theta|.
rrestricted_spiked_normal <- function(n, theta, lambda) {
  theta <- normalize_restricted_spiked_normal_theta(
    list(theta = theta, lambda = lambda))
  mvtnorm::rmvnorm(n, mean = theta$theta, sigma = theta$Sigma)
}
