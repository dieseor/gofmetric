# Symmetric matrix from its vech (lower triangle by columns).
ivech <- function(values, q) {
  out <- matrix(0, q, q)
  out[lower.tri(out, diag = TRUE)] <- values
  out[upper.tri(out)] <- t(out)[upper.tri(out)]
  out
}

# R reference for cpp_legendre_projection_cdf: CDF of omega'X at the
# thresholds in each row of x_matrix, with one r = omega'mu per row, from the
# Legendre coefficients of the density of mu'X
legendre_projection_cdf_r <- function(x_matrix, r, coefficients) {
  x_matrix <- pmin(pmax(as.matrix(x_matrix), -1), 1)
  l_max <- length(coefficients) - 1L
  p_r <- cpp_dp_legendre_matrix(as.numeric(r), l_max = l_max)
  p_x <- cpp_dp_legendre_matrix(as.numeric(x_matrix), l_max = l_max + 1L)
  out <- (x_matrix + 1) / 2
  for (ell in seq_len(l_max)) {
    out <- out + (p_x[, ell + 2L] - p_x[, ell]) / (2 * (2 * ell + 1)) *
      (coefficients[[ell + 1L]] * p_r[, ell + 1L])
  }
  pmin(pmax(out, 0), 1)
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
    cdf <- legendre_projection_cdf_r(cos(sphere_radius), rho,
                                     coefficients[q, ])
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

# N(mu, sigma^2 I) sample.
rnormal_sigma_Id <- function(n, mu, sigma) {
  mvtnorm::rmvnorm(n, mean = mu, sigma = diag(sigma^2, length(mu)))
}

# Point of H^q at distance chi from the vertex (1, 0, ..., 0), in the direction
# of angle in the plane of the first two spatial coordinates.
hyperboloid_point <- function(chi, angle = 0, q = 2L) {
  spatial <- rep.int(0, q)
  spatial[[1L]] <- sinh(chi) * cos(angle)
  if (q >= 2L) spatial[[2L]] <- sinh(chi) * sin(angle)
  c(cosh(chi), spatial)
}

# Central differences of the scalar function fun at x, one coordinate at a
# time, with steps relative_step * max(1, |x_j|)
central_difference <- function(fun, x, relative_step = 1e-5) {
  vapply(seq_along(x), function(j) {
    step <- relative_step * max(1, abs(x[[j]]))
    plus <- minus <- x
    plus[[j]] <- plus[[j]] + step
    minus[[j]] <- minus[[j]] - step
    (fun(plus) - fun(minus)) / (2 * step)
  }, numeric(1))
}
