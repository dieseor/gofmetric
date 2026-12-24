# Lower triangle of a matrix, diagonal included, by columns.
vech <- function(mat) mat[lower.tri(mat, diag = TRUE)]

# Symmetric matrix from its vech.
ivech <- function(values, q) {
  out <- matrix(0, q, q)
  out[lower.tri(out, diag = TRUE)] <- values
  out[upper.tri(out)] <- t(out)[upper.tri(out)]
  out
}

# R reference for legendre_projection_cdf(): CDFs of omega'X at the thresholds x,
# with one r = omega'mu per column, from the Legendre coefficients of the
# densities of mu'X in the columns of coefs
legendre_projection_cdf_r <- function(x, r, coefs) {
  l <- seq_len(nrow(coefs) - 1L)
  p_r <- cpp_legendre_matrix(r, length(l))
  p_x <- cpp_legendre_matrix(x, length(l) + 1L)
  weights <- (coefs * t(p_r))[-1L, , drop = FALSE] / (2 * (2 * l + 1))
  out <- (x + 1) / 2 + (p_x[, l + 2L] - p_x[, l]) %*% weights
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
    list(theta = theta, lambda = lambda), length(theta))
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
