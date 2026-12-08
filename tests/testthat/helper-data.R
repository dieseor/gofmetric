# Fibonacci lattice of n points on the unit sphere, used as a fixed KS grid.
sphere_lattice <- function(n) {
  i <- seq(0, n - 1)
  theta <- 2 * pi * i / ((1 + sqrt(5)) / 2)
  phi <- acos(1 - 2 * (i + 0.5) / n)
  cbind(cos(theta) * sin(phi), sin(theta) * sin(phi), cos(phi))
}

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
    cdf <- small_circle_projection_cdf_legendre_matrix(x_matrix = cos(sphere_radius),
                                             r = rho,
                                             coefficients = coefficients[q, ],
                                             enforce_bounds = TRUE)
    out <- out + time_weights[q] * (1 - cdf)
  }
  pmin(pmax(out, 0), 1)
}
