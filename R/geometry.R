# Sphere and circle coordinates and distances.

# Chordal or geodesic distances between the rows of data and of centers, all
# unit vectors
sphere_distance_matrix_normalized <- function(data, centers, distance_type) {
  dot_products <- pmax(pmin(data %*% t(centers), 1), -1)
  if (distance_type == "chordal") {
    sqrt(2 * (1 - dot_products))
  } else {
    acos(dot_products)
  }
}
# Diameter of the unit sphere: pi (geodesic) or 2 (chordal)
sphere_diameter <- function(distance_type) {
  if (distance_type == "geodesic") pi else 2
}
# Express the distance condition d(x, y) <= t as a lower bound on the dot
# product of two unit vectors.
sphere_distance_to_dot_threshold <- function(t, distance_type = "chordal") {
  threshold <- if (distance_type == "geodesic") cos(t) else 1 - t^2 / 2
  pmin(pmax(threshold, -1), 1)
}
# Check a vector and scale it to unit length
normalize_unit_vector <- function(x, arg_name = "x", min_length = 3L) {
  x <- as.numeric(x)
  if (length(x) < min_length) {
    stop(sprintf("%s must have length at least %d.", arg_name, min_length))
  }
  x_norm <- sqrt(sum(x^2))
  if (!is.finite(x_norm) || x_norm <= 0) {
    stop(sprintf("%s must have a finite, strictly positive norm.", arg_name))
  }

  x / x_norm
}
# Check a matrix and scale its rows to unit length, optionally requiring that
# they share a common radius
normalize_unit_matrix <- function(x, arg_name = "x", min_ncol = 3L,
                                     common_radius = FALSE) {
  if (!is.matrix(x)) x <- as_row_matrix(x)

  if (nrow(x) == 0L || ncol(x) < min_ncol) {
    stop(sprintf("%s must be a non-empty matrix with at least %d columns.",
                 arg_name, min_ncol))
  }
  if (!is.numeric(x)) {
    stop(sprintf("%s must have numeric coordinates.", arg_name))
  }

  norms <- sqrt(rowSums(x^2))
  if (any(!is.finite(norms)) || any(norms <= 0)) {
    stop(sprintf("%s must contain rows with finite, strictly positive norms.",
                 arg_name))
  }

  if (common_radius &&
      1 - min(norms) / max(norms) > sqrt(.Machine$double.eps)) {
    stop("Observations must lie on a common sphere centered at the origin.",
         call. = FALSE)
  }

  x / norms
}
# Sample n points uniformly on S^2
sample_uniform_s2 <- function(n) {
  z <- matrix(rnorm(n * 3L), nrow = n, ncol = 3L)
  z / sqrt(rowSums(z^2))
}
# Orthonormal basis of the plane orthogonal to mu in R^3
orthonormal_complement <- function(mu) {
  mu <- normalize_unit_vector(mu, arg_name = "mu", min_length = 3L)
  q_complete <- qr.Q(qr(cbind(mu, diag(3L))), complete = TRUE)
  q_complete[, -1L, drop = FALSE]
}

# Arcs of the circle within a chordal distance of a point.

# Half-width angle of the arc within chordal distance t of a point
s1_chordal_half_width <- function(t) {
  t <- pmin(pmax(t, 0), 2)
  2 * asin(t / 2)
}
# Arcs of the circle (start and end angles) within chordal distance t of omega
s1_event_segments_chordal <- function(omega, t) {
  if (t <= 1e-12) {
    return(matrix(
      numeric(0), ncol = 2, dimnames = list(NULL, c("start", "end"))))
  }
  if (t >= 2 - 1e-12) {
    return(matrix(c(0, 2 * pi), ncol = 2, byrow = TRUE,
                  dimnames = list(NULL, c("start", "end"))))
  }
  theta <- circle_angle_from_point(omega)
  delta <- s1_chordal_half_width(t)
  # The arc is nonempty and shorter than the circle, as 1e-12 < t < 2 - 1e-12
  start_wrapped <- wrap_angle_2pi(theta - delta)
  end_wrapped <- wrap_angle_2pi(theta + delta)
  if (start_wrapped < end_wrapped) {
    return(matrix(c(start_wrapped, end_wrapped), ncol = 2, byrow = TRUE,
                  dimnames = list(NULL, c("start", "end"))))
  }

  # The arc wraps around angle 0: split it in two
  rbind(
    c(0, end_wrapped),
    c(start_wrapped, 2 * pi)
  )
}

# Wrap an angle to [0, 2 pi)
wrap_angle_2pi <- function(theta) theta %% (2 * pi)
# Angle in [0, 2 pi) of a point on the circle
circle_angle_from_point <- function(omega) {
  wrap_angle_2pi(atan2(omega[2], omega[1]))
}
