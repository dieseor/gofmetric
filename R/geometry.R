sphere_chart <- function(mu) {
  mu <- jp_normalize_unit_vector(mu, arg_name = "mu", min_length = 3L)
  list(
    mu0 = mu,
    basis = jp_orthonormal_complement(mu),
    ambient_dim = length(mu)
  )
}
sphere_chart_map <- function(chart, a) {
  u <- chart$mu0 + drop(chart$basis %*% a)
  norm_u <- sqrt(sum(u^2))
  list(
    mu = u / norm_u,
    u = u,
    norm_u = norm_u
  )
}
sphere_chart_jacobian <- function(
  chart,
  a
) {
  mapped <- sphere_chart_map(chart, a)
  mu <- mapped$mu
  projector <- diag(length(mu)) - tcrossprod(mu)
  (projector %*% chart$basis) / mapped$norm_u
}

sphere_direction_score <- function(sample, jacobian, coefficient) {
  t(vapply(seq_len(nrow(sample)), function(i) {
    drop(t(jacobian) %*% (coefficient[[i]] * sample[i, ]))
  }, numeric(2L)))
}

# Mathematical and numerical helpers: directional.

normalize_hvmf_hq_data <- function(data, common_scale = FALSE,
                                   reference_scale = NULL, keep_scale = FALSE) {
  if (is.vector(data)) {
    data <- matrix(data, nrow = 1L)
  } else {
    data <- as.matrix(data)
  }

  if (nrow(data) == 0L || ncol(data) < 3L) {
    stop("data must be a non-empty n x (q + 1) matrix with q >= 2.")
  }

  if (!is.numeric(data) || any(!is.finite(data))) {
    stop("HvMF data must have finite numeric coordinates.")
  }
  if (any(data[, 1L] <= 0)) {
    stop("HvMF data rows must satisfy x[1] > 0.")
  }

  squared_radii <- data[, 1L]^2 - rowSums(data[, -1L, drop = FALSE]^2)
  if (any(!is.finite(squared_radii) | squared_radii <= 0)) {
    stop("HvMF data must have a finite, negative squared Minkowski norm.",
         call. = FALSE)
  }
  # Rounding of x0^2 - |x|^2 is O(eps x0^2), so the relative tolerance grows
  # with x0^2 / (x0^2 - |x|^2) for points far from the vertex
  rounding <- data[, 1L]^2 / squared_radii
  tol <- 1e-12 + 64 * .Machine$double.eps * max(rounding)
  unit <- all(abs(squared_radii - 1) <= tol)
  if (!is.null(reference_scale)) {
    check_fixed_center_scale(squared_radii, reference_scale, tol)
  } else if (common_scale && !unit && !has_common_scale(squared_radii, tol)) {
    stop("HvMF observations must lie on a common hyperboloid.", call. = FALSE)
  } else if (!common_scale && !unit) {
    stop("HvMF data rows must satisfy <x, x>_M = -1 up to tolerance.")
  }

  if (!unit) data <- data / sqrt(squared_radii)
  # Reference for fixed centers: the squared radius with the least rounding
  if (keep_scale) {
    attr(data, "input_scale") <- squared_radii[[which.min(rounding)]]
  }
  data
}
hvmf_minkowski_inner_product <- function(x, y) {
  -x[[1L]] * y[[1L]] + sum(x[-1L] * y[-1L])
}
hvmf_distance_matrix_normalized <- function(omega_matrix, data_matrix) {
  minkowski_data <- data_matrix
  minkowski_data[, 1L] <- -minkowski_data[, 1L]
  acosh(pmax(-(omega_matrix %*% t(minkowski_data)), 1))
}
sphere_distance_matrix_normalized <- function(data, centers, distance_type) {
  dot_products <- pmax(pmin(data %*% t(centers), 1), -1)
  if (identical(distance_type, "chordal")) {
    sqrt(2 * (1 - dot_products))
  } else {
    acos(dot_products)
  }
}
sphere_distance_to_dot_threshold <- function(t, distance_type = "chordal") {
  distance_type <- match.arg(distance_type, choices = c("chordal", "geodesic"))
  input_is_matrix <- is.matrix(t)
  t_dims <- if (input_is_matrix) dim(t) else NULL
  t <- as.numeric(t)
  if (distance_type == "chordal") {
    threshold <- 1 - (t^2) / 2
  } else {
    threshold <- cos(t)
  }
  threshold <- pmin(pmax(threshold, -1), 1)
  if (input_is_matrix) {
    matrix(threshold, nrow = t_dims[[1L]], ncol = t_dims[[2L]])
  } else {
    threshold
  }
}
jp_normalize_unit_vector <- function(x, arg_name = "x", min_length = 3L) {
  x <- as.numeric(x)
  if (length(x) < min_length) {
    stop(sprintf("%s must have length at least %d.", arg_name, min_length))
  }
  if (any(!is.finite(x))) {
    stop(sprintf("%s must be finite.", arg_name))
  }

  x_norm <- sqrt(sum(x^2))
  if (!is.finite(x_norm) || x_norm <= 0) {
    stop(sprintf("%s must have strictly positive norm.", arg_name))
  }

  x / x_norm
}
has_common_scale <- function(scales, tol) {
  1 - min(scales) / max(scales) <= tol
}
check_fixed_center_scale <- function(scales, reference_scale, tol) {
  if (!all(abs(scales - 1) <= tol) &&
      !all(abs(scales / reference_scale - 1) <= tol)) {
    stop("Fixed KS centers must all have the observation scale or all have ",
         "unit scale.", call. = FALSE)
  }
}
jp_normalize_unit_matrix <- function(
  x, arg_name = "x", min_ncol = 3L, common_radius = FALSE,
  reference_scale = NULL, keep_scale = FALSE) {
  if (is.vector(x)) {
    x <- matrix(x, nrow = 1L)
  } else {
    x <- as.matrix(x)
  }

  if (nrow(x) == 0L || ncol(x) < min_ncol) {
    stop(sprintf("%s must be a non-empty matrix with at least %d columns.",
                 arg_name, min_ncol))
  }
  if (!is.numeric(x) || any(!is.finite(x))) {
    stop(sprintf("%s must have finite numeric coordinates.", arg_name))
  }

  norms <- sqrt(rowSums(x^2))
  if (any(!is.finite(norms)) || any(norms <= 0)) {
    stop(sprintf("%s must contain rows with finite, strictly positive norms.",
                 arg_name))
  }

  tol <- sqrt(.Machine$double.eps)
  if (!is.null(reference_scale)) {
    check_fixed_center_scale(norms, reference_scale, tol)
  } else if (common_radius && !has_common_scale(norms, tol)) {
    stop("Observations must lie on a common sphere centered at the origin.",
         call. = FALSE)
  }

  x <- x / norms
  if (keep_scale) attr(x, "input_scale") <- max(norms)
  x
}
jp_uniform_sphere <- function(n, ambient_dim) {
  z <- matrix(stats::rnorm(n * ambient_dim), nrow = n, ncol = ambient_dim)
  z / sqrt(rowSums(z^2))
}
jp_orthonormal_complement <- function(mu) {
  mu <- jp_normalize_unit_vector(mu, arg_name = "mu", min_length = 3L)
  q_complete <- qr.Q(qr(cbind(mu, diag(length(mu)))), complete = TRUE)
  q_complete[, -1L, drop = FALSE]
}

# Mathematical and numerical helpers: geometry.

s1_chordal_half_width <- function(t) {
  t <- pmin(pmax(t, 0), 2)
  2 * asin(t / 2)
}
s1_event_segments_chordal <- function(omega, t, tol = 1e-12) {
  if (t <= tol) {
    return(matrix(
      numeric(0), ncol = 2, dimnames = list(NULL, c("start", "end"))))
  }
  if (t >= 2 - tol) {
    return(matrix(c(0, 2 * pi), ncol = 2, byrow = TRUE,
                  dimnames = list(NULL, c("start", "end"))))
  }
  theta <- circle_angle_from_point(omega)
  delta <- s1_chordal_half_width(t)
  s1_interval_to_segments(theta - delta, theta + delta, tol = tol)
}

# Mathematical and numerical helpers: numerics.

wrap_angle_2pi <- function(theta) theta %% (2 * pi)
circle_angle_from_point <- function(omega) {
  wrap_angle_2pi(atan2(omega[2], omega[1]))
}
s1_interval_to_segments <- function(start, end, tol = 1e-12) {
  width <- end - start
  if (width <= tol) {
    return(matrix(
      numeric(0), ncol = 2, dimnames = list(NULL, c("start", "end"))))
  }
  if (width >= 2 * pi - tol) {
    return(matrix(c(0, 2 * pi), ncol = 2, byrow = TRUE,
                  dimnames = list(NULL, c("start", "end"))))
  }

  start_wrapped <- wrap_angle_2pi(start)
  end_wrapped <- wrap_angle_2pi(end)
  if (start_wrapped < end_wrapped) {
    return(matrix(c(start_wrapped, end_wrapped), ncol = 2, byrow = TRUE,
                  dimnames = list(NULL, c("start", "end"))))
  }

  rbind(
    c(0, end_wrapped),
    c(start_wrapped, 2 * pi)
  )
}
