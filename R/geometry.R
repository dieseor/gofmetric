sphere_chart <- function(mu) {
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = 3L)
  list(
    mu0 = mu,
    basis = jp_orthonormal_complement(mu),
    ambient_dim = length(mu)
  )
}
sphere_chart_map <- function(chart, a) {
  a <- as.numeric(a)
  if (length(a) != ncol(chart$basis)) {
    stop("Sphere chart coordinates have incompatible dimension.")
  }

  u <- chart$mu0 + drop(chart$basis %*% a)
  norm_u <- sqrt(sum(u^2))
  if (!is.finite(norm_u) || norm_u <= 0) {
    stop("The local spherical chart produced an invalid nonpositive norm.")
  }

  list(mu = u / norm_u, u = u, norm_u = norm_u)
}
sphere_chart_jacobian <- function(chart, a) {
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

normalize_hvmf_h2_data <- function(data, tol = 1e-10) {
  normalize_hvmf_hq_data(data, q = 2L, tol = tol)
}
normalize_hvmf_hq_data <- function(data, q = NULL, tol = 1e-10,
                                   for_distance = FALSE, common_scale = FALSE,
                                   reference_scale = NULL, keep_scale = FALSE) {
  if (is.vector(data)) {
    data <- matrix(data, nrow = 1L)
  } else {
    data <- as.matrix(data)
  }

  if (nrow(data) == 0L || ncol(data) < 3L) {
    stop("`data` must be a non-empty n x (q + 1) matrix with q >= 2.")
  }

  inferred_q <- ncol(data) - 1L
  if (is.null(q)) {
    q <- inferred_q
  } else {
    q_numeric <- as.numeric(q)
    if (length(q_numeric) != 1L || !is.finite(q_numeric) ||
        q_numeric < 2 || q_numeric != floor(q_numeric)) {
      stop("`q` must be an integer greater than or equal to 2.")
    }
    q <- as.integer(q_numeric)
    if (inferred_q != q) {
      stop("`data` must have exactly q + 1 columns.")
    }
  }

  if (!is.numeric(data) || is.complex(data) || any(!is.finite(data))) {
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
  unit <- all(abs(squared_radii - 1) <= tol)
  if (!is.null(reference_scale)) {
    check_fixed_center_scale(squared_radii, reference_scale, tol)
  } else if (common_scale && !unit && !has_common_scale(squared_radii, tol)) {
    stop("HvMF observations must lie on a common hyperboloid.", call. = FALSE)
  } else if (!common_scale && !unit) {
    if (for_distance) {
      stop("HvMF distance calculation requires rows to satisfy <x, x>_M = -1 ",
           "within tolerance ", format(tol, scientific = TRUE), ".",
           call. = FALSE)
    }
    stop("HvMF data rows must satisfy <x, x>_M = -1 up to tolerance.")
  }

  if (!unit) data <- data / sqrt(squared_radii)
  if (keep_scale) attr(data, "input_scale") <- max(squared_radii)
  data
}
hvmf_minkowski_inner_product <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (length(x) < 3L || length(x) != length(y) ||
      any(!is.finite(x)) || any(!is.finite(y))) {
    stop("`x` and `y` must be finite vectors of the same length q + 1, with ",
         "q >= 2.")
  }
  -x[[1L]] * y[[1L]] + sum(x[-1L] * y[-1L])
}
hvmf_distance_matrix_hq <- function(omega_grid, data, tol = 1e-12) {
  omega_matrix <- normalize_hvmf_hq_data(omega_grid, tol = tol,
                                         for_distance = TRUE)
  data_matrix <- normalize_hvmf_hq_data(data, q = ncol(omega_matrix) - 1L,
                                       tol = tol, for_distance = TRUE)
  hvmf_distance_matrix_normalized(omega_matrix, data_matrix)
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
  if (isTRUE(input_is_matrix)) {
    matrix(threshold, nrow = t_dims[[1L]], ncol = t_dims[[2L]])
  } else {
    threshold
  }
}
jp_normalize_unit_vector <- function(x, arg_name = "`x`", min_length = 3L) {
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
  x, arg_name = "`x`", min_ncol = 3L, common_radius = FALSE,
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
  if (!is.numeric(x) || is.complex(x) || any(!is.finite(x))) {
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
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = 3L)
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

wrap_angle_2pi <- function(theta) {
  wrapped <- theta %% (2 * pi)
  wrapped[wrapped < 0] <- wrapped[wrapped < 0] + 2 * pi
  wrapped
}
circle_angle_from_point <- function(omega, tol = 1e-8) {
  omega <- as.numeric(omega)
  if (length(omega) != 2) {
    stop("`omega` must have length 2 for S^1 computations.")
  }
  omega_norm <- sqrt(sum(omega^2))
  if (abs(omega_norm - 1) > tol) {
    stop("`omega` must have unit norm for S^1 computations.")
  }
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

  rbind(c(0, end_wrapped), c(start_wrapped, 2 * pi))
}

# The installed package provides the native distance kernel independently of
# the model's profile and multiplier backends. Sourced R code works on its own.
euclidean_distance_matrix <- function(x, centers) {
  if (isNamespace(environment(euclidean_distance_matrix))) {
    return(cpp_euclidean_distance_matrix(x, centers))
  }
  euclidean_distance_matrix_r(x, centers)
}

euclidean_distance_matrix_r <- function(x, centers) {
  d <- ncol(x)
  if (ncol(centers) != d) {
    stop("`data` and `omega` have incompatible ambient dimensions.")
  }
  result <- matrix(0, nrow(x), nrow(centers))
  for (first in seq.int(1L, nrow(centers), by = 32L)) {
    cols <- seq.int(first, min(first + 31, nrow(centers)))
    squares <- matrix(0, nrow(x), length(cols))
    for (k in seq_len(d)) {
      delta <- outer(x[, k], centers[cols, k], "-")
      squares <- squares + delta * delta
    }
    # Recompute only norms whose sum of squares could overflow or lose
    # relative accuracy to underflow. An overflowing difference is genuine.
    rare <- which(!is.finite(squares) | squares <= d * .Machine$double.xmin,
                  arr.ind = TRUE)
    norms <- sqrt(squares)
    for (pair in seq_len(nrow(rare))) {
      i <- rare[pair, 1L]
      j <- rare[pair, 2L]
      delta <- x[i, ] - centers[cols[j], ]
      scale <- max(abs(delta))
      norms[i, j] <- if (scale == 0 || is.infinite(scale)) scale else
        scale * sqrt(sum((delta / scale)^2))
    }
    result[, cols] <- norms
  }
  result
}
