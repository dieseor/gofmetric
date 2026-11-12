
fast_multiplier_sphere_chart <- function(mu) {
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = 3L)
  list(
    mu0 = mu,
    basis = jp_orthonormal_complement(mu),
    ambient_dim = length(mu)
  )
}


fast_multiplier_sphere_chart_map <- function(chart,
                                             a) {
  a <- as.numeric(a)
  if (length(a) != ncol(chart$basis)) {
    stop("Sphere chart coordinates have incompatible dimension.")
  }

  u <- chart$mu0 + drop(chart$basis %*% a)
  norm_u <- sqrt(sum(u^2))
  if (!is.finite(norm_u) || norm_u <= 0) {
    stop("The local spherical chart produced an invalid nonpositive norm.")
  }

  list(
    mu = u / norm_u,
    u = u,
    norm_u = norm_u
  )
}


fast_multiplier_sphere_chart_jacobian <- function(chart,
                                                  a) {
  mapped <- fast_multiplier_sphere_chart_map(chart, a)
  mu <- mapped$mu
  projector <- diag(length(mu)) - tcrossprod(mu)
  (projector %*% chart$basis) / mapped$norm_u
}


small_circle_gauss_legendre_cache <- new.env(parent = emptyenv())


check_dot_products <- function(dot_products, tolerance = 1e-10) {
  if (any(dot_products < -1 - tolerance) || any(dot_products > 1 + tolerance)) {
    bad_values <- dot_products[dot_products < -1 - tolerance | dot_products > 1 + tolerance]
    stop(paste0("Invalid dot products detected: range [", 
                round(min(bad_values), 10), ", ", round(max(bad_values), 10), 
                "]. Check that inputs are unit vectors."))
  }
  return(dot_products)
}


generate_canonical_lattice <- function(n, dim = 3) {
  if (dim == 3) {
    golden_ratio <- (1 + sqrt(5)) / 2
    i <- seq(0, n - 1)
    theta <- 2 * pi * i / golden_ratio
    phi <- acos(1 - 2 * (i + 0.5) / n)
    x <- cos(theta) * sin(phi)
    y <- sin(theta) * sin(phi)
    z <- cos(phi)
    mat <- cbind(x, y, z)
    return(mat)
  } else if (dim > 1) {
    mat <- matrix(rnorm(n * dim), nrow = n, ncol = dim)
    mat <- t(apply(mat, 1, function(v) v / sqrt(sum(v^2))))
    return(mat)
  } else {
    stop("Dimension must be >= 2")
  }
}


generate_circle_grid <- function(n_angles, theta0 = 0) {
  if (!is.numeric(n_angles) || length(n_angles) != 1 || n_angles < 2) {
    stop("`n_angles` must be a single integer >= 2.")
  }
  theta <- wrap_angle_2pi(theta0 + 2 * pi * (0:(n_angles - 1)) / n_angles)
  theta <- sort(theta)
  data.frame(
    theta = theta,
    x = cos(theta),
    y = sin(theta),
    label = sprintf("%.2f", theta),
    stringsAsFactors = FALSE
  )
}


circle_angles_from_matrix <- function(omega_grid) {
  omega_grid <- as.matrix(omega_grid)
  if (ncol(omega_grid) != 2) {
    stop("`omega_grid` must have exactly 2 columns for S^1 computations.")
  }
  apply(omega_grid, 1, circle_angle_from_point)
}


projection_profile_matrix_integral <- function(omega_grid,
                                               t_grid,
                                               mu,
                                               z_nodes,
                                               weighted_density,
                                               distance_type = c("geodesic", "chordal")) {
  distance_type <- match.arg(distance_type)
  omega_grid <- jp_normalize_unit_matrix(omega_grid, arg_name = "`omega_grid`", min_ncol = 3L)
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = ncol(omega_grid))
  t_grid <- as.numeric(t_grid)
  z_nodes <- as.numeric(z_nodes)
  weighted_density <- as.numeric(weighted_density)

  if (length(z_nodes) != length(weighted_density)) {
    stop("`z_nodes` and `weighted_density` must have the same length.")
  }

  n_omega <- nrow(omega_grid)
  upper_bound <- if (identical(distance_type, "geodesic")) pi else 2
  out <- matrix(0, nrow = n_omega, ncol = length(t_grid))

  if (length(t_grid) == 0L) {
    return(out)
  }

  active <- which(is.finite(t_grid) & t_grid > 0 & t_grid < upper_bound)
  out[, t_grid >= upper_bound] <- 1
  if (length(active) == 0L) {
    return(out)
  }

  thresholds <- sphere_distance_to_dot_threshold(t_grid[active], distance_type = distance_type)
  r_values <- as.numeric(omega_grid %*% mu)

  for (i in seq_len(n_omega)) {
    kernel <- small_circle_projection_kernel(
      c_thresholds = thresholds,
      z_nodes = z_nodes,
      r = r_values[[i]]
    )
    out[i, active] <- as.numeric(kernel %*% weighted_density)
  }

  pmin(pmax(out, 0), 1)
}


projection_sample_profile_matrix_integral <- function(X,
                                                      mu,
                                                      z_nodes,
                                                      weighted_density) {
  X <- jp_normalize_unit_matrix(X, arg_name = "`X`", min_ncol = 3L)
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = ncol(X))
  z_nodes <- as.numeric(z_nodes)
  weighted_density <- as.numeric(weighted_density)

  if (length(z_nodes) != length(weighted_density)) {
    stop("`z_nodes` and `weighted_density` must have the same length.")
  }

  dot_products <- pmin(pmax(X %*% t(X), -1), 1)
  r_values <- as.numeric(X %*% mu)
  out <- matrix(0, nrow = nrow(X), ncol = nrow(X))

  for (i in seq_len(nrow(X))) {
    kernel <- small_circle_projection_kernel(
      c_thresholds = dot_products[i, ],
      z_nodes = z_nodes,
      r = r_values[[i]]
    )
    out[i, ] <- as.numeric(kernel %*% weighted_density)
  }

  pmin(pmax(out, 0), 1)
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


jp_normalize_unit_matrix <- function(x, arg_name = "`x`", min_ncol = 3L) {
  if (is.vector(x)) {
    x <- matrix(as.numeric(x), nrow = 1L)
  } else {
    x <- as.matrix(x)
  }

  if (nrow(x) == 0L || ncol(x) < min_ncol) {
    stop(sprintf("%s must be a non-empty matrix with at least %d columns.", arg_name, min_ncol))
  }
  if (any(!is.finite(x))) {
    stop(sprintf("%s must be finite.", arg_name))
  }

  norms <- sqrt(rowSums(x^2))
  if (any(!is.finite(norms)) || any(norms <= 0)) {
    stop(sprintf("%s must contain rows with strictly positive norm.", arg_name))
  }

  x / norms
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


jp_normalize_probability_weights <- function(weights, n_expected) {
  weights <- as.numeric(weights)

  if (length(weights) != n_expected) {
    stop("`weights` has incompatible length.")
  }
  if (any(!is.finite(weights))) {
    stop("`weights` must be finite.")
  }
  if (any(weights < 0)) {
    stop("`weights` must be nonnegative.")
  }

  total_weight <- sum(weights)
  if (!is.finite(total_weight) || total_weight <= 0) {
    stop("`weights` must have strictly positive sum.")
  }

  weights / total_weight
}


small_circle_gauss_legendre <- function(n) {
  n <- as.integer(n)
  if (length(n) != 1L || !is.finite(n) || n < 2L) {
    stop("`n` must be an integer >= 2.")
  }

  key <- as.character(n)
  if (exists(key, envir = small_circle_gauss_legendre_cache, inherits = FALSE)) {
    return(get(key, envir = small_circle_gauss_legendre_cache, inherits = FALSE))
  }

  beta <- seq_len(n - 1L) / sqrt(4 * seq_len(n - 1L)^2 - 1)
  jacobi <- matrix(0, nrow = n, ncol = n)
  jacobi[cbind(seq_len(n - 1L), seq_len(n - 1L) + 1L)] <- beta
  jacobi[cbind(seq_len(n - 1L) + 1L, seq_len(n - 1L))] <- beta
  eig <- eigen(jacobi, symmetric = TRUE)
  order_idx <- order(eig$values)
  nodes <- eig$values[order_idx]
  weights <- 2 * (eig$vectors[1L, order_idx]^2)
  out <- list(nodes = nodes, weights = weights)
  assign(key, out, envir = small_circle_gauss_legendre_cache)
  out
}


small_circle_legendre_matrix <- function(x, l_max) {
  x <- pmin(pmax(as.numeric(x), -1), 1)
  l_max <- as.integer(l_max)
  if (length(l_max) != 1L || !is.finite(l_max) || l_max < 0L) {
    stop("`l_max` must be a nonnegative integer.")
  }

  if (identical(distance_profile_backend_current(), "cpp")) {
    return(distance_profile_cpp_call("cpp_dp_legendre_matrix", x, l_max))
  }

  out <- matrix(0, nrow = length(x), ncol = l_max + 1L)
  out[, 1L] <- 1
  if (l_max == 0L) {
    return(out)
  }

  out[, 2L] <- x
  if (l_max == 1L) {
    return(out)
  }

  for (ell in seq_len(l_max - 1L)) {
    out[, ell + 2L] <- ((2 * ell + 1) * x * out[, ell + 1L] - ell * out[, ell]) / (ell + 1)
  }
  out
}


small_circle_projection_kernel <- function(c_thresholds, z_nodes, r) {
  c_thresholds <- pmin(pmax(as.numeric(c_thresholds), -1), 1)
  z_nodes <- pmin(pmax(as.numeric(z_nodes), -1), 1)
  r <- pmin(pmax(as.numeric(r), -1), 1)
  one_minus_r2 <- pmax(0, 1 - r^2)
  a_values <- r * z_nodes
  b_values <- sqrt(one_minus_r2) * sqrt(pmax(0, 1 - z_nodes^2))
  kernel <- matrix(0, nrow = length(c_thresholds), ncol = length(z_nodes))

  for (j in seq_along(z_nodes)) {
    if (b_values[[j]] <= 1e-15) {
      kernel[, j] <- as.numeric(a_values[[j]] >= c_thresholds)
    } else {
      ratio <- (c_thresholds - a_values[[j]]) / b_values[[j]]
      kernel[, j] <- ifelse(
        ratio <= -1,
        1,
        ifelse(ratio >= 1, 0, acos(pmin(pmax(ratio, -1), 1)) / pi)
      )
    }
  }

  kernel
}


small_circle_monotone_clip <- function(t_values, values, upper_bound) {
  if (length(values) <= 1L) {
    return(pmin(pmax(values, 0), 1))
  }

  order_idx <- order(t_values)
  sorted_values <- pmin(pmax(values[order_idx], 0), 1)
  sorted_values <- cummax(sorted_values)
  sorted_values[t_values[order_idx] <= 0] <- 0
  sorted_values[t_values[order_idx] >= upper_bound] <- 1
  out <- numeric(length(sorted_values))
  out[order_idx] <- sorted_values
  out
}


rotational_logsumexp2 <- function(log_x, log_y) {
  m <- pmax(log_x, log_y)
  m + log(exp(log_x - m) + exp(log_y - m))
}


rotational_clamp_unit_interval <- function(x, eps = 1e-12) {
  pmin(pmax(as.numeric(x), eps), 1 - eps)
}


rotational_bounded_weight <- function(eta, weight_eps = 1e-6) {
  pmin(pmax(stats::plogis(eta), weight_eps), 1 - weight_eps)
}


rotational_positive_parameter <- function(log_value,
                                          lower = 1e-6,
                                          upper = 1e6) {
  pmin(pmax(exp(log_value), lower), upper)
}


rotational_gauss_legendre <- function(n) {
  small_circle_gauss_legendre(n)
}


rotational_legendre_matrix <- function(x, l_max) {
  small_circle_legendre_matrix(x, l_max)
}


rotational_projection_cdf_legendre <- function(x,
                                               r,
                                               coefficients,
                                               enforce_bounds = TRUE) {
  x <- pmin(pmax(as.numeric(x), -1), 1)
  r <- pmin(pmax(as.numeric(r), -1), 1)
  coefficients <- as.numeric(coefficients)
  l_max <- length(coefficients) - 1L

  if (length(r) != 1L || !is.finite(r)) {
    stop("`r` must be a finite scalar.")
  }

  out <- (x + 1) / 2
  if (l_max < 1L) {
    return(out)
  }

  p_r <- as.numeric(rotational_legendre_matrix(r, l_max = l_max))
  p_x <- rotational_legendre_matrix(x, l_max = l_max + 1L)
  basis_matrix <- matrix(0, nrow = length(x), ncol = l_max)
  for (ell in seq_len(l_max)) {
    basis_matrix[, ell] <- (p_x[, ell + 2L] - p_x[, ell]) / (2 * (2 * ell + 1))
  }

  out <- out + as.numeric(basis_matrix %*% (coefficients[-1L] * p_r[-1L]))
  if (isTRUE(enforce_bounds)) {
    out <- pmin(pmax(out, 0), 1)
  }
  out
}


rotational_projection_cdf_legendre_matrix <- function(x_matrix,
                                                      r,
                                                      coefficients,
                                                      enforce_bounds = TRUE) {
  x_matrix <- as.matrix(x_matrix)
  r <- pmin(pmax(as.numeric(r), -1), 1)
  coefficients <- as.numeric(coefficients)
  l_max <- length(coefficients) - 1L

  if (length(r) != nrow(x_matrix) || any(!is.finite(r))) {
    stop("`r` must be a finite vector of length nrow(`x_matrix`).")
  }

  x_matrix <- pmin(pmax(x_matrix, -1), 1)
  out <- (x_matrix + 1) / 2
  if (l_max < 1L) {
    return(out)
  }

  p_r <- rotational_legendre_matrix(r, l_max = l_max)
  p_x <- rotational_legendre_matrix(as.numeric(x_matrix), l_max = l_max + 1L)

  for (ell in seq_len(l_max)) {
    basis_ell <- matrix(
      (p_x[, ell + 2L] - p_x[, ell]) / (2 * (2 * ell + 1)),
      nrow = nrow(x_matrix),
      ncol = ncol(x_matrix)
    )
    out <- out + sweep(
      basis_ell,
      1L,
      coefficients[[ell + 1L]] * p_r[, ell + 1L],
      FUN = "*"
    )
  }

  if (isTRUE(enforce_bounds)) {
    out <- pmin(pmax(out, 0), 1)
  }
  out
}


rotational_profile_legendre <- function(t,
                                        omega,
                                        mu,
                                        coeffs,
                                        Lmax = length(coeffs) - 1L,
                                        distance_type = c("geodesic", "chordal")) {
  distance_type <- match.arg(distance_type)
  omega <- jp_normalize_unit_vector(omega, arg_name = "`omega`", min_length = 3L)
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = length(omega))
  coeffs <- as.numeric(coeffs)
  Lmax <- as.integer(Lmax)
  if (Lmax != length(coeffs) - 1L) {
    stop("`Lmax` must match `length(coeffs) - 1`.")
  }

  t <- as.numeric(t)
  upper_bound <- if (identical(distance_type, "geodesic")) pi else 2
  out <- numeric(length(t))
  out[t <= 0] <- 0
  out[t >= upper_bound] <- 1
  active <- which(is.finite(t) & t > 0 & t < upper_bound)
  if (length(active) == 0L) {
    return(out)
  }

  thresholds <- sphere_distance_to_dot_threshold(t[active], distance_type = distance_type)
  out[active] <- 1 - rotational_projection_cdf_legendre(
    x = thresholds,
    r = sum(omega * mu),
    coefficients = coeffs
  )
  small_circle_monotone_clip(t_values = t, values = out, upper_bound = upper_bound)
}


rotational_profile_matrix_legendre <- function(t_grid,
                                               omega_grid,
                                               mu,
                                               coeffs,
                                               Lmax = length(coeffs) - 1L,
                                               distance_type = c("geodesic", "chordal")) {
  distance_type <- match.arg(distance_type)
  omega_grid <- jp_normalize_unit_matrix(omega_grid, arg_name = "`omega_grid`", min_ncol = 3L)
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = ncol(omega_grid))
  coeffs <- as.numeric(coeffs)
  Lmax <- as.integer(Lmax)
  if (Lmax != length(coeffs) - 1L) {
    stop("`Lmax` must match `length(coeffs) - 1`.")
  }

  t_grid <- as.numeric(t_grid)
  n_omega <- nrow(omega_grid)
  upper_bound <- if (identical(distance_type, "geodesic")) pi else 2
  out <- matrix(0, nrow = n_omega, ncol = length(t_grid))

  if (length(t_grid) == 0L) {
    return(out)
  }

  active <- which(is.finite(t_grid) & t_grid > 0 & t_grid < upper_bound)
  out[, t_grid >= upper_bound] <- 1
  if (length(active) == 0L) {
    return(out)
  }

  thresholds <- sphere_distance_to_dot_threshold(t_grid[active], distance_type = distance_type)
  p_r <- rotational_legendre_matrix(as.numeric(omega_grid %*% mu), l_max = Lmax)
  if (Lmax == 0L) {
    out[, active] <- matrix((1 - thresholds) / 2, nrow = n_omega, ncol = length(active), byrow = TRUE)
    return(out)
  }

  p_x <- rotational_legendre_matrix(thresholds, l_max = Lmax + 1L)
  basis <- matrix(0, nrow = length(active), ncol = Lmax)
  for (ell in seq_len(Lmax)) {
    basis[, ell] <- (p_x[, ell] - p_x[, ell + 2L]) / (2 * (2 * ell + 1))
  }

  out[, active] <- matrix((1 - thresholds) / 2, nrow = n_omega, ncol = length(active), byrow = TRUE) +
    p_r[, -1L, drop = FALSE] %*% t(sweep(basis, 2L, coeffs[-1L], FUN = "*"))
  out <- pmin(pmax(out, 0), 1)

  for (i in seq_len(n_omega)) {
    out[i, ] <- small_circle_monotone_clip(
      t_values = t_grid,
      values = out[i, ],
      upper_bound = upper_bound
    )
  }
  out
}


rotational_distance_profile_integral <- function(omega,
                                                 t_values,
                                                 mu,
                                                 density_gz,
                                                 distance_type = c("geodesic", "chordal"),
                                                 quad_n = 1000L) {
  distance_type <- match.arg(distance_type)
  omega <- jp_normalize_unit_vector(omega, arg_name = "`omega`", min_length = 3L)
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = length(omega))
  if (!is.function(density_gz)) {
    stop("`density_gz` must be a function.")
  }

  t_values <- as.numeric(t_values)
  upper_bound <- if (identical(distance_type, "geodesic")) pi else 2
  out <- numeric(length(t_values))
  out[t_values <= 0] <- 0
  out[t_values >= upper_bound] <- 1
  active <- which(is.finite(t_values) & t_values > 0 & t_values < upper_bound)
  if (length(active) == 0L) {
    return(out)
  }

  quad <- rotational_gauss_legendre(as.integer(quad_n))
  density_z <- as.numeric(density_gz(quad$nodes))
  if (length(density_z) != length(quad$nodes) || any(!is.finite(density_z)) || any(density_z < 0)) {
    stop("`density_gz` must return finite nonnegative values of the same length as its input.")
  }

  thresholds <- sphere_distance_to_dot_threshold(t_values[active], distance_type = distance_type)
  kernel <- small_circle_projection_kernel(
    c_thresholds = thresholds,
    z_nodes = quad$nodes,
    r = sum(omega * mu)
  )
  out[active] <- as.numeric(kernel %*% (quad$weights * density_z))
  pmin(pmax(out, 0), 1)
}
