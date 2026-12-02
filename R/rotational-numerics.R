small_circle_gauss_legendre_cache <- new.env(parent = emptyenv())
rotational_gauss_hermite_cache <- new.env(parent = emptyenv())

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

  if (exists("distance_profile_backend_current", mode = "function") &&
      identical(distance_profile_backend_current(), "cpp")) {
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
  out <- m + log(exp(log_x - m) + exp(log_y - m))
  infinite <- is.infinite(m)
  out[infinite] <- m[infinite]
  out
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
rotational_weighted_mean <- function(x, weights) {
  sum(as.numeric(weights) * as.numeric(x))
}
rotational_weighted_variance <- function(x, weights, center = NULL) {
  x <- as.numeric(x)
  weights <- as.numeric(weights)
  if (is.null(center)) {
    center <- rotational_weighted_mean(x, weights)
  }
  sum(weights * (x - center)^2)
}
rotational_weighted_quantile <- function(x, weights, prob) {
  x <- as.numeric(x)
  weights <- as.numeric(weights)
  prob <- as.numeric(prob)

  if (length(prob) != 1L || !is.finite(prob) || prob < 0 || prob > 1) {
    stop("`prob` must be a finite scalar in [0, 1].")
  }

  ord <- order(x)
  x_sorted <- x[ord]
  w_sorted <- weights[ord]
  cum_weights <- cumsum(w_sorted)
  total <- cum_weights[[length(cum_weights)]]
  x_sorted[[which(cum_weights >= prob * total)[[1L]]]]
}
rotational_weighted_covariance_matrix <- function(x, weights) {
  x <- as.matrix(x)
  weights <- as.numeric(weights)
  center <- colSums(x * weights)
  centered <- sweep(x, 2L, center, FUN = "-")
  crossprod(sweep(centered, 1L, sqrt(weights), FUN = "*"))
}
rotational_unit_vector_fallback <- function(x,
                                            fallback = c(0, 0, 1),
                                            tol = 1e-12) {
  x <- as.numeric(x)
  norm_x <- sqrt(sum(x^2))
  if (!is.finite(norm_x) || norm_x <= tol) {
    fallback <- as.numeric(fallback)
    fallback / sqrt(sum(fallback^2))
  } else {
    x / norm_x
  }
}
rotational_unique_mu_candidates <- function(mu_candidates,
                                            tol = 1e-8) {
  out <- list()
  for (mu in mu_candidates) {
    mu_vec <- rotational_unit_vector_fallback(mu)
    keep <- TRUE
    if (length(out) > 0L) {
      for (existing in out) {
        if (max(abs(mu_vec - existing)) <= tol || max(abs(mu_vec + existing)) <= tol) {
          keep <- FALSE
          break
        }
      }
    }
    if (keep) {
      out[[length(out) + 1L]] <- mu_vec
    }
  }
  out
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
rotational_distance_profile_integral <- function(omega, t_values, mu, density_gz,
                                                 distance_type = c("geodesic", "chordal"),
                                                 quad_n = 1000L, backend = c("r", "cpp")) {
  call_profile_backend(
    .rotational_distance_profile_integral_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "rotational_distance_profile_integral"
  )
}
.rotational_distance_profile_integral_impl <- function(omega,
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
# Build a geodesic sample-profile matrix for a new rotationally symmetric law
# from its profile callback, without defining a full model specification.
rotational_sample_profile_matrix <- function(X,
                                             mu,
                                             profile_fun,
                                             ...) {
  X <- jp_normalize_unit_matrix(X, arg_name = "`X`", min_ncol = 3L)
  dot_products <- pmin(pmax(X %*% t(X), -1), 1)
  t(vapply(seq_len(nrow(X)), function(i) {
    as.numeric(profile_fun(
      omega = X[i, ],
      t_values = acos(dot_products[i, ]),
      mu = mu,
      ...
    ))
  }, numeric(nrow(X))))
}

beta_mixture2_gauss_jacobi <- function(n, alpha, beta) {
  n <- as.integer(n)
  alpha <- as.numeric(alpha)
  beta <- as.numeric(beta)
  if (length(n) != 1L || !is.finite(n) || n < 1L) {
    stop("`n` must be a strictly positive integer.")
  }
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= -1 ||
      length(beta) != 1L || !is.finite(beta) || beta <= -1) {
    stop("Gauss-Jacobi parameters must be finite and greater than -1.")
  }

  ab <- alpha + beta
  total_mass <- exp((ab + 1) * log(2) + lgamma(alpha + 1) +
    lgamma(beta + 1) - lgamma(ab + 2))

  diagonal <- numeric(n)
  diagonal[[1L]] <- (beta - alpha) / (ab + 2)
  if (n > 1L) {
    k_diag <- seq_len(n - 1L)
    diagonal[-1L] <- (beta^2 - alpha^2) /
      ((2 * k_diag + ab) * (2 * k_diag + ab + 2))

    k_off <- seq_len(n - 1L)
    numerator <- 4 * k_off * (k_off + alpha) * (k_off + beta) * (k_off + ab)
    denominator <- (2 * k_off + ab)^2 * ((2 * k_off + ab)^2 - 1)
    if (denominator[[1L]] == 0) {
      # At k = 1, cancel the factor (1 + ab) when the denominator vanishes.
      numerator[[1L]] <- 4 * (1 + alpha) * (1 + beta)
      denominator[[1L]] <- (2 + ab)^2 * (3 + ab)
    }
    offdiag <- sqrt(numerator / denominator)
  } else {
    offdiag <- numeric(0L)
  }

  jacobi_matrix <- matrix(0, nrow = n, ncol = n)
  diag(jacobi_matrix) <- diagonal
  if (n > 1L) {
    jacobi_matrix[cbind(seq_len(n - 1L), seq_len(n - 1L) + 1L)] <- offdiag
    jacobi_matrix[cbind(seq_len(n - 1L) + 1L, seq_len(n - 1L))] <- offdiag
  }

  eig <- eigen(jacobi_matrix, symmetric = TRUE)
  order_idx <- order(eig$values)
  nodes <- eig$values[order_idx]
  weights <- total_mass * eig$vectors[1L, order_idx]^2

  list(nodes = nodes, weights = weights, total_mass = total_mass)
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
