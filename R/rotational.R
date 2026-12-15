# Compute Legendre coefficients by Gauss-Legendre quadrature, with one column per
# function.
legendre_coefficients <- function(h, l_max, quad_n) {
  quad <- gauss_legendre(quad_n)
  (2 * (0:l_max) + 1) / 2 * crossprod(cpp_legendre_matrix(quad$nodes, l_max),
                                      quad$weights * h(quad$nodes))
}
# log(1 + exp(x)), without overflow
softplus <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))
# Inverse of softplus
inverse_softplus <- function(x) x + log(-expm1(-x))
# log(exp(log_x) + exp(log_y)), without overflow
rotational_logsumexp2 <- function(log_x, log_y) {
  m <- pmax(log_x, log_y)
  out <- m + log(exp(log_x - m) + exp(log_y - m))
  infinite <- is.infinite(m)
  out[infinite] <- m[infinite]
  out
}
# Compute the conditional probability of belonging to the first mixture
# component, P(Z = 1 | X = x).
mixture_component_probability <- function(log_a, log_b) {
  exp(log_a - rotational_logsumexp2(log_a, log_b))
}
# Clamp x to [eps, 1 - eps]
rotational_clamp_unit_interval <- function(x, eps) {
  pmin(pmax(as.numeric(x), eps), 1 - eps)
}
# Parameter bounds used when fitting the rotational models.
s2_nu_eps <- 1e-6
s2_kappa_min <- 1e-8
s2_kappa_max <- 1e6
s2_weight_eps <- 0.01
s2_shape_upper <- 1e3
# Transform a mixture weight and beta shapes into unconstrained optimizer
# coordinates.
rotational_pack_weight_shapes <- function(weight, shapes) {
  c(qlogis(weight), log(shapes))
}
# Recover the model parameters from the optimizer coordinates, enforcing the
# parameter bounds.
rotational_unpack_weight_shapes <- function(par, shape_lower) {
  c(rotational_clamp_unit_interval(plogis(par[[1L]]), s2_weight_eps),
    pmin(pmax(exp(par[-1L]), shape_lower), s2_shape_upper))
}
# Warn when the final estimates of a mixture weight and beta shapes reach their
# computational bounds, which are not bounds of the parameter space.
warn_weight_shape_bounds <- function(values, names, shape_lower) {
  lower <- c(s2_weight_eps, rep(shape_lower, length(values) - 1L))
  upper <- c(1 - s2_weight_eps, rep(s2_shape_upper, length(values) - 1L))
  for (i in seq_along(values)) {
    side <- if (values[[i]] - lower[[i]] <= 1e-5) {
      "lower"
    } else if (upper[[i]] - values[[i]] <= 1e-5) {
      "upper"
    } else {
      next
    }
    warning(sprintf(paste(
      "The estimated parameter %s has reached the numerical %s bound of %g.",
      "The true maximum likelihood estimate may lie beyond this bound."),
      names[[i]], side, if (side == "lower") lower[[i]] else upper[[i]]),
      call. = FALSE)
  }
}
# Obtain initial beta shape estimates by the method of moments.
estimate_beta_shapes_moments <- function(m, v, lower, upper, precision_max) {
  v <- min(max(v, 1e-6), m * (1 - m) * (1 - 1e-6))
  precision <- min(max(m * (1 - m) / v - 1, 2 * lower), precision_max)
  list(alpha = min(max(m * precision, lower), upper),
       beta = min(max((1 - m) * precision, lower), upper))
}
# Scores of the log shapes of a Beta(alpha, beta) mixture component at y, given
# the probabilities prob of belonging to that component
beta_shape_scores <- function(y, prob, alpha, beta) {
  cbind(alpha * prob * (log(y) - digamma(alpha) + digamma(alpha + beta)),
        beta * prob * (log1p(-y) - digamma(beta) + digamma(alpha + beta)))
}
# Check the data of the rotational S^2 models (cardioid, small circle,
# uniform-beta mixture, and the spatial part of the time mixture) and return
# them as unit rows
normalize_s2_data <- function(data, control = list(), common_radius = TRUE) {
  data <- as_row_matrix(data)
  if (ncol(data) != 3L) {
    stop("data must be a non-empty S^2 sample with three columns.")
  }
  normalize_unit_matrix(data, "data", common_radius = common_radius)
}
# Scale x to unit length, or return e3 if its norm is (nearly) zero
rotational_unit_vector_fallback <- function(x) {
  norm_x <- sqrt(sum(x^2))
  if (!is.finite(norm_x) || norm_x <= 1e-12) c(0, 0, 1) else x / norm_x
}
# Construct points on S^2 from their axial coordinates and rotation angles
# around mu.
rotational_s2_points <- function(z, phi, mu) {
  basis <- orthonormal_complement(mu)
  tangent <- tcrossprod(cos(phi), basis[, 1L]) +
    tcrossprod(sin(phi), basis[, 2L])
  tcrossprod(z, mu) + tangent * sqrt(pmax(0, 1 - z^2))
}
# Build the model spec shared by the rotationally symmetric models on S^2.
make_rotational_spec <- function(name, distance_type, fit_theta, profile_rows,
                                 coefficients = NULL, ...) {
  # Add the Legendre coefficients to theta when the model uses them
  prepare <- function(theta, control) {
    if (!is.null(coefficients)) theta$coefficients <- coefficients(theta, control)
    theta
  }
  spec <- new_model_spec(
    name = paste(name, distance_type, sep = "_"),
    fit_theta = fit_theta,
    distance_matrix = function(data, omega, control = list()) {
      sphere_distance_matrix_normalized(data, omega, distance_type)
    },
    prepare_profile = prepare,
    # Evaluate the distance profile from the projected distribution, enforcing
    # monotonicity when using Legendre coefficients.
    profile_eval = function(omega, t, theta, control = list()) {
      t <- as.numeric(t)
      diameter <- sphere_diameter(distance_type)
      out <- numeric(length(t))
      out[t >= diameter] <- 1
      active <- which(t > 0 & t < diameter)
      if (!length(active)) return(out)
      x <- sphere_distance_to_dot_threshold(t[active], distance_type)
      out[active] <- drop(profile_rows(matrix(x, nrow = 1L),
                                       sum(as.numeric(omega) * theta$mu), theta))
      if (is.null(coefficients)) out else monotone_profile_clip(t, out, diameter)
    },
    normalize_data = normalize_s2_data,
    ...
  )
  if (!is.null(coefficients)) {
    # Evaluate the null profiles at all sample points from their dot products
    spec$sample_profile_matrix_eval <- function(data, distance_matrix, theta,
                                                control = list()) {
      dot_products <- pmin(pmax(data %*% t(data), -1), 1)
      out <- profile_rows(dot_products, as.numeric(data %*% theta$mu),
                          prepare(theta, control))
      for (i in seq_len(nrow(out))) {
        out[i, ] <- monotone_profile_clip(acos(dot_products[i, ]), out[i, ], pi)
      }
      out
    }
  }
  spec
}
# Compute the observed and auxiliary scores, including the scores of mu in
# tangent coordinates, for the fast multiplier bootstrap.
prep_rotational_fast <- function(data, theta_hat, control, axial_scores,
                                 sampler) {
  mu <- theta_hat$mu
  basis <- orthonormal_complement(mu)
  prep_fast_score_model(
    data, control,
    score_matrix_fn = function(sample) {
      scores <- axial_scores(pmin(pmax(as.numeric(sample %*% mu), -1), 1))
      cbind((sample %*% basis) * scores[, 1L], scores[, -1L])
    },
    sample_fn = function(n_aux) {
      normalize_s2_data(sampler(n_aux), common_radius = FALSE)
    }
  )
}

# Make a profile nondecreasing in the radius, equal to 0 at radius 0 and to 1
# from upper_bound on
monotone_profile_clip <- function(t_values, values, upper_bound) {
  order_idx <- order(t_values)
  sorted_values <- pmin(pmax(values[order_idx], 0), 1)
  sorted_values <- cummax(sorted_values)
  sorted_values[t_values[order_idx] <= 0] <- 0
  sorted_values[t_values[order_idx] >= upper_bound] <- 1
  out <- numeric(length(sorted_values))
  out[order_idx] <- sorted_values
  out
}
