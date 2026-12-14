# Compute the Legendre coefficients (2 ell + 1) / 2 int_{-1}^1 P_ell(z) h(z) dz,
# ell = 0, ..., l_max, by Gauss-Legendre quadrature. h may return a matrix with
# one column per function, giving one column of coefficients each.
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
# Posterior probability of the first of two mixture components, given the logs
# of their weighted densities, log_a and log_b
rotational_responsibility <- function(log_a, log_b) {
  exp(log_a - rotational_logsumexp2(log_a, log_b))
}
# Clamp x to [eps, 1 - eps]
rotational_clamp_unit_interval <- function(x, eps) {
  pmin(pmax(as.numeric(x), eps), 1 - eps)
}
# Margins of the open constraints of the small circle, the uniform-beta mixture
# and the time mixture: nu in (0, 1), kappa > 0, mixture weights in (0, 1)
# and positive beta shapes
s2_nu_eps <- 1e-6
s2_kappa_min <- 1e-8
s2_kappa_max <- 1e6
s2_weight_eps <- 0.01
s2_shape_upper <- 1e3
# Logistic transform of eta, clamped to [weight_eps, 1 - weight_eps]
rotational_bounded_weight <- function(eta, weight_eps) {
  pmin(pmax(plogis(eta), weight_eps), 1 - weight_eps)
}
# Map a mixture weight and positive shapes to unconstrained optimizer
# coordinates (logit and logs), and back with the weight in
# [s2_weight_eps, 1 - s2_weight_eps] and the shapes in
# [shape_lower, s2_shape_upper]
rotational_pack_weight_shapes <- function(weight, shapes) {
  c(qlogis(weight), log(shapes))
}
rotational_unpack_weight_shapes <- function(par, shape_lower) {
  c(rotational_bounded_weight(par[[1L]], s2_weight_eps),
    pmin(pmax(exp(par[-1L]), shape_lower), s2_shape_upper))
}
# Find the beta shapes that match the mean m and the variance v, clamping v to
# [1e-6, m (1 - m) (1 - 1e-6)], the precision to [2 lower, precision_max] and
# the shapes to [lower, upper]
beta_moment_match <- function(m, v, lower, upper, precision_max) {
  v <- min(max(v, 1e-6), m * (1 - m) * (1 - 1e-6))
  precision <- min(max(m * (1 - m) / v - 1, 2 * lower), precision_max)
  list(alpha = min(max(m * precision, lower), upper),
       beta = min(max((1 - m) * precision, lower), upper))
}
# Scores of the log shapes of a Beta(alpha, beta) mixture component at y, with
# responsibilities r
beta_shape_scores <- function(y, r, alpha, beta) {
  cbind(alpha * r * (log(y) - digamma(alpha) + digamma(alpha + beta)),
        beta * r * (log1p(-y) - digamma(beta) + digamma(alpha + beta)))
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
# Build points of S^2 from their coordinates z along the unit vector mu and
# their longitudes phi about it
rotational_s2_points <- function(z, phi, mu) {
  basis <- orthonormal_complement(mu)
  tangent <- tcrossprod(cos(phi), basis[, 1L]) +
    tcrossprod(sin(phi), basis[, 2L])
  tcrossprod(z, mu) + tangent * sqrt(pmax(0, 1 - z^2))
}
# Build the spec of a model on S^2 rotationally symmetric about theta$mu.
# profile_rows(x, r, theta) gives the profiles at the dot-product thresholds in
# the rows of x, for centers omega with omega'mu = r. With Legendre
# coefficients, the sample profiles are computed from the Gram matrix, since
# both distances decrease in x'y.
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
    # Profile at the radii t: 0 up to radius 0 and 1 from the diameter on. In
    # between, use profile_rows at the dot-product thresholds, clipped to be
    # monotone in the radius when it comes from Legendre coefficients.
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
# Compute the observed and auxiliary scores for the fast multiplier bootstrap of
# a model on S^2 rotationally symmetric about theta_hat$mu. axial_scores(z)
# gives, at z = mu'x, the derivative of the log density in z and the scores of
# the other parameters; mu has scores in the coordinates of its tangent basis.
# sampler(n) draws from the fitted model.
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
