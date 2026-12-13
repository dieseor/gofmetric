# Legendre coefficients (2 ell + 1) / 2 int_{-1}^1 P_ell(z) h(z) dz, ell = 0,
# ..., l_max, by the quad_n-point Gauss-Legendre rule. h(z) is a vector, or a
# matrix with one column per function and one coefficient column each.
legendre_coefficients <- function(h, l_max, quad_n) {
  quad <- gauss_legendre(quad_n)
  (2 * (0:l_max) + 1) / 2 * crossprod(cpp_dp_legendre_matrix(quad$nodes, l_max),
                                      quad$weights * h(quad$nodes))
}
softplus <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))
inverse_softplus <- function(x) x + log(-expm1(-x))
rotational_logsumexp2 <- function(log_x, log_y) {
  m <- pmax(log_x, log_y)
  out <- m + log(exp(log_x - m) + exp(log_y - m))
  infinite <- is.infinite(m)
  out[infinite] <- m[infinite]
  out
}
# Posterior probability of the first of two mixture components, with log
# terms log_a and log_b
rotational_responsibility <- function(log_a, log_b) {
  exp(log_a - rotational_logsumexp2(log_a, log_b))
}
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
rotational_bounded_weight <- function(eta, weight_eps) {
  pmin(pmax(plogis(eta), weight_eps), 1 - weight_eps)
}
# Optimizer coordinates of a mixture weight and positive shapes, the logit and
# the logs, and back with the weight in [s2_weight_eps, 1 - s2_weight_eps] and
# the shapes in [shape_lower, s2_shape_upper]
rotational_pack_weight_shapes <- function(weight, shapes) {
  c(qlogis(weight), log(shapes))
}
rotational_unpack_weight_shapes <- function(par, shape_lower) {
  c(rotational_bounded_weight(par[[1L]], s2_weight_eps),
    pmin(pmax(exp(par[-1L]), shape_lower), s2_shape_upper))
}
# Beta shapes matching the mean m and the variance v, with v clamped to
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
# Data of the rotational S^2 models (cardioid, small circle, uniform-beta
# mixture, and the spatial part of the time mixture) as unit rows
normalize_s2_data <- function(data, control = list(), common_radius = TRUE) {
  if (ncol(rbind(data)) != 3L) {
    stop("data must be a non-empty S^2 sample with three columns.")
  }
  jp_normalize_unit_matrix(data, "data", common_radius = common_radius)
}
rotational_unit_vector_fallback <- function(x) {
  norm_x <- sqrt(sum(x^2))
  if (!is.finite(norm_x) || norm_x <= 1e-12) c(0, 0, 1) else x / norm_x
}
# Points of S^2 with coordinates z along the unit vector mu and longitudes phi
# about it
rotational_s2_points <- function(z, phi, mu) {
  basis <- jp_orthonormal_complement(mu)
  tangent <- tcrossprod(cos(phi), basis[, 1L]) +
    tcrossprod(sin(phi), basis[, 2L])
  tcrossprod(z, mu) + tangent * sqrt(pmax(0, 1 - z^2))
}
# Spec of a model on S^2 rotationally symmetric about theta$mu.
# profile_rows(x, r, theta, control) gives its profiles at the dot-product
# thresholds in the rows of x, for centers omega with omega'mu = r. With gram =
# TRUE the sample profiles come from the Gram matrix: both distances decrease
# in x'y.
make_rotational_spec <- function(name, distance_type, fit_theta, profile_rows,
                                 gram = TRUE, monotone = TRUE, ...) {
  spec <- new_model_spec(
    name = paste(name, distance_type, sep = "_"),
    fit_theta = fit_theta,
    distance_matrix = function(data, omega, control = list()) {
      sphere_distance_matrix_normalized(data, omega, distance_type)
    },
    profile_eval = function(omega, t, theta, control = list()) {
      r <- sum(as.numeric(omega) * theta$mu)
      sphere_rotational_profile(t, distance_type, function(t, x) {
        drop(profile_rows(matrix(x, nrow = 1L), r, theta, control))
      }, monotone = monotone)
    },
    normalize_data = normalize_s2_data,
    ...
  )
  if (gram) {
    spec$sample_profile_matrix_eval <- function(data, distance_matrix, theta,
                                                control = list()) {
      dot_products <- pmin(pmax(data %*% t(data), -1), 1)
      sphere_sample_profile_clip(profile_rows(
        dot_products, as.numeric(data %*% theta$mu), theta, control
      ), dot_products)
    }
  }
  spec
}
# Score Monte Carlo preparation of a model on S^2 rotationally symmetric about
# theta_hat$mu. axial_scores(z) gives, at z = mu'x, the derivative of the log
# density in z and the scores of the other parameters; mu has scores in the
# coordinates of its tangent basis. sampler(n) draws from the fitted model.
prep_rotational_fast <- function(data, theta_hat, control, axial_scores,
                                 sampler) {
  mu <- theta_hat$mu
  basis <- jp_orthonormal_complement(mu)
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

# Profile on S^2 at the radii t_values: 0 up to 0 and 1 from the diameter on.
# In between it is value(t, x) at the radii t and their dot-product thresholds
# x, made monotone in t.
sphere_rotational_profile <- function(t_values, distance_type, value,
                                      monotone = TRUE) {
  t_values <- as.numeric(t_values)
  upper_bound <- if (identical(distance_type, "geodesic")) pi else 2
  out <- numeric(length(t_values))
  out[t_values >= upper_bound] <- 1
  active <- which(t_values > 0 & t_values < upper_bound)
  if (length(active) == 0L) {
    return(out)
  }

  t <- t_values[active]
  out[active] <- value(t, sphere_distance_to_dot_threshold(
    t, distance_type = distance_type))
  if (monotone) small_circle_monotone_clip(t_values, out, upper_bound) else out
}
# Sample profile matrix from its rows at the Gram matrix dot_products, made
# monotone in the geodesic distances of each row
sphere_sample_profile_clip <- function(out, dot_products) {
  out <- pmin(pmax(out, 0), 1)
  for (i in seq_len(nrow(out))) {
    out[i, ] <- small_circle_monotone_clip(t_values = acos(dot_products[i, ]),
                                           values = out[i, ], upper_bound = pi)
  }
  out
}

small_circle_monotone_clip <- function(t_values, values, upper_bound) {
  order_idx <- order(t_values)
  sorted_values <- pmin(pmax(values[order_idx], 0), 1)
  sorted_values <- cummax(sorted_values)
  sorted_values[t_values[order_idx] <= 0] <- 0
  sorted_values[t_values[order_idx] >= upper_bound] <- 1
  out <- numeric(length(sorted_values))
  out[order_idx] <- sorted_values
  out
}
