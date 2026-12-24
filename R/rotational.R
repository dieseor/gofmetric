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
# Probability that the projection omega'X exceeds each threshold in x
legendre_profile_rows <- function(x, r, theta) {
  1 - cpp_legendre_projection_cdf(x, r, theta$coefficients)
}
# Build the model spec shared by the rotationally symmetric models on S^2.
make_rotational_spec <- function(name, distance_type, fit_theta, coefficients,
                                 profile_rows = legendre_profile_rows, ...) {
  diameter <- sphere_diameter(distance_type)
  name <- paste(name, distance_type, sep = "_")
  # Evaluate the distance profile from the projected distribution, with the
  # Legendre coefficients of the density of mu'X
  profile <- function(theta, control = list()) {
    theta$coefficients <- coefficients(theta, control)
    function(omega, t) {
      # Exact profile values at the extreme distances
      out <- as.numeric(t >= diameter)
      active <- t > 0 & t < diameter
      if (!any(active)) return(out)
      x <- sphere_distance_to_dot_threshold(t[active], distance_type)
      out[active] <- profile_rows(matrix(x, nrow = 1L), sum(omega * theta$mu),
                                  theta)
      out
    }
  }
  list(
    name = name,
    fit_theta = fit_theta,
    distance = function(data, omega) {
      sphere_distance(data, omega, distance_type)
    },
    profile = profile,
    # Profiles of several parameters at once. They share the integrals of the
    # Legendre polynomials up to each threshold: (2 l + 1) P_l is the derivative
    # of P_{l + 1} - P_{l - 1}
    profiles = function(thetas, control = list()) {
      mu <- vapply(thetas, `[[`, numeric(3L), "mu")
      coefs <- do.call(cbind, prepare_refits(thetas, coefficients, name, control))
      coefs <- coefs[-1L, , drop = FALSE]
      l <- seq_len(nrow(coefs))
      function(omega, t, rows = seq_along(thetas)) {
        r <- drop(omega %*% mu[, rows, drop = FALSE])
        x <- sphere_distance_to_dot_threshold(pmin(t, diameter), distance_type)
        P <- cpp_legendre_matrix(x, length(l) + 1L)
        at_mu <- t(cpp_legendre_matrix(r, length(l))[, -1L, drop = FALSE])
        weights <- coefs[, rows, drop = FALSE] * at_mu / (4 * l + 2)
        cdf <- (x + 1) / 2 + (P[, l + 2L] - P[, l]) %*% weights
        out <- 1 - pmin(pmax(cdf, 0), 1)
        # Close to a pole, the model may use the exact profile at that pole
        for (k in which(abs(r) >= 1 - 1e-12)) {
          out[, k] <- profile(thetas[[rows[k]]], control)(omega, t)
        }
        out
      }
    },
    normalize_data = normalize_s2_data,
    ...
  )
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

