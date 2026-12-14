# Check vMF data and scale their rows to unit length
normalize_vmf_data <- function(data, control = list(), common_radius = TRUE) {
  normalize_unit_matrix(data, "vMF data", min_ncol = 2L,
                           common_radius = common_radius)
}
# First canonical unit vector, the direction used when none is defined
default_unit_vector <- function(dim) c(1, numeric(dim - 1L))
# Check a vMF parameter, given as xi = kappa mu or as list(mu, kappa), and
# return both forms
normalize_vmf_theta <- function(theta, ambient_dim = NULL) {
  if (is.numeric(theta) && !is.list(theta)) {
    xi <- as.numeric(theta)
    if (length(xi) < 2L) {
      stop("vMF xi must have length at least 2.")
    }
    if (any(!is.finite(xi))) {
      stop("vMF xi must be finite.")
    }

    kappa <- sqrt(sum(xi^2))
    if (!is.finite(kappa) || (kappa == 0 && any(xi != 0))) {
      stop("vMF xi has an unrepresentable norm.")
    }
    mu <- if (kappa > 0) {
      xi / kappa
    } else {
      default_unit_vector(length(xi))
    }
  } else {
    if (!is.list(theta)) {
      stop("vMF theta must be either a xi vector or a list containing mu and ",
           "kappa.")
    }

    if ("xi" %in% names(theta)) stop("Supply xi as a numeric vector.")
    mu <- as.numeric(theta[["mu"]])
    kappa <- as.numeric(theta[["kappa"]])

    if (length(mu) < 2L || any(!is.finite(mu))) {
      stop("vMF theta requires a finite vector mu of length at least 2.")
    }
    if (length(kappa) != 1L || !is.finite(kappa) || kappa < 0) {
      stop("vMF theta requires a nonnegative finite scalar kappa.")
    }

    mu_norm <- sqrt(sum(mu^2))
    if (!is.finite(mu_norm) || mu_norm <= 0) {
      stop("vMF theta requires mu with strictly positive norm.")
    }

    mu <- mu / mu_norm
    xi <- if (kappa > 0) kappa * mu else rep(0, length(mu))
  }

  if (!is.null(ambient_dim) && length(mu) != ambient_dim) {
    stop("vMF theta has incompatible dimension.")
  }

  list(
    xi = xi,
    mu = mu,
    kappa = kappa,
    q = length(mu) - 1L
  )
}
# Concentration MLE of the vMF law: the solution of A_q(kappa) = r_bar
solve_vmf_kappa_from_rbar <- function(r_bar, q) {
  if (r_bar <= 1e-10) return(0)
  if (r_bar >= 1) stop("No finite vMF concentration MLE.")
  objective <- function(kappa) A_q(kappa, q) - r_bar
  upper <- 1
  repeat {
    value <- objective(upper)
    if (is.finite(value) && value >= 0) break
    if (!is.finite(value) || upper >= 1e6) {
      stop("Could not bracket the vMF concentration MLE.")
    }
    upper <- min(2 * upper, 1e6)
  }
  uniroot(objective, interval = c(0, upper), tol = 1e-10)$root
}
# Return the specified vMF parameter (simple null) or fit it by weighted maximum
# likelihood
fit_vmf_theta <- function(data, weights = NULL, null,
                          control = list()) {
  if (null$type == "simple") {
    return(normalize_vmf_theta(
      null$theta,
      ambient_dim = ncol(data)
    ))
  }

  if (is.null(weights)) {
    xi_hat <- as.vector(movMF::movMF(data, k = 1)$theta[1, ])
    return(normalize_vmf_theta(xi_hat, ambient_dim = ncol(data)))
  }

  # movMF has no observation weights, so solve the weighted MLE equation.
  prob_weights <- normalize_probability_weights(weights)
  resultant <- colSums(data * prob_weights)
  r_bar <- sqrt(sum(resultant^2))

  if (r_bar <= 1e-12) {
    mu_hat <- default_unit_vector(ncol(data))
    kappa_hat <- 0
  } else {
    mu_hat <- resultant / r_bar
    kappa_hat <- solve_vmf_kappa_from_rbar(r_bar, q = ncol(data) - 1L)
  }

  normalize_vmf_theta(
    list(mu = mu_hat, kappa = kappa_hat),
    ambient_dim = ncol(data)
  )
}
# Prepare the fast bootstrap of the vMF model, with analytic scores, information
# and profile derivatives
prep_vmf_fast <- function(data, theta_hat, control, distance_type) {
  q <- theta_hat$q
  # Positive information matrix; the paper's V (expected score Jacobian) is
  # -Vhat
  Vhat <- vmf_information(theta_hat$xi, q)
  grid_size <- as.integer(control$derivative_grid_size %||% 4097L)
  list(
    S_obs = vmf_canonical_score_matrix(data, theta_hat$xi, q), Vhat = Vhat,
    vhat_method = "analytic_fisher_information",
    derivative = function(i, thresholds) {
      vmf_profile_and_deriv_xi(
        omega = data[i, ],
        xi = theta_hat$xi,
        t_values = thresholds,
        distance_type = distance_type,
        grid_size = grid_size
      )$derivative
    }
  )
}
# Build the model spec of the von Mises-Fisher model
make_vmf_spec <- function(distance_type = "chordal") {
  new_model_spec(
    name = sprintf("vmf_%s", distance_type),
    fit_theta = fit_vmf_theta,
    distance_matrix = function(data, omega, control = list()) {
      sphere_distance_matrix_normalized(data, omega, distance_type)
    },
    prepare_profile = function(theta, control) {
      if (theta$q == 1L) theta$cdf <- build_vmf_s1_cdf(theta$mu, theta$kappa)
      theta
    },
    profile_eval = function(omega, t, theta, control = list()) {
      profile_vmf(
        omega = omega,
        mu = theta$mu,
        kappa = theta$kappa,
        t_values = t, cdf_object = theta$cdf,
        distance_type = distance_type
      )
    },
    normalize_data = normalize_vmf_data,
    fast_multiplier_prepare = function(...) {
      prep_vmf_fast(..., distance_type = distance_type)
    }
  )
}

# Mean resultant length of the vMF law on S^q, I_{(q+1)/2}(kappa) /
# I_{(q-1)/2}(kappa)
A_q <- function(kappa, q) {
  ratio <- besselI(kappa, nu = (q + 1) / 2, expon.scaled = TRUE) /
    besselI(kappa, nu = (q - 1) / 2, expon.scaled = TRUE)
  ratio[kappa == 0] <- 0
  ratio
}
# Derivative of A_q in kappa
A_q_prime <- function(kappa, q) {
  nu1 <- (q + 1) / 2
  nu2 <- (q - 1) / 2
  nu3 <- (q - 3) / 2
  I_nu1 <- besselI(kappa, nu = nu1, expon.scaled = TRUE)
  I_nu2 <- besselI(kappa, nu = nu2, expon.scaled = TRUE)
  I_nu3 <- besselI(kappa, nu = nu3, expon.scaled = TRUE)
  I_nu1_prime <- I_nu2 - (nu1 / kappa) * I_nu1
  I_nu2_prime <- I_nu3 - (nu2 / kappa) * I_nu2
  numerator <- I_nu1_prime * I_nu2 - I_nu1 * I_nu2_prime
  denominator <- I_nu2^2
  return(numerator / denominator)
}
# Scores of xi at the rows of x
vmf_canonical_score_matrix <- function(x, xi, q) {
  kappa <- norm(xi, type = "2")
  if (kappa == 0) return(x)
  mu <- xi / kappa
  A_q_val <- A_q(kappa, q)
  return(x - rep(A_q_val * mu, each = nrow(x)))
}
# Fisher information of xi: minus the Jacobian of the mean score
vmf_information <- function(xi, q) {
  kappa <- norm(xi, type = "2")
  if (kappa == 0) {
    return(diag(q + 1L) / (q + 1L))
  }
  mu <- xi / kappa
  mu_outer <- outer(mu, mu)
  A_q_prime(kappa, q) * mu_outer +
    (A_q(kappa, q) / kappa) * (diag(q + 1) - mu_outer)
}

# Check the fixed vMF concentration kappa
vmf_fixed_kappa_validate <- function(kappa) {
  if (!is_finite_numeric_scalar(kappa) || kappa <= 0) {
    stop("The fixed vMF concentration kappa must be a strictly positive ",
         "finite scalar.", call. = FALSE)
  }
  as.numeric(kappa)
}
# Orthonormal basis of the tangent space at mu
vmf_fixed_kappa_tangent_basis <- function(mu) {
  mu <- mu / sqrt(sum(mu^2))
  ambient_dim <- length(mu)
  anchor <- which.max(abs(mu))
  canonical <- diag(ambient_dim)[, -anchor, drop = FALSE]
  projected <- canonical - tcrossprod(mu, drop(crossprod(mu, canonical)))
  qr.Q(qr(projected, tol = 1e-12), complete = FALSE)
}
# Return the specified parameter (simple null) or the weighted MLE of mu with
# kappa fixed (composite null); kappa was validated by gof_test()
fit_vmf_fixed_kappa_theta <- function(data, weights = NULL, null,
                                      control = list(), kappa) {
  if (null$type == "simple") {
    theta <- if (is.list(null$theta)) null$theta else list(mu = null$theta)
    if ("xi" %in% names(theta)) stop("Supply mu for fixed-kappa vMF.")
    if (!is.null(theta[["kappa"]]) &&
        abs(vmf_fixed_kappa_validate(theta[["kappa"]]) - kappa) >
          1e-12 * max(1, kappa)) {
      stop("theta$kappa is inconsistent with the fixed concentration ",
           "argument kappa.", call. = FALSE)
    }
    return(normalize_vmf_theta(list(mu = theta[["mu"]], kappa = kappa),
                               ncol(data)))
  }
  resultant <- colSums(data * probability_weights(weights, nrow(data)))
  if (sqrt(sum(resultant^2)) <= 1e-12) {
    stop("Fixed-kappa vMF MLE has a zero resultant direction.", call. = FALSE)
  }
  normalize_vmf_theta(list(mu = resultant, kappa = kappa), ncol(data))
}
# Prepare the fast bootstrap with scores, information and profile derivatives in
# the tangent coordinates v at mu, where xi = kappa mu(v) has Jacobian P = kappa
# B. The scores and the information use the fixed kappa itself: recomputing it
# from xi, as the vMF preparation does, drifts and can overflow besselI for
# kappa near 1e5.
prep_vmf_fixed_kappa_fast <- function(data, theta_hat, control,
                                      distance_type) {
  B <- vmf_fixed_kappa_tangent_basis(theta_hat$mu)
  P <- theta_hat$kappa * B
  information <- theta_hat$kappa * A_q(theta_hat$kappa, theta_hat$q)
  grid_size <- as.integer(control$derivative_grid_size %||% 4097L)
  list(
    S_obs = theta_hat$kappa * data %*% B,
    Vhat = diag(information, theta_hat$q),
    vhat_method = "analytic_fixed_kappa_fisher_information",
    derivative = function(i, thresholds) {
      vmf_profile_and_deriv_xi(
        omega = data[i, ],
        xi = theta_hat$xi,
        t_values = thresholds,
        distance_type = distance_type,
        grid_size = grid_size
      )$derivative %*% P
    }
  )
}
# Build the model spec of the vMF model with known kappa
make_vmf_fixed_kappa_spec <- function(kappa, distance_type = "chordal") {
  modifyList(make_vmf_spec(distance_type), list(
    name = sprintf("vmf_fixed_kappa_%s", distance_type),
    fit_theta = function(...) fit_vmf_fixed_kappa_theta(..., kappa = kappa),
    fast_multiplier_prepare = function(...) {
      prep_vmf_fixed_kappa_fast(..., distance_type = distance_type)
    }
  ))
}
# Quantities of the projected density at omega: a = xi'omega,
# b = sqrt(kappa^2 - a^2) and the normalizing constant
vmf_projected_density_canonical_state <- function(xi, omega) {
  xi <- as.numeric(xi)
  omega <- as.numeric(omega)
  q <- length(xi) - 1L
  omega <- omega / sqrt(sum(omega^2))

  kappa <- sqrt(sum(xi^2))
  a <- sum(xi * omega)
  b_sq <- profile_deriv_nonnegative_square(
    kappa^2 - a^2,
    scale = max(kappa^2, a^2),
    label = "vMF b^2"
  )

  list(
    a = a,
    b = sqrt(b_sq),
    omega = omega,
    kappa = kappa,
    q = q,
    log_normalizing_constant = rotasym::c_vMF(q + 1L, kappa, log = TRUE)
  )
}
# Density of the projection s = <X, omega>, also returning u = b sqrt(1 - s^2)
# and 1 - s^2 for the profile derivative
vmf_projected_density_canonical <- function(s, state) {
  q <- state$q
  one_minus_s2 <- pmax(0, 1 - s^2)
  u <- state$b * sqrt(one_minus_s2)
  power_term <- if (q == 2L) 0 else ((q - 2) / 2) * log(one_minus_s2)
  log_density <- state$log_normalizing_constant -
    rotasym::c_vMF(q, u, log = TRUE) + state$a * s + power_term
  list(density = exp(log_density), u = u, one_minus_s2 = one_minus_s2)
}

# Angular CDF of the vMF law on the circle, tabulated on a fine grid by the
# trapezoidal rule
build_vmf_s1_cdf <- function(mu, kappa, n_grid = 16385) {
  phi <- seq(0, 2 * pi, length.out = n_grid)
  mu_angle <- circle_angle_from_point(mu / sqrt(sum(mu^2)))
  log_i0 <- log(besselI(kappa, nu = 0, expon.scaled = TRUE)) + kappa
  density <- exp(kappa * cos(phi - mu_angle) - log(2 * pi) - log_i0)
  cdf <- c(0, cumsum((density[-n_grid] + density[-1]) * diff(phi) / 2))
  total_mass <- cdf[n_grid]
  if (!is.finite(total_mass) || total_mass <= 0) {
    stop("Failed to build a deterministic angular CDF for vMF on S^1.")
  }
  cdf <- cdf / total_mass
  cdf[n_grid] <- 1
  list(phi = phi, cdf = cdf)
}
# Probability of the arcs in the rows of `segments`, given as (start, end)
# angles
vmf_s1_segments_probability <- function(segments, cdf_object) {
  cdf <- matrix(approx(cdf_object$phi, cdf_object$cdf, segments, rule = 2,
                       ties = "ordered")$y, ncol = 2L)
  sum(cdf[, 2L] - cdf[, 1L])
}
# vMF profile on the circle at chordal radii, from the tabulated angular CDF
profile_vmf_s1_chordal <- function(omega, t_values, cdf_object) {
  vapply(as.numeric(t_values), function(t) {
    vmf_s1_segments_probability(s1_event_segments_chordal(omega, t),
                                cdf_object)
  }, numeric(1))
}
# vMF profile at omega for the radii t_values
profile_vmf <- function(
  omega,
  mu,
  kappa,
  t_values,
  distance_type,
  cdf_object = NULL
) {
  t_values <- as.numeric(t_values)
  full <- t_values >= sphere_diameter(distance_type)
  profile <- as.numeric(full)
  inside <- t_values > 0 & !full
  if (!any(inside)) return(profile)

  t <- t_values[inside]
  if (length(mu) == 2L) {
    # On S^1, work with chordal radii
    if (distance_type == "geodesic") t <- sqrt(pmax(0, 2 * (1 - cos(t))))
    cdf_object <- cdf_object %||% build_vmf_s1_cdf(mu, kappa)
    profile[inside] <- profile_vmf_s1_chordal(omega, t, cdf_object)
    return(profile)
  }
  angle <- if (distance_type == "chordal") s1_chordal_half_width(t) else t
  state <- vmf_projected_density_canonical_state(xi = kappa * mu, omega = omega)
  # Integrate in the angle u, with s = cos(u), for a smooth integrand
  density <- function(u) {
    vmf_projected_density_canonical(cos(u), state)$density * sin(u)
  }
  profile[inside] <- vapply(angle, function(u) {
    min(1, integrate(density, lower = 0, upper = u,
                     rel.tol = 1e-8, abs.tol = 1e-10)$value)
  }, numeric(1L))
  profile
}

# A_{q-1}(u) / u, using its series for small u
bessel_ratio_over_u <- function(u, q) {
  output <- ifelse(u <= 1e-3, 1 / q - u^2 / (q^2 * (q + 2)),
                   A_q(u, q - 1L) / u)
  if (any(!is.finite(output) | output <= 0)) {
    stop("Could not evaluate a stable scaled-Bessel ratio.")
  }
  output
}
# Profile on the circle and its derivative in xi, by Gauss-Legendre panels on a
# grid concentrated at the mode
vmf_s1_profile_and_deriv_xi <- function(omega, xi, t_values, distance_type,
                                        grid_size) {
  omega <- omega / sqrt(sum(omega^2))
  tangent <- c(-omega[2L], omega[1L])
  kappa <- sqrt(sum(xi^2))
  normalizer <- 2 * pi * besselI(kappa, nu = 0, expon.scaled = TRUE)
  a <- sum(xi * omega)
  b <- sum(xi * tangent)
  mean_angle <- atan2(b, a)
  mean_basis <- if (kappa > 0) (A_q(kappa, 1L) / kappa) * c(a, b) else c(0, 0)

  # Grid concentrated near the mode, where the angular scale is O(kappa^(-1/2))
  mode <- abs(mean_angle)
  scale <- sqrt(max(1, kappa))
  grid <- mode + sinh(seq(asinh(-scale * mode), asinh(scale * (pi - mode)),
                         length.out = grid_size)) / scale
  grid[c(1L, grid_size)] <- c(0, pi)
  rule <- gauss_legendre(8L)
  integrate_panels <- function(lower, upper) {
    width <- (upper - lower) / 2
    u <- rep(lower + width, each = 8L) + as.vector(outer(rule$nodes, width))
    # After s = cos(u), the two conditional points on S^0 contribute
    # their ordinary angular densities. The half-angle form avoids cancellation.
    density <- (exp(-2 * (sqrt(kappa) * sin((u - mean_angle) / 2))^2) +
      exp(-2 * (sqrt(kappa) * sin((u + mean_angle) / 2))^2)) / normalizer
    # b*C(s) = sin(u)*tanh(b*sin(u)), including at a zero tangential projection.
    tangent_mean <- sin(u) * tanh(b * sin(u))
    weighted <- as.vector(outer(rule$weights, width)) * density
    panel_sum <- function(x) colSums(matrix(x, nrow = 8L))
    cbind(
      panel_sum(weighted),
      panel_sum(weighted * (cos(u) - mean_basis[1L])),
      panel_sum(weighted * (tangent_mean - mean_basis[2L]))
    )
  }
  # Integrate over each panel and accumulate from 0 and from pi
  panels <- integrate_panels(grid[-grid_size], grid[-1L])
  reverse_order <- rev(seq_len(nrow(panels)))
  left <- rbind(0, apply(panels, 2L, cumsum))
  right <- rbind(apply(panels[reverse_order, , drop = FALSE], 2L,
                       cumsum)[reverse_order, ], 0)

  diameter <- sphere_diameter(distance_type)
  cdf <- as.numeric(t_values >= diameter)
  derivative <- matrix(0, nrow = length(t_values), ncol = 2L)
  inside <- t_values > 0 & t_values < diameter
  if (any(inside)) {
    t <- t_values[inside]
    u <- if (distance_type == "geodesic") t else s1_chordal_half_width(t)
    i <- pmin(findInterval(u, grid), grid_size - 1L)
    integral <- left[i, , drop = FALSE] + integrate_panels(grid[i], u)
    use_tail <- integral[, 1L] > 0.5
    if (any(use_tail)) {
      end <- i[use_tail] + 1L
      tail <- right[end, , drop = FALSE] +
        integrate_panels(u[use_tail], grid[end])
      # The integral of the score over the full circle is zero.
      integral[use_tail, ] <- cbind(1 - tail[, 1L], -tail[, -1L, drop = FALSE])
    }
    cdf[inside] <- integral[, 1L]
    derivative[inside, ] <- integral[, -1L, drop = FALSE] %*%
      rbind(omega, tangent)
  }
  list(F = cdf, derivative = derivative)
}
# Profile at omega and its derivative in xi, by trapezoidal integration of the
# projected density
vmf_profile_and_deriv_xi <- function(
  omega,
  xi,
  t_values,
  distance_type = c("geodesic", "chordal"),
  grid_size = 4097L
) {
  distance_type <- match.arg(distance_type)
  t_values <- as.numeric(t_values)
  if (length(xi) == 2L) {
    return(vmf_s1_profile_and_deriv_xi(omega, xi, t_values, distance_type,
                                       grid_size))
  }
  state <- vmf_projected_density_canonical_state(xi, omega)
  s_grid <- seq(-1, 1, length.out = grid_size)
  projected <- vmf_projected_density_canonical(s_grid, state)
  density <- projected$density
  C <- projected$one_minus_s2 * bessel_ratio_over_u(projected$u, state$q)
  # Moments over the caps {s >= threshold}: the totals, at s = 1, minus the
  # moments below
  diameter <- sphere_diameter(distance_type)
  threshold <- sphere_distance_to_dot_threshold(pmin(t_values, diameter),
                                                distance_type)
  moments <- profile_deriv_moments(
    s_grid, cbind(density, s_grid * density, C * density), c(threshold, 1))
  n_t <- length(t_values)
  upper <- rep(moments[n_t + 1L, ], each = n_t) -
    moments[seq_len(n_t), , drop = FALSE]
  mu <- if (state$kappa > 0) {
    xi / state$kappa
  } else {
    default_unit_vector(state$q + 1L)
  }
  derivative <- outer(upper[, 2L] - state$a * upper[, 3L], state$omega) +
    outer(state$kappa * upper[, 3L] - A_q(state$kappa, state$q) * upper[, 1L],
          mu)
  profile_deriv_finish(upper[, 1L], derivative, t_values <= 0,
                       t_values >= diameter)
}
