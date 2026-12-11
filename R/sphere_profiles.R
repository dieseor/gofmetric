vmf_s1_angle_density <- function(phi, mu, kappa, log = FALSE) {
  mu <- as.numeric(mu)
  mu <- mu / sqrt(sum(mu^2))
  mu_angle <- circle_angle_from_point(mu)
  log_i0 <- log(besselI(kappa, nu = 0, expon.scaled = TRUE)) + kappa
  log_density <- kappa * cos(phi - mu_angle) - log(2 * pi) - log_i0
  if (log) {
    return(log_density)
  }
  exp(log_density)
}
build_vmf_s1_cdf <- function(mu, kappa, n_grid = 16385) {
  phi <- seq(0, 2 * pi, length.out = n_grid)
  density <- vmf_s1_angle_density(phi, mu, kappa)
  dx <- diff(phi)
  cdf <- numeric(n_grid)
  cdf[-1] <- cumsum((density[-n_grid] + density[-1]) * dx / 2)
  total_mass <- cdf[n_grid]
  if (!is.finite(total_mass) || total_mass <= 0) {
    stop("Failed to build a deterministic angular CDF for vMF on S^1.")
  }
  cdf <- cdf / total_mass
  cdf[n_grid] <- 1
  list(
    mu = as.numeric(mu) / sqrt(sum(mu^2)),
    kappa = kappa,
    phi = phi,
    density = density,
    cdf = cdf
  )
}
evaluate_vmf_s1_cdf <- function(phi, cdf_object, tol = 1e-12) {
  phi <- as.numeric(phi)
  phi_wrapped <- wrap_angle_2pi(phi)
  is_full_turn <- abs(phi_wrapped) < tol & phi > 0
  phi_wrapped[is_full_turn] <- 2 * pi
  approx(
    x = cdf_object$phi,
    y = cdf_object$cdf,
    xout = phi_wrapped,
    method = "linear",
    ties = "ordered",
    rule = 2
  )$y
}
vmf_s1_segments_probability <- function(segments, cdf_object) {
  if (length(segments) == 0 || nrow(segments) == 0) {
    return(0)
  }
  sum(vapply(seq_len(nrow(segments)), function(i) {
    evaluate_vmf_s1_cdf(segments[i, 2], cdf_object) -
      evaluate_vmf_s1_cdf(segments[i, 1], cdf_object)
  }, numeric(1)))
}
profile_vmf_s1_chordal <- function(
  omega,
  mu,
  kappa,
  t_values,
  cdf_object = NULL,
  cdf_grid_size = 16385
) {
  if (is.null(cdf_object)) {
    cdf_object <- build_vmf_s1_cdf(mu, kappa, n_grid = cdf_grid_size)
  }

  t_values <- as.numeric(t_values)
  vapply(t_values, function(t) {
    if (t <= 0) return(0)
    if (t >= 2) return(1)
    segments <- s1_event_segments_chordal(omega, t)
    vmf_s1_segments_probability(segments, cdf_object)
  }, numeric(1))
}
profile_vmf <- function(
  omega,
  mu,
  kappa,
  t_values,
  distance_type = "chordal"
) {
  if (length(mu) == 2) {
    if (distance_type == "chordal") {
      return(profile_vmf_s1_chordal(
        omega,
        mu,
        kappa,
        t_values
      ))
    }

    t_values <- as.numeric(t_values)
    if (anyNA(t_values)) stop("t_values cannot contain missing values.")
    profile <- as.numeric(t_values >= pi)
    inside <- which(t_values > 0 & t_values < pi)
    if (length(inside)) {
      chordal_t <- sqrt(pmax(0, 2 * (1 - cos(t_values[inside]))))
      profile[inside] <- profile_vmf_s1_chordal(
        omega,
        mu,
        kappa,
        chordal_t
      )
    }
    return(profile)
  }
  t_values <- as.numeric(t_values)
  if (anyNA(t_values)) stop("t_values cannot contain missing values.")
  full <- t_values >= sphere_diameter(distance_type)
  profile <- as.numeric(full)
  inside <- t_values > 0 & !full
  if (!any(inside)) return(profile)

  angle <- t_values[inside]
  if (identical(distance_type, "chordal")) angle <- 2 * asin(angle / 2)
  state <- vmf_projected_density_canonical_state(xi = kappa * mu, omega = omega)
  # s = cos(u) integrates the upper tail and gives a smooth angular integrand.
  density <-
    function(u) vmf_projected_density_canonical(cos(u), state = state)$density * sin(u)
  profile[inside] <- vapply(angle, function(u) {
    min(1, integrate(density, lower = 0, upper = u,
                     rel.tol = 1e-8, abs.tol = 1e-10)$value)
  }, numeric(1L))
  profile
}

# Profile on S^2 at the radii t_values: 0 up to 0 and 1 from the diameter on.
# In between it is value(t, x) at the radii t and their dot-product thresholds
# x, made monotone in t.
sphere_rotational_profile <- function(t_values, distance_type, value) {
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
  small_circle_monotone_clip(t_values = t_values, values = out,
                             upper_bound = upper_bound)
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

p_proj_car_gamma <- function(x, rho, k, p, gamma_mu) {
  gamma_mu <- max(min(gamma_mu, 1), -1)
  C1 <- drop(Gegen_polyn(theta = 0, k = k, p = p))
  # The projection of the uniform law is 2 Beta(a, a) - 1, a = (p - 1) / 2
  cdf_1 <- pbeta((x + 1) / 2, (p - 1) / 2, (p - 1) / 2)
  lambda_k <- rho * rotasym::w_p(p = p - 1) / rotasym::w_p(p = p) *
    drop(Gegen_polyn(theta = acos(gamma_mu), k = k, p = p)) / C1^2
  G_k <- (p - 2) / (k * (k + p - 2)) *
    drop(Gegen_polyn(theta = acos(x), k = k - 1, p = p + 2)) *
    (1 - x^2)^((p - 1) / 2)
  pmax(pmin(cdf_1 - lambda_k * G_k, 1), 0)

}

# Legendre coefficients of the density of mu'X, truncated at
# control$profile_l_max with a control$profile_quad_n-point rule
small_circle_legendre_coefs <- function(kappa, nu, control) {
  log_norm <- small_circle_log_norm_constant(kappa, nu)
  coeffs <- as.numeric(legendre_coefficients(
    function(z) exp(-kappa * (z - nu)^2 - log_norm),
    as.integer(control$profile_l_max %||% 200L),
    as.integer(control$profile_quad_n %||% 400L)
  ))
  a0_error <- abs(coeffs[[1L]] - 1)
  if (a0_error > 1e-10) {
    stop(sprintf(
      "Small Circle Legendre coefficient check failed: |a0 - 1| = %.3e.",
      a0_error))
  }
  coeffs[[1L]] <- 1
  coeffs
}
small_circle_profile_rows <- function(x, r, theta, control) {
  1 - cpp_legendre_projection_cdf(
    x, r, small_circle_legendre_coefs(theta$kappa, theta$nu, control))
}

# At the poles r = 1 and r = -1 the profiles are the CDF of y = (mu'X + 1) / 2
uniform_beta_mixture_profile_rows <- function(x, r, theta, control) {
  out <- 1 - cpp_legendre_projection_cdf(
    x, r, uniform_beta_mixture_legendre_coefs(theta, control))
  cdf_y <- function(y) {
    uniform_beta_mixture_cdf_y(y, theta$weight_uniform, theta$alpha, theta$beta)
  }
  pole <- abs(r - 1) <= 1e-12
  out[pole, ] <- 1 - cdf_y((x[pole, , drop = FALSE] + 1) / 2)
  pole <- abs(r + 1) <= 1e-12
  out[pole, ] <- cdf_y((1 - x[pole, , drop = FALSE]) / 2)
  out
}
uniform_beta_mixture_cdf_y <- function(y, weight_uniform, alpha, beta) {
  y <- pmin(pmax(y, 0), 1)
  pmin(pmax(weight_uniform * y + (1 - weight_uniform) * pbeta(y, alpha, beta),
            0), 1)
}
# Legendre coefficients of the density of mu'X, truncated at
# control$profile_l_max, with the expectations of P_ell under the beta
# component by a Gauss-Jacobi rule of control$profile_quad_n nodes or more
uniform_beta_mixture_legendre_coefs <- function(theta, control) {
  l_max <- as.integer(control$profile_l_max %||% 150L)
  jacobi <- beta_mixture2_gauss_jacobi(
    max(as.integer(control$profile_quad_n %||% 100L),
        as.integer(ceiling((l_max + 1L) / 2))),
    alpha = theta$beta - 1,
    beta = theta$alpha - 1
  )
  beta_part <- as.numeric(crossprod(
    cpp_dp_legendre_matrix(jacobi$nodes, l_max = l_max), jacobi$weights))
  coeffs <- (1 - theta$weight_uniform) * (2 * (0:l_max) + 1) * beta_part

  if (any(!is.finite(coeffs))) {
    stop("Uniform-beta-mixture Legendre coefficient computation produced ",
         "nonfinite coefficients.")
  }

  coeffs[[1L]] <- 1
  coeffs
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

# Golub-Welsch: the nodes and weights of the n-point Gauss-Jacobi rule are the
# eigenvalues of the Jacobi matrix and the squared first components of its
# eigenvectors
beta_mixture2_gauss_jacobi <- function(n, alpha, beta) {
  shapes <- c(alpha, beta)
  if (length(shapes) != 2L || !all(is.finite(shapes) & shapes > -1)) {
    stop("Gauss-Jacobi parameters must be finite and greater than -1.")
  }

  ab <- alpha + beta
  k <- seq_len(n - 1L)
  numerator <- 4 * k * (k + alpha) * (k + beta) * (k + ab)
  denominator <- (2 * k + ab)^2 * ((2 * k + ab)^2 - 1)
  # Cancel 1 + ab at k = 1 to avoid a removable singularity
  numerator[1L] <- 4 * (1 + alpha) * (1 + beta)
  denominator[1L] <- (2 + ab)^2 * (3 + ab)
  jacobi_matrix <- diag(c((beta - alpha) / (ab + 2),
                          (beta^2 - alpha^2) /
                            ((2 * k + ab) * (2 * k + ab + 2))), nrow = n)
  jacobi_matrix[cbind(k, k + 1L)] <- jacobi_matrix[cbind(k + 1L, k)] <-
    sqrt(numerator / denominator)[k]

  eig <- eigen(jacobi_matrix, symmetric = TRUE)
  list(nodes = rev(eig$values), weights = rev(eig$vectors[1L, ]^2))
}
