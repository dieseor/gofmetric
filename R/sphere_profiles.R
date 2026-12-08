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
  list(mu = as.numeric(mu) / sqrt(sum(mu^2)), kappa = kappa, phi = phi,
       density = density, cdf = cdf)
}
evaluate_vmf_s1_cdf <- function(phi, cdf_object, tol = 1e-12) {
  phi <- as.numeric(phi)
  phi_wrapped <- phi %% (2 * pi)
  is_full_turn <- abs(phi_wrapped) < tol & phi > 0
  phi_wrapped[is_full_turn] <- 2 * pi
  approx(x = cdf_object$phi, y = cdf_object$cdf, xout = phi_wrapped,
         method = "linear", ties = "ordered", rule = 2)$y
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
profile_vmf_s1_chordal <- function(omega, mu, kappa, t_values,
                                   cdf_object = NULL, cdf_grid_size = 16385) {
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
profile_vmf <- function(omega, mu, kappa, t_values, distance_type = "chordal") {
  if (length(mu) == 2) {
    if (distance_type == "chordal") {
      return(profile_vmf_s1_chordal(omega, mu, kappa, t_values))
    }

    t_values <- as.numeric(t_values)
    if (anyNA(t_values)) stop("t_values cannot contain missing values.")
    profile <- as.numeric(t_values >= pi)
    inside <- which(t_values > 0 & t_values < pi)
    if (length(inside)) {
      chordal_t <- sqrt(pmax(0, 2 * (1 - cos(t_values[inside]))))
      profile[inside] <- profile_vmf_s1_chordal(omega, mu, kappa, chordal_t)
    }
    return(profile)
  }
  t_values <- as.numeric(t_values)
  if (anyNA(t_values)) stop("t_values cannot contain missing values.")
  full <- vmf_full_profile_radius(t_values, distance_type)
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

cardioid_distance_threshold <- function(
  t_values, distance_type = c("geodesic", "chordal")) {
  distance_type <- match.arg(distance_type)
  t_values <- as.numeric(t_values)

  if (identical(distance_type, "geodesic")) {
    return(cos(t_values))
  }

  1 - (t_values^2) / 2
}
profile_cardioid <- function(omega, mu, rho, k, t_values,
                             distance_type = c("geodesic", "chordal")) {
  distance_type <- match.arg(distance_type)
  omega_vec <- as.numeric(omega)
  theta <- normalize_cardioid_theta(list(mu = mu, rho = rho, k = k),
                                    ambient_dim = length(omega_vec))

  t_values <- as.numeric(t_values)
  output <- numeric(length(t_values))

  if (identical(distance_type, "geodesic")) {
    output[t_values <= 0] <- 0
    output[t_values >= pi] <- 1
    active <- which(t_values > 0 & t_values < pi)
  } else {
    output[t_values <= 0] <- 0
    output[t_values >= 2] <- 1
    active <- which(t_values > 0 & t_values < 2)
  }

  if (length(active) == 0L) {
    return(output)
  }

  thresholds <- cardioid_distance_threshold(t_values[active],
                                            distance_type = distance_type)
  thresholds <- clip_cardioid_dot_products(thresholds)

  output[active] <- 1 - p_proj_car_gamma(x = thresholds, rho = theta$rho,
                                         k = theta$k, p = theta$p,
                                         mu = theta$mu, gamma = omega_vec)

  output
}
p_proj_car_gamma <- function(x, rho, k, p, mu, gamma) {

  # Checks
  stopifnot(-1 <= rho && rho <= 1)
  stopifnot(k >= 1)
  stopifnot(p >= 2)
  stopifnot(length(mu) == length(gamma))

  gamma_mu <- max(min(sum(gamma * mu), 1), -1)
  C1 <- drop(Gegen_polyn(theta = 0, k = k, p = p))
  cdf_1 <- drop(p_proj_unif(x = x, p = p))
  lambda_k <- rho * rotasym::w_p(p = p - 1) / rotasym::w_p(p = p) *
    drop(Gegen_polyn(theta = acos(gamma_mu), k = k, p = p)) / C1^2
  if (p == 2) {

    G_k <- sin(k * acos(x)) / k

  } else {

    G_k <- (p - 2) / (k * (k + p - 2)) *
      drop(Gegen_polyn(theta = acos(x), k = k - 1, p = p + 2)) *
      (1 - x^2)^((p - 1) / 2)

  }
  pmax(pmin(cdf_1 - lambda_k * G_k, 1), 0)

}

# The projection of uniform measure on S^(p-1) is 2 Beta(a, a) - 1,
# a = (p - 1) / 2. Keep sphunif's column-matrix CDF and vector draws.
p_proj_unif <- function(x, p) {
  if (length(p) != 1L || !is.finite(p) || p < 2) stop("p must be >= 2.")
  p <- as.integer(p)
  a <- (p - 1) / 2
  cdf <- stats::pbeta((as.numeric(x) + 1) / 2, a, a)
  if (p <= 5L) cdf[is.na(cdf)] <- 0 # sphunif's low-dimensional edge case
  matrix(cdf, ncol = 1L)
}

small_circle_legendre_coefs <- function(kappa, nu, l_max = 150L, quad_n = 1000L,
                             tol = 1e-10) {
  params <- small_circle_validate_pars(mu = c(0, 0, 1), kappa = kappa, nu = nu)
  l_max <- as.integer(l_max)
  quad_n <- as.integer(quad_n)
  tol <- as.numeric(tol)

  if (params$kappa <= 0) {
    coeffs <- c(1, rep(0, l_max))
    return(list(coefficients = coeffs, a0_error = 0, max_abs_nonzero = 0))
  }

  quad <- small_circle_gauss_legendre(quad_n)
  legendre_matrix <- small_circle_legendre_matrix(quad$nodes, l_max = l_max)
  h_values <- exp(-params$kappa * (quad$nodes - params$nu)^2 -
    small_circle_log_norm_constant(params$kappa, params$nu))
  raw_moments <- as.numeric(crossprod(legendre_matrix, quad$weights * h_values))
  ell <- 0:l_max
  coeffs <- ((2 * ell + 1) / 2) * raw_moments
  coeffs[[1L]] <- 1

  a0_error <- abs(((1 / 2) * raw_moments[[1L]]) - 1)
  if (a0_error > tol) {
    stop(sprintf(
      "Small Circle Legendre coefficient check failed: |a0 - 1| = %.3e.",
      a0_error))
  }

  list(coefficients = coeffs, a0_error = a0_error,
       max_abs_nonzero = if (l_max >= 1L) max(abs(coeffs[-1L])) else 0)
}
small_circle_projection_cdf_legendre <- function(x,
                                                 r,
                                                 coefficients,
                                                 enforce_bounds = TRUE) {
  x <- pmin(pmax(as.numeric(x), -1), 1)
  r <- pmin(pmax(as.numeric(r), -1), 1)
  coefficients <- as.numeric(coefficients)
  l_max <- length(coefficients) - 1L

  if (length(r) != 1L || !is.finite(r)) {
    stop("r must be a finite scalar.")
  }

  out <- (x + 1) / 2
  if (l_max < 1L) {
    return(out)
  }

  p_r <- as.numeric(small_circle_legendre_matrix(r, l_max = l_max))
  p_x <- small_circle_legendre_matrix(x, l_max = l_max + 1L)
  basis_matrix <- matrix(0, nrow = length(x), ncol = l_max)
  for (ell in seq_len(l_max)) {
    basis_matrix[, ell] <- (p_x[, ell + 2L] - p_x[, ell]) / (2 * (2 * ell + 1))
  }

  out <- out + as.numeric(basis_matrix %*% (coefficients[-1L] * p_r[-1L]))
  if (enforce_bounds) {
    out <- pmin(pmax(out, 0), 1)
  }
  out
}
small_circle_projection_cdf_legendre_matrix <- function(x_matrix, r, coefficients,
                                              enforce_bounds = TRUE) {
  x_matrix <- as.matrix(x_matrix)
  r <- pmin(pmax(as.numeric(r), -1), 1)
  coefficients <- as.numeric(coefficients)
  l_max <- length(coefficients) - 1L

  if (length(r) != nrow(x_matrix) || any(!is.finite(r))) {
    stop("r must be a finite vector of length nrow(x_matrix).")
  }

  x_matrix <- pmin(pmax(x_matrix, -1), 1)
  out <- (x_matrix + 1) / 2
  if (l_max < 1L) {
    return(out)
  }

  p_r <- small_circle_legendre_matrix(r, l_max = l_max)
  p_x <- small_circle_legendre_matrix(as.numeric(x_matrix), l_max = l_max + 1L)

  for (ell in seq_len(l_max)) {
    basis_ell <- matrix((p_x[, ell + 2L] - p_x[, ell]) / (2 * (2 * ell + 1)),
                        nrow = nrow(x_matrix), ncol = ncol(x_matrix))
    out <- out + sweep(basis_ell, 1L,
                       coefficients[[ell + 1L]] * p_r[, ell + 1L], FUN = "*")
  }

  if (enforce_bounds) {
    out <- pmin(pmax(out, 0), 1)
  }
  out
}
small_circle_sample_profile_matrix_legendre <- function(X, mu, coeffs,
                                              l_max = length(coeffs) - 1L) {
  mu <- jp_normalize_unit_vector(mu, arg_name = "mu", min_length = ncol(X))
  coeffs <- as.numeric(coeffs)
  l_max <- as.integer(l_max)
  if (l_max != length(coeffs) - 1L) {
    stop("l_max must match length(coeffs) - 1.")
  }

  dot_products <- pmin(pmax(X %*% t(X), -1), 1)
  out <- 1 - small_circle_projection_cdf_legendre_matrix(x_matrix = dot_products,
                                               r = as.numeric(X %*% mu),
                                               coefficients = coeffs)
  out <- pmin(pmax(out, 0), 1)

  for (i in seq_len(nrow(X))) {
    out[i, ] <- small_circle_monotone_clip(t_values = acos(dot_products[i, ]),
                                 values = out[i, ], upper_bound = pi)
  }
  out
}
profile_small_circle <- function(omega, t_values, mu, kappa, nu,
                       distance_type = c("geodesic", "chordal"), l_max = 150L,
                       quad_n = 1000L, tol = 1e-10, get_coefficients = NULL) {
  distance_type <- match.arg(distance_type)
  params <- small_circle_validate_pars(mu = mu, kappa = kappa, nu = nu)
  t_values <- as.numeric(t_values)

  omega <- as.numeric(omega)
  upper_bound <- if (identical(distance_type, "geodesic")) pi else 2
  out <- numeric(length(t_values))
  out[t_values <= 0] <- 0
  out[t_values >= upper_bound] <- 1
  active <- which(is.finite(t_values) & t_values > 0 & t_values < upper_bound)
  if (length(active) == 0L) {
    return(out)
  }

  if (params$kappa <= 0) {
    out[active] <- if (identical(distance_type, "geodesic")) {
      (1 - cos(t_values[active])) / 2
    } else {
      (t_values[active]^2) / 4
    }
    return(out)
  }

  thresholds <- sphere_distance_to_dot_threshold(t_values[active],
                                                 distance_type = distance_type)
  coeffs <- if (is.null(get_coefficients)) {
    small_circle_legendre_coefs(kappa = params$kappa, nu = params$nu, l_max = l_max,
                     quad_n = quad_n, tol = tol)$coefficients
  } else {
    get_coefficients(params, l_max, quad_n, tol)
  }
  cdf_values <- small_circle_projection_cdf_legendre(x = thresholds,
                                           r = sum(omega * params$mu),
                                           coefficients = coeffs)
  out[active] <- 1 - cdf_values
  out <- small_circle_monotone_clip(t_values = t_values, values = out,
                          upper_bound = upper_bound)

  out
}
profile_small_circle_cvm_grid <- function(X, mu, kappa, nu, l_max = 150L, quad_n = 1000L,
                                tol = 1e-10) {
  params <- small_circle_validate_pars(mu = mu, kappa = kappa, nu = nu)

  if (params$kappa <= 0) {
    dot_products <- pmin(pmax(X %*% t(X), -1), 1)
    return((1 - dot_products) / 2)
  }

  coeffs <- small_circle_legendre_coefs(
    kappa = params$kappa,
    nu = params$nu,
    l_max = l_max,
    quad_n = quad_n,
    tol = tol
  )$coefficients
  small_circle_sample_profile_matrix_legendre(X = X, mu = params$mu, coeffs = coeffs,
                                    l_max = l_max)
}

profile_uniform_beta_mixture <- function(omega, t_values, mu, weight_uniform, alpha, beta,
                        distance_type = c("geodesic", "chordal"), l_max = 150L,
                        quad_n = 1000L, tol = 1e-10, get_coefficients = NULL) {
  distance_type <- match.arg(distance_type)
  theta <- uniform_beta_mixture_validate_pars(mu = mu, weight_uniform = weight_uniform,
                             alpha = alpha, beta = beta)

  omega <- as.numeric(omega)
  t_values <- as.numeric(t_values)
  upper_bound <- if (identical(distance_type, "geodesic")) pi else 2
  out <- numeric(length(t_values))
  out[t_values <= 0] <- 0
  out[t_values >= upper_bound] <- 1
  active <- which(is.finite(t_values) & t_values > 0 & t_values < upper_bound)
  if (length(active) == 0L) {
    return(out)
  }

  thresholds <- sphere_distance_to_dot_threshold(t_values[active],
                                                 distance_type = distance_type)
  r_value <- sum(omega * theta$mu)
  if (abs(r_value - 1) <= 1e-12) {
    out[active] <- 1 - uniform_beta_mixture_cdf_y(y = (thresholds + 1) / 2,
                                 weight_uniform = theta$weight_uniform,
                                 alpha = theta$alpha, beta = theta$beta)
    return(small_circle_monotone_clip(t_values = t_values, values = out,
                            upper_bound = upper_bound))
  }
  if (abs(r_value + 1) <= 1e-12) {
    out[active] <- uniform_beta_mixture_cdf_y(y = (1 - thresholds) / 2,
                             weight_uniform = theta$weight_uniform,
                             alpha = theta$alpha, beta = theta$beta)
    return(small_circle_monotone_clip(t_values = t_values, values = out,
                            upper_bound = upper_bound))
  }

  coeffs <- if (is.null(get_coefficients)) {
    uniform_beta_mixture_legendre_coefs(
      theta = theta,
      l_max = l_max,
      quad_n = quad_n,
      tol = tol
    )$coefficients
  } else {
    get_coefficients(theta, l_max, quad_n, tol)
  }
  out[active] <- 1 - small_circle_projection_cdf_legendre(x = thresholds, r = r_value,
                                                coefficients = coeffs)
  out <- small_circle_monotone_clip(t_values = t_values, values = out,
                          upper_bound = upper_bound)

  out
}
profile_uniform_beta_mixture_cvm_grid <- function(X, mu, weight_uniform, alpha, beta,
                                 distance_matrix = NULL, l_max = 150L,
                                 quad_n = 1000L, tol = 1e-10) {
  theta <- uniform_beta_mixture_validate_pars(mu = mu, weight_uniform = weight_uniform,
                             alpha = alpha, beta = beta)

  if (is.null(distance_matrix)) {
    dot_products <- pmin(pmax(X %*% t(X), -1), 1)
    distance_matrix <- acos(dot_products)
  } else {
    distance_matrix <- as.matrix(distance_matrix)
    if (!all(dim(distance_matrix) == c(nrow(X), nrow(X)))) {
      stop("distance_matrix must be an n x n matrix compatible with X.")
    }
    dot_products <- cos(pmin(pmax(distance_matrix, 0), pi))
  }

  coeffs <- uniform_beta_mixture_legendre_coefs(theta = theta, l_max = l_max, quad_n = quad_n,
                              tol = tol)$coefficients
  r_values <- as.numeric(X %*% theta$mu)
  out <- 1 - small_circle_projection_cdf_legendre_matrix(x_matrix = dot_products,
                                               r = r_values,
                                               coefficients = coeffs)

  pos_idx <- which(abs(r_values - 1) <= 1e-12)
  if (length(pos_idx) > 0L) {
    out[pos_idx, ] <- 1 - uniform_beta_mixture_cdf_y(
      y = (dot_products[pos_idx, , drop = FALSE] + 1) / 2,
      weight_uniform = theta$weight_uniform,
      alpha = theta$alpha,
      beta = theta$beta
    )
  }

  neg_idx <- which(abs(r_values + 1) <= 1e-12)
  if (length(neg_idx) > 0L) {
    out[neg_idx, ] <- uniform_beta_mixture_cdf_y(
      y = (1 - dot_products[neg_idx, , drop = FALSE]) / 2,
      weight_uniform = theta$weight_uniform,
      alpha = theta$alpha,
      beta = theta$beta
    )
  }

  out <- pmin(pmax(out, 0), 1)
  for (i in seq_len(nrow(X))) {
    out[i, ] <- small_circle_monotone_clip(t_values = distance_matrix[i, ],
                                 values = out[i, ], upper_bound = pi)
  }
  out
}
beta_mixture2_legendre_expectations_one_beta <- function(alpha, beta, l_max,
                                                         quad_n) {
  alpha <- as.numeric(alpha)
  beta <- as.numeric(beta)
  l_max <- as.integer(l_max)
  quad_n <- as.integer(quad_n)
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 ||
      length(beta) != 1L || !is.finite(beta) || beta <= 0) {
    stop("Beta shape parameters must be finite and strictly positive.")
  }
  if (length(l_max) != 1L || !is.finite(l_max) || l_max < 0L) {
    stop("l_max must be a nonnegative integer.")
  }

  n_nodes <- max(quad_n, as.integer(ceiling((l_max + 1L) / 2)))
  jacobi <- beta_mixture2_gauss_jacobi(n = n_nodes, alpha = beta - 1,
                                       beta = alpha - 1)
  normalized_weights <- jacobi$weights / jacobi$total_mass
  legendre_matrix <- rotational_legendre_matrix(jacobi$nodes, l_max = l_max)
  expectations <- as.numeric(crossprod(legendre_matrix, normalized_weights))

  list(expectations = expectations,
       mass_error = abs(sum(normalized_weights) - 1), n_nodes = n_nodes)
}
uniform_beta_mixture_cdf_y <- function(y, weight_uniform, alpha, beta) {
  y <- as.numeric(y)
  out <- numeric(length(y))
  out[y <= 0] <- 0
  out[y >= 1] <- 1
  active <- which(y > 0 & y < 1)
  if (length(active) == 0L) {
    return(out)
  }

  out[active] <- weight_uniform * y[active] +
    (1 - weight_uniform) * stats::pbeta(
      y[active], shape1 = alpha, shape2 = beta)
  pmin(pmax(out, 0), 1)
}
uniform_beta_mixture_legendre_coefs <- function(theta,
                                                       l_max = 150L,
                                                       quad_n = 1000L,
                                                       tol = 1e-10) {
  theta <- uniform_beta_mixture_normalize_theta(theta, ambient_dim = 3L)
  l_max <- as.integer(l_max)
  quad_n <- as.integer(quad_n)
  tol <- as.numeric(tol)

  if (length(l_max) != 1L || !is.finite(l_max) || l_max < 0L) {
    stop("l_max must be a nonnegative integer.")
  }
  if (length(quad_n) != 1L || !is.finite(quad_n) || quad_n < 1L) {
    stop("quad_n must be a strictly positive integer.")
  }

  beta_part <- beta_mixture2_legendre_expectations_one_beta(alpha = theta$alpha,
                                                            beta = theta$beta,
                                                            l_max = l_max,
                                                            quad_n = quad_n)
  ell <- 0:l_max
  coeffs <- numeric(l_max + 1L)
  coeffs[[1L]] <- 1
  if (l_max >= 1L) {
    coeffs[-1L] <- (1 - theta$weight_uniform) *
      (2 * ell[-1L] + 1) * beta_part$expectations[-1L]
  }

  if (any(!is.finite(coeffs))) {
    stop("Uniform-beta-mixture Legendre coefficient computation produced ",
         "nonfinite coefficients.")
  }

  a0_error <- abs(beta_part$expectations[[1L]] - 1)
  if (a0_error > tol) {
    stop(sprintf(
      "Uniform-beta-mixture coefficient check failed: |a0 - 1| = %.3e.",
      a0_error))
  }

  list(coefficients = coeffs, a0_error = a0_error,
       mass_error = beta_part$mass_error, method = "gauss_jacobi",
       quad_n = beta_part$n_nodes)
}

small_circle_legendre_matrix <- function(x, l_max) {
  x <- pmin(pmax(as.numeric(x), -1), 1)
  l_max <- as.integer(l_max)
  if (length(l_max) != 1L || !is.finite(l_max) || l_max < 0L) {
    stop("l_max must be a nonnegative integer.")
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
    out[, ell + 2L] <-
      ((2 * ell + 1) * x * out[, ell + 1L] - ell * out[, ell]) / (ell + 1)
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
rotational_legendre_matrix <- function(x, l_max) {
  small_circle_legendre_matrix(x, l_max)
}

beta_mixture2_gauss_jacobi <- function(n, alpha, beta) {
  n <- as.integer(n)
  alpha <- as.numeric(alpha)
  beta <- as.numeric(beta)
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
