# Mathematical and numerical helpers: geometry.

hyperbolic_geodesic_distance_h2 <- function(x, y, tol = 1e-12) {
  x <- as.numeric(x)
  y <- as.numeric(y)

  if (length(x) != 3L || length(y) != 3L) {
    stop("`x` and `y` must both have length 3.")
  }

  inner_xy <- minkowski_inner_product(x, y)
  acosh(pmax(-inner_xy, 1))
}
s1_chordal_half_width <- function(t) {
  t <- pmin(pmax(t, 0), 2)
  2 * asin(t / 2)
}
s1_event_segments_chordal <- function(omega, t, tol = 1e-12) {
  if (t <= tol) {
    return(matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("start", "end"))))
  }
  if (t >= 2 - tol) {
    return(matrix(c(0, 2 * pi), ncol = 2, byrow = TRUE,
                  dimnames = list(NULL, c("start", "end"))))
  }
  theta <- circle_angle_from_point(omega)
  delta <- s1_chordal_half_width(t)
  s1_interval_to_segments(theta - delta, theta + delta, tol = tol)
}
distance_profile_uniform_beta_mixture <- function(omega, t_values, mu, weight_uniform, alpha,
                                                  beta, distance_type = c("geodesic", "chordal"),
                                                  l_max = 150L, quad_n = 1000L, tol = 1e-10,
                                                  backend = c("r", "cpp")) {
  call_profile_backend(
    .distance_profile_uniform_beta_mixture_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "distance_profile_uniform_beta_mixture"
  )
}
.distance_profile_uniform_beta_mixture_impl <- function(omega,
                                                        t_values,
                                                        mu,
                                                        weight_uniform,
                                                        alpha,
                                                        beta,
                                                        distance_type = c("geodesic", "chordal"),
                                                        l_max = 150L,
                                                        quad_n = 1000L,
                                                        tol = 1e-10) {
  distance_type <- match.arg(distance_type)
  theta <- uniform_beta_mixture_validate_parameters(
    mu = mu,
    weight_uniform = weight_uniform,
    alpha = alpha,
    beta = beta
  )

  if (is.matrix(omega)) {
    omega <- jp_normalize_unit_matrix(omega, arg_name = "`omega`", min_ncol = 3L)
    if (length(t_values) == 1L) {
      t_values <- rep(t_values, nrow(omega))
    }
    if (length(t_values) != nrow(omega)) {
      stop("When `omega` is a matrix, `t_values` must have length 1 or nrow(omega).")
    }
    return(vapply(seq_len(nrow(omega)), function(i) {
      distance_profile_uniform_beta_mixture(
        omega = omega[i, ],
        t_values = t_values[i],
        mu = theta$mu,
        weight_uniform = theta$weight_uniform,
        alpha = theta$alpha,
        beta = theta$beta,
        distance_type = distance_type,
        l_max = l_max,
        quad_n = quad_n,
        tol = tol
      )
    }, numeric(1)))
  }

  omega <- jp_normalize_unit_vector(omega, arg_name = "`omega`", min_length = 3L)
  t_values <- as.numeric(t_values)
  upper_bound <- if (identical(distance_type, "geodesic")) pi else 2
  out <- numeric(length(t_values))
  out[t_values <= 0] <- 0
  out[t_values >= upper_bound] <- 1
  active <- which(is.finite(t_values) & t_values > 0 & t_values < upper_bound)
  if (length(active) == 0L) {
    return(out)
  }

  thresholds <- sphere_distance_to_dot_threshold(t_values[active], distance_type = distance_type)
  r_value <- sum(omega * theta$mu)
  if (abs(r_value - 1) <= 1e-12) {
    out[active] <- 1 - uniform_beta_mixture_cdf_y(
      y = (thresholds + 1) / 2,
      weight_uniform = theta$weight_uniform,
      alpha = theta$alpha,
      beta = theta$beta
    )
    return(small_circle_monotone_clip(t_values = t_values, values = out, upper_bound = upper_bound))
  }
  if (abs(r_value + 1) <= 1e-12) {
    out[active] <- uniform_beta_mixture_cdf_y(
      y = (1 - thresholds) / 2,
      weight_uniform = theta$weight_uniform,
      alpha = theta$alpha,
      beta = theta$beta
    )
    return(small_circle_monotone_clip(t_values = t_values, values = out, upper_bound = upper_bound))
  }

  coeffs <- uniform_beta_mixture_legendre_coefficients(
    theta = theta,
    l_max = l_max,
    quad_n = quad_n,
    tol = tol
  )$coefficients
  out[active] <- 1 - rotational_projection_cdf_legendre(
    x = thresholds,
    r = r_value,
    coefficients = coeffs
  )
  out <- small_circle_monotone_clip(t_values = t_values, values = out, upper_bound = upper_bound)

  out
}
distance_profile_uniform_beta_mixture_cvm_grid <- function(X, mu, weight_uniform, alpha, beta,
                                                           distance_matrix = NULL,
                                                           l_max = 150L, quad_n = 1000L,
                                                           tol = 1e-10,
                                                           backend = c("r", "cpp")) {
  call_profile_backend(
    .distance_profile_uniform_beta_mixture_cvm_grid_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "distance_profile_uniform_beta_mixture_cvm_grid"
  )
}
.distance_profile_uniform_beta_mixture_cvm_grid_impl <- function(X,
                                                                 mu,
                                                                 weight_uniform,
                                                                 alpha,
                                                                 beta,
                                                                 distance_matrix = NULL,
                                                                 l_max = 150L,
                                                                 quad_n = 1000L,
                                                                 tol = 1e-10) {
  theta <- uniform_beta_mixture_validate_parameters(
    mu = mu,
    weight_uniform = weight_uniform,
    alpha = alpha,
    beta = beta
  )

  X <- jp_normalize_unit_matrix(X, arg_name = "`X`", min_ncol = 3L)
  if (is.null(distance_matrix)) {
    dot_products <- pmin(pmax(X %*% t(X), -1), 1)
    distance_matrix <- acos(dot_products)
  } else {
    distance_matrix <- as.matrix(distance_matrix)
    if (!all(dim(distance_matrix) == c(nrow(X), nrow(X)))) {
      stop("`distance_matrix` must be an n x n matrix compatible with `X`.")
    }
    dot_products <- cos(pmin(pmax(distance_matrix, 0), pi))
  }

  coeffs <- uniform_beta_mixture_legendre_coefficients(
    theta = theta,
    l_max = l_max,
    quad_n = quad_n,
    tol = tol
  )$coefficients
  r_values <- as.numeric(X %*% theta$mu)
  out <- 1 - rotational_projection_cdf_legendre_matrix(
    x_matrix = dot_products,
    r = r_values,
    coefficients = coeffs
  )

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
    out[i, ] <- small_circle_monotone_clip(
      t_values = distance_matrix[i, ],
      values = out[i, ],
      upper_bound = pi
    )
  }
  out
}
