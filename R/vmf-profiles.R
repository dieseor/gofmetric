# Mutable caches and numerical constants from utils.R.
vmf_s2_legendre_cache <- new.env(parent = emptyenv())

vmf_s1_angle_density <- function(phi, mu, kappa, log = FALSE) {
  mu <- as.numeric(mu)
  if (length(mu) != 2) {
    stop("`mu` must have length 2 for S^1 computations.")
  }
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
  if (!is.numeric(n_grid) || length(n_grid) != 1 || n_grid < 3) {
    stop("`n_grid` must be an integer >= 3.")
  }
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
  phi_wrapped <- phi %% (2 * pi)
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
theoretical_distance_profile_vmf_s1_chordal <- function(omega, mu, kappa, t_values,
                                                        cdf_object = NULL, cdf_grid_size = 16385,
                                                        backend = c("r", "cpp")) {
  call_profile_backend(
    .theoretical_distance_profile_vmf_s1_chordal_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "theoretical_distance_profile_vmf_s1_chordal"
  )
}
.theoretical_distance_profile_vmf_s1_chordal_impl <- function(omega,
                                                              mu,
                                                              kappa,
                                                              t_values,
                                                              cdf_object = NULL,
                                                              cdf_grid_size = 16385) {
  if (is.matrix(omega)) {
    n <- nrow(omega)
    if (length(t_values) == 1) t_values <- rep(t_values, n)
    stopifnot(length(t_values) == n)
    return(vapply(seq_len(n), function(i) {
      theoretical_distance_profile_vmf_s1_chordal(
        omega = omega[i, ],
        mu = mu,
        kappa = kappa,
        t_values = t_values[i],
        cdf_object = cdf_object,
        cdf_grid_size = cdf_grid_size
      )
    }, numeric(1)))
  }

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
vmf_s2_projected_density <- function(u, omega, mu, kappa, log = FALSE) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  if (length(omega) != 3 || length(mu) != 3) {
    stop("`omega` and `mu` must both have length 3 for S^2 projected densities.")
  }
  omega <- omega / sqrt(sum(omega^2))
  mu <- mu / sqrt(sum(mu^2))

  u <- as.numeric(u)
  out <- rep(if (log) -Inf else 0, length(u))
  valid <- u >= -1 & u <= 1
  if (!any(valid)) {
    return(out)
  }

  m1 <- sum(mu * omega)
  m1 <- pmin(pmax(m1, -1), 1)
  radial_sq <- pmax(0, 1 - u[valid]^2)
  tangential_sq <- max(0, 1 - m1^2)
  lambda <- kappa * sqrt(radial_sq * tangential_sq)

  log_density <- rotasym::c_vMF(p = 3, kappa = kappa, log = TRUE) +
    kappa * m1 * u[valid] -
    rotasym::c_vMF(p = 2, kappa = lambda, log = TRUE)

  out[valid] <- if (log) log_density else exp(log_density)
  out
}
vmf_full_profile_radius <- function(t, distance_type) {
  t >= if (identical(distance_type, "geodesic")) pi else 2
}
distance_profile_vmf_s2_integral <- function(omega, mu, kappa, t_values,
                                             distance_type = "chordal", rel.tol = 1e-8,
                                             abs.tol = 1e-10, subdivisions = 200L,
                                             backend = c("r", "cpp")) {
  call_profile_backend(
    .distance_profile_vmf_s2_integral_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "distance_profile_vmf_s2_integral"
  )
}
.distance_profile_vmf_s2_integral_impl <- function(omega,
                                                   mu,
                                                   kappa,
                                                   t_values,
                                                   distance_type = "chordal",
                                                   rel.tol = 1e-8,
                                                   abs.tol = 1e-10,
                                                   subdivisions = 200L) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  if (length(omega) != 3 || length(mu) != 3) {
    stop("`omega` and `mu` must both have length 3 for S^2 distance profiles.")
  }

  if (is.matrix(omega)) {
    n <- nrow(omega)
    if (length(t_values) == 1) t_values <- rep(t_values, n)
    stopifnot(length(t_values) == n)
    return(vapply(seq_len(n), function(i) {
      distance_profile_vmf_s2_integral(
        omega = omega[i, ],
        mu = mu,
        kappa = kappa,
        t_values = t_values[i],
        distance_type = distance_type,
        rel.tol = rel.tol,
        abs.tol = abs.tol,
        subdivisions = subdivisions
      )
    }, numeric(1)))
  }

  omega <- omega / sqrt(sum(omega^2))
  mu <- mu / sqrt(sum(mu^2))
  distance_type <- match.arg(distance_type, choices = c("chordal", "geodesic"))
  t_values <- as.numeric(t_values)

  vapply(t_values, function(t) {
    if (isTRUE(vmf_full_profile_radius(t, distance_type))) return(1)
    a <- sphere_distance_to_dot_threshold(t, distance_type)
    if (a <= -1) return(1)
    if (a >= 1) return(0)
    integrate(
      f = function(u) vmf_s2_projected_density(u, omega = omega, mu = mu, kappa = kappa),
      lower = a,
      upper = 1,
      rel.tol = rel.tol,
      abs.tol = abs.tol,
      subdivisions = subdivisions
    )$value
  }, numeric(1))
}
vmf_log_normalizing_constant_intrinsic <- function(q, kappa) {
  q <- as.integer(q)
  kappa <- as.numeric(kappa)

  if (length(q) != 1L || !is.finite(q) || q < 1L ||
      length(kappa) == 0L || any(!is.finite(kappa)) || any(kappa < 0)) {
    stop("Invalid vMF dimension or concentration.")
  }

  output <- numeric(length(kappa))
  zero <- kappa == 0

  if (any(zero)) {
    output[zero] <-
      lgamma((q + 1) / 2) -
      log(2) -
      ((q + 1) / 2) * log(pi)
  }

  positive <- !zero
  if (any(positive)) {
    nu <- (q - 1) / 2
    scaled_bessel <- besselI(
      kappa[positive],
      nu = nu,
      expon.scaled = TRUE
    )

    if (any(!is.finite(scaled_bessel)) || any(scaled_bessel <= 0)) {
      stop("Could not evaluate the scaled Bessel function for the vMF normalising constant.")
    }

    output[positive] <-
      nu * log(kappa[positive]) -
      ((q + 1) / 2) * log(2 * pi) -
      log(scaled_bessel) -
      kappa[positive]
  }

  output
}
vmf_projected_density_canonical_state <- function(xi, omega) {
  xi <- as.numeric(xi)
  omega <- as.numeric(omega)
  q <- length(xi) - 1L

  if (q < 2L || length(omega) != length(xi) ||
      any(!is.finite(c(xi, omega)))) {
    stop("The vMF projected density requires finite vectors on S^q with q >= 2.")
  }

  omega_norm <- sqrt(sum(omega^2))
  if (!is.finite(omega_norm) || omega_norm <= 0) {
    stop("`omega` must have strictly positive norm.")
  }
  omega <- omega / omega_norm

  kappa <- sqrt(sum(xi^2))
  a <- sum(xi * omega)
  b_sq <- profile_derivative_nonnegative_square(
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
    log_normalizing_constant =
      vmf_log_normalizing_constant_intrinsic(q, kappa)
  )
}
vmf_projected_density_canonical <- function(s,
                                            xi = NULL,
                                            omega = NULL,
                                            state = NULL) {
  s <- as.numeric(s)
  if (any(!is.finite(s))) {
    stop("The vMF projected density requires finite projection values.")
  }

  if (is.null(state)) {
    if (is.null(xi) || is.null(omega)) {
      stop("Supply either `state` or both `xi` and `omega`.")
    }
    state <- vmf_projected_density_canonical_state(xi = xi, omega = omega)
  }

  q <- state$q
  one_minus_s2 <- pmax(0, 1 - s^2)
  u <- state$b * sqrt(one_minus_s2)

  log_density <- rep.int(-Inf, length(s))
  interior_or_q2 <- one_minus_s2 > 0 | q == 2L

  if (any(interior_or_q2)) {
    power_term <- if (q == 2L) {
      rep.int(0, sum(interior_or_q2))
    } else {
      ((q - 2) / 2) * log(one_minus_s2[interior_or_q2])
    }

    log_density[interior_or_q2] <-
      state$log_normalizing_constant -
      vmf_log_normalizing_constant_intrinsic(
        q = q - 1L,
        kappa = u[interior_or_q2]
      ) +
      state$a * s[interior_or_q2] +
      power_term
  }

  list(
    density = exp(log_density),
    a = state$a,
    b = state$b,
    u = u,
    one_minus_s2 = one_minus_s2,
    omega = state$omega,
    kappa = state$kappa,
    q = q
  )
}
theoretical_distance_profile_vmf <- function(omega, mu, kappa, t_values,
                                             distance_type = "chordal",
                                             backend = c("r", "cpp")) {
  call_profile_backend(
    .theoretical_distance_profile_vmf_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "theoretical_distance_profile_vmf"
  )
}
.theoretical_distance_profile_vmf_impl <- function(omega, mu, kappa, t_values, distance_type = "chordal") {
  # If omega is a matrix, vectorize over rows
  if (is.matrix(omega)) {
    n <- nrow(omega)
    # If t_values is scalar, repeat
    if (length(t_values) == 1) t_values <- rep(t_values, n)
    stopifnot(length(t_values) == n)
    return(sapply(1:n, function(i) {
      theoretical_distance_profile_vmf(omega[i, ], mu, kappa, t_values[i], distance_type)
    }))
  }
  if (length(mu) == 2) {
    if (distance_type == "chordal") {
      return(theoretical_distance_profile_vmf_s1_chordal(
        omega, mu, kappa, t_values
      ))
    }

    t_values <- as.numeric(t_values)
    if (anyNA(t_values)) stop("`t_values` cannot contain missing values.")
    profile <- as.numeric(t_values >= pi)
    inside <- which(t_values > 0 & t_values < pi)
    if (length(inside)) {
      chordal_t <- sqrt(pmax(0, 2 * (1 - cos(t_values[inside]))))
      profile[inside] <- theoretical_distance_profile_vmf_s1_chordal(
        omega, mu, kappa, chordal_t
      )
    }
    return(profile)
  }
  t_values <- as.numeric(t_values)
  if (anyNA(t_values)) stop("`t_values` cannot contain missing values.")
  full <- vmf_full_profile_radius(t_values, distance_type)
  profile <- as.numeric(full)
  inside <- t_values > 0 & !full
  if (!any(inside)) return(profile)

  angle <- t_values[inside]
  if (identical(distance_type, "chordal")) angle <- 2 * asin(angle / 2)
  state <- vmf_projected_density_canonical_state(xi = kappa * mu, omega = omega)
  # s = cos(u) integrates the upper tail and gives a smooth angular integrand.
  density <- function(u) vmf_projected_density_canonical(cos(u), state = state)$density * sin(u)
  profile[inside] <- vapply(angle, function(u) {
    min(1, integrate(density, lower = 0, upper = u,
                     rel.tol = 1e-8, abs.tol = 1e-10)$value)
  }, numeric(1L))
  profile
}
theoretical_distance_profile_vmf_s2_fast <- function(omega, mu, kappa, t_values,
                                                     distance_type = "chordal", rel.tol = 1e-8,
                                                     abs.tol = 1e-10, backend = c("r", "cpp")) {
  call_profile_backend(
    .theoretical_distance_profile_vmf_s2_fast_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "theoretical_distance_profile_vmf_s2_fast"
  )
}
.theoretical_distance_profile_vmf_s2_fast_impl <- function(omega,
                                                           mu,
                                                           kappa,
                                                           t_values,
                                                           distance_type = "chordal",
                                                           rel.tol = 1e-8,
                                                           abs.tol = 1e-10) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  if (length(omega) != 3L || length(mu) != 3L) {
    stop("`omega` and `mu` must both have length 3 for S^2 vMF distance profiles.")
  }

  omega <- omega / sqrt(sum(omega^2))
  mu <- mu / sqrt(sum(mu^2))
  distance_type <- match.arg(distance_type, choices = c("chordal", "geodesic"))
  t_values <- as.numeric(t_values)

  rho <- sum(mu * omega)
  rho <- pmin(pmax(rho, -1), 1)
  tangential_norm <- sqrt(pmax(0, 1 - rho^2))
  log_c3 <- rotasym::c_vMF(p = 3, kappa = kappa, log = TRUE)

  vapply(t_values, function(t) {
    if (isTRUE(vmf_full_profile_radius(t, distance_type))) return(1)
    threshold <- if (identical(distance_type, "chordal")) {
      1 - (t^2) / 2
    } else {
      cos(t)
    }

    if (!is.finite(threshold) || threshold <= -1) {
      return(1)
    }
    if (threshold >= 1) {
      return(0)
    }

    density_u <- function(u) {
      lambda <- kappa * tangential_norm * sqrt(pmax(0, 1 - u^2))
      log_i0 <- ifelse(
        lambda <= 0,
        0,
        log(besselI(lambda, nu = 0, expon.scaled = TRUE)) + lambda
      )
      exp(log_c3 + kappa * rho * u + log(2 * pi) + log_i0)
    }

    cdf_at_threshold <- integrate(
      f = density_u,
      lower = -1 + 1e-8,
      upper = threshold,
      rel.tol = rel.tol,
      abs.tol = abs.tol
    )$value

    1 - cdf_at_threshold
  }, numeric(1))
}
build_vmf_s2_u_grid <- function(n_u = 4097L) {
  n_u <- as.integer(n_u)
  if (!is.finite(n_u) || n_u < 17L || n_u %% 2L != 1L) {
    stop("`n_u` must be an odd integer >= 17.")
  }

  u_grid <- seq(-1, 1, length.out = n_u)
  list(
    u = u_grid,
    du = u_grid[[2]] - u_grid[[1]],
    sqrt_one_minus_u2 = sqrt(pmax(0, 1 - u_grid^2))
  )
}
vmf_s2_projected_density_matrix <- function(rho,
                                            kappa,
                                            u_grid_object) {
  rho <- as.numeric(rho)
  rho <- pmin(pmax(rho, -1), 1)
  n_u <- length(u_grid_object$u)
  n_rho <- length(rho)

  if (n_rho == 0L) {
    return(matrix(0, nrow = n_u, ncol = 0L))
  }

  if (kappa <= 1e-12) {
    return(matrix(0.5, nrow = n_u, ncol = n_rho))
  }

  sqrt_one_minus_rho2 <- sqrt(pmax(0, 1 - rho^2))
  lambda <- kappa * outer(u_grid_object$sqrt_one_minus_u2, sqrt_one_minus_rho2)
  log_i0 <- matrix(0, nrow = n_u, ncol = n_rho)
  positive_lambda <- lambda > 1e-14
  log_i0[positive_lambda] <- log(besselI(
    lambda[positive_lambda],
    nu = 0,
    expon.scaled = TRUE
  )) + lambda[positive_lambda]

  log_sinh_kappa <- kappa + log1p(-exp(-2 * kappa)) - log(2)
  log_const <- log(kappa) - log(2) - log_sinh_kappa
  log_density <- log_const +
    kappa * outer(u_grid_object$u, rho) +
    log_i0

  exp(log_density)
}
build_vmf_s2_projected_cdf_matrix <- function(rho,
                                              kappa,
                                              n_u = 4097L) {
  u_grid_object <- build_vmf_s2_u_grid(n_u)
  density_matrix <- vmf_s2_projected_density_matrix(
    rho = rho,
    kappa = kappa,
    u_grid_object = u_grid_object
  )
  n_u <- nrow(density_matrix)
  n_rho <- ncol(density_matrix)

  if (n_rho == 0L) {
    return(list(
      u = u_grid_object$u,
      cdf = matrix(0, nrow = n_u, ncol = 0L)
    ))
  }

  increments <- 0.5 * (
    density_matrix[-1, , drop = FALSE] +
      density_matrix[-n_u, , drop = FALSE]
  ) * u_grid_object$du
  cdf_matrix <- rbind(rep(0, n_rho), apply(increments, 2, cumsum))
  cdf_matrix <- sweep(cdf_matrix, 2, cdf_matrix[n_u, ], "/", check.margin = FALSE)
  cdf_matrix[n_u, ] <- 1

  list(
    u = u_grid_object$u,
    cdf = cdf_matrix
  )
}
interpolate_vmf_s2_upper_tail <- function(cdf_values,
                                          u_grid,
                                          a_values) {
  a_values <- pmin(pmax(as.numeric(a_values), -1), 1)
  n_u <- length(u_grid)
  if (n_u < 2L) {
    stop("`u_grid` must have length at least 2.")
  }

  du <- u_grid[[2]] - u_grid[[1]]
  scaled_position <- (a_values - u_grid[[1]]) / du
  left_index <- floor(scaled_position) + 1L
  left_index <- pmin(pmax(left_index, 1L), n_u - 1L)
  lambda <- scaled_position - (left_index - 1L)
  lambda <- pmin(pmax(lambda, 0), 1)

  cdf_left <- cdf_values[left_index]
  cdf_right <- cdf_values[left_index + 1L]
  cdf_at_a <- (1 - lambda) * cdf_left + lambda * cdf_right

  cdf_at_a[a_values <= -1] <- 0
  cdf_at_a[a_values >= 1] <- 1
  1 - cdf_at_a
}
distance_profile_vmf_s2_grid <- function(omega_grid, mu, kappa, t_grid,
                                         distance_type = "geodesic", n_u = 4097L,
                                         backend = c("r", "cpp")) {
  call_profile_backend(
    .distance_profile_vmf_s2_grid_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "distance_profile_vmf_s2_grid"
  )
}
.distance_profile_vmf_s2_grid_impl <- function(omega_grid,
                                               mu,
                                               kappa,
                                               t_grid,
                                               distance_type = "geodesic",
                                               n_u = 4097L) {
  omega_grid <- as.matrix(omega_grid)
  mu <- as.numeric(mu)

  if (ncol(omega_grid) != 3L || length(mu) != 3L) {
    stop("`omega_grid` must have 3 columns and `mu` must have length 3.")
  }

  omega_norms <- sqrt(rowSums(omega_grid^2))
  if (any(omega_norms <= 0)) {
    stop("`omega_grid` must contain nonzero rows.")
  }
  omega_grid <- omega_grid / omega_norms
  mu <- mu / sqrt(sum(mu^2))
  distance_type <- match.arg(distance_type, choices = c("chordal", "geodesic"))
  t_grid <- as.numeric(t_grid)

  rho <- as.numeric(omega_grid %*% mu)
  cdf_object <- build_vmf_s2_projected_cdf_matrix(
    rho = rho,
    kappa = kappa,
    n_u = n_u
  )
  full <- vmf_full_profile_radius(t_grid, distance_type)
  a_values <- rep.int(-1, length(t_grid))
  a_values[!full] <- if (identical(distance_type, "geodesic")) {
    cos(t_grid[!full])
  } else {
    1 - (t_grid[!full]^2) / 2
  }
  a_values <- pmin(pmax(a_values, -1), 1)

  output <- t(vapply(seq_along(rho), function(i) {
    interpolate_vmf_s2_upper_tail(
      cdf_values = cdf_object$cdf[, i],
      u_grid = cdf_object$u,
      a_values = a_values
    )
  }, numeric(length(t_grid))))

  output[, t_grid <= 0] <- 0
  output[, full] <- 1

  output
}
vmf_s2_legendre_coefficients <- function(kappa, l_max) {
  kappa <- as.numeric(kappa)
  l_max <- as.integer(l_max)

  if (length(kappa) != 1L || !is.finite(kappa) || kappa < 0) {
    stop("`kappa` must be a finite nonnegative scalar.")
  }
  if (length(l_max) != 1L || !is.finite(l_max) || l_max < 0L) {
    stop("`l_max` must be a nonnegative integer.")
  }

  key <- paste0(formatC(kappa, digits = 17, format = "fg"), "::", l_max)
  if (exists(key, envir = vmf_s2_legendre_cache, inherits = FALSE)) {
    return(get(key, envir = vmf_s2_legendre_cache, inherits = FALSE))
  }

  coeffs <- numeric(l_max + 1L)
  coeffs[[1L]] <- 1
  if (l_max > 0L && kappa > 0) {
    ell <- 0:l_max
    ive <- besselI(kappa, nu = ell + 0.5, expon.scaled = TRUE)
    i_ell <- sqrt(pi / (2 * kappa)) * exp(kappa) * ive
    coeffs <- (kappa / sinh(kappa)) * (2 * ell + 1) * i_ell
    coeffs[[1L]] <- 1
  }

  assign(key, coeffs, envir = vmf_s2_legendre_cache)
  coeffs
}
select_vmf_s2_legendre_l_max <- function(kappa,
                                         tail_tol = 1e-10,
                                         min_l = 10L,
                                         max_l = 200L,
                                         tail_length = 5L) {
  kappa <- as.numeric(kappa)
  tail_tol <- as.numeric(tail_tol)
  min_l <- as.integer(min_l)
  max_l <- as.integer(max_l)
  tail_length <- as.integer(tail_length)

  if (length(kappa) != 1L || !is.finite(kappa) || kappa < 0) {
    stop("`kappa` must be a finite nonnegative scalar.")
  }
  if (length(tail_tol) != 1L || !is.finite(tail_tol) || tail_tol <= 0) {
    stop("`tail_tol` must be a strictly positive scalar.")
  }
  if (length(min_l) != 1L || !is.finite(min_l) || min_l < 0L) {
    stop("`min_l` must be a nonnegative integer.")
  }
  if (length(max_l) != 1L || !is.finite(max_l) || max_l < min_l) {
    stop("`max_l` must be an integer not smaller than `min_l`.")
  }
  if (length(tail_length) != 1L || !is.finite(tail_length) || tail_length < 1L) {
    stop("`tail_length` must be a strictly positive integer.")
  }

  coeffs <- vmf_s2_legendre_coefficients(kappa = kappa, l_max = max_l + tail_length)
  abs_coeffs <- abs(coeffs)

  for (l_max_candidate in min_l:max_l) {
    tail_idx <- (l_max_candidate + 2L):(l_max_candidate + tail_length + 1L)
    if (max(abs_coeffs[tail_idx]) <= tail_tol) {
      return(l_max_candidate)
    }
  }

  max_l
}
distance_profile_vmf_s2_legendre <- function(omega, mu, kappa, t_values,
                                             distance_type = "geodesic", l_max = NULL,
                                             tail_tol = 1e-10, backend = c("r", "cpp")) {
  call_profile_backend(
    .distance_profile_vmf_s2_legendre_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "distance_profile_vmf_s2_legendre"
  )
}
.distance_profile_vmf_s2_legendre_impl <- function(omega,
                                                   mu,
                                                   kappa,
                                                   t_values,
                                                   distance_type = "geodesic",
                                                   l_max = NULL,
                                                   tail_tol = 1e-10) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  if (length(omega) != 3L || length(mu) != 3L) {
    stop("`omega` and `mu` must both have length 3 for S^2 Legendre vMF distance profiles.")
  }

  omega <- omega / sqrt(sum(omega^2))
  mu <- mu / sqrt(sum(mu^2))
  distance_type <- match.arg(distance_type, choices = c("chordal", "geodesic"))
  if (is.null(l_max)) {
    l_max <- select_vmf_s2_legendre_l_max(kappa = kappa, tail_tol = tail_tol)
  }
  coeffs <- vmf_s2_legendre_coefficients(kappa = kappa, l_max = l_max)

  rotational_profile_legendre(
    t = t_values,
    omega = omega,
    mu = mu,
    coeffs = coeffs,
    Lmax = l_max,
    distance_type = distance_type
  )
}
distance_profile_vmf_s2_legendre_grid <- function(omega_grid, mu, kappa, t_grid,
                                                  distance_type = "geodesic", l_max = NULL,
                                                  tail_tol = 1e-10, backend = c("r", "cpp")) {
  call_profile_backend(
    .distance_profile_vmf_s2_legendre_grid_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "distance_profile_vmf_s2_legendre_grid"
  )
}
.distance_profile_vmf_s2_legendre_grid_impl <- function(omega_grid,
                                                        mu,
                                                        kappa,
                                                        t_grid,
                                                        distance_type = "geodesic",
                                                        l_max = NULL,
                                                        tail_tol = 1e-10) {
  omega_grid <- as.matrix(omega_grid)
  mu <- as.numeric(mu)
  if (ncol(omega_grid) != 3L || length(mu) != 3L) {
    stop("`omega_grid` must have 3 columns and `mu` must have length 3.")
  }

  omega_norms <- sqrt(rowSums(omega_grid^2))
  if (any(omega_norms <= 0)) {
    stop("`omega_grid` must contain nonzero rows.")
  }
  omega_grid <- omega_grid / omega_norms
  mu <- mu / sqrt(sum(mu^2))
  distance_type <- match.arg(distance_type, choices = c("chordal", "geodesic"))
  if (is.null(l_max)) {
    l_max <- select_vmf_s2_legendre_l_max(kappa = kappa, tail_tol = tail_tol)
  }
  coeffs <- vmf_s2_legendre_coefficients(kappa = kappa, l_max = l_max)

  rotational_profile_matrix_legendre(
    t_grid = t_grid,
    omega_grid = omega_grid,
    mu = mu,
    coeffs = coeffs,
    Lmax = l_max,
    distance_type = distance_type
  )
}
distance_profile_vmf_s2_legendre_cvm_grid <- function(X, mu, kappa, l_max = NULL,
                                                      tail_tol = 1e-10,
                                                      backend = c("r", "cpp")) {
  call_profile_backend(
    .distance_profile_vmf_s2_legendre_cvm_grid_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "distance_profile_vmf_s2_legendre_cvm_grid"
  )
}
.distance_profile_vmf_s2_legendre_cvm_grid_impl <- function(X,
                                                            mu,
                                                            kappa,
                                                            l_max = NULL,
                                                            tail_tol = 1e-10) {
  X <- as.matrix(X)
  mu <- as.numeric(mu)

  if (ncol(X) != 3L || length(mu) != 3L) {
    stop("`X` must have 3 columns and `mu` must have length 3.")
  }

  X_norms <- sqrt(rowSums(X^2))
  if (any(X_norms <= 0)) {
    stop("`X` must contain nonzero rows.")
  }
  X <- X / X_norms
  mu <- mu / sqrt(sum(mu^2))
  if (is.null(l_max)) {
    l_max <- select_vmf_s2_legendre_l_max(kappa = kappa, tail_tol = tail_tol)
  }
  coeffs <- vmf_s2_legendre_coefficients(kappa = kappa, l_max = l_max)
  dot_products <- pmin(pmax(X %*% t(X), -1), 1)
  r_values <- as.numeric(X %*% mu)

  1 - small_circle_projection_cdf_legendre_matrix(
    x_matrix = dot_products,
    r = r_values,
    coefficients = coeffs
  )
}
distance_profile_vmf_s2_cvm_grid <- function(X, mu, kappa, n_u = 4097L,
                                             backend = c("r", "cpp")) {
  call_profile_backend(
    .distance_profile_vmf_s2_cvm_grid_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "distance_profile_vmf_s2_cvm_grid"
  )
}
.distance_profile_vmf_s2_cvm_grid_impl <- function(X,
                                                   mu,
                                                   kappa,
                                                   n_u = 4097L) {
  X <- as.matrix(X)
  mu <- as.numeric(mu)

  if (ncol(X) != 3L || length(mu) != 3L) {
    stop("`X` must have 3 columns and `mu` must have length 3.")
  }

  X_norms <- sqrt(rowSums(X^2))
  if (any(X_norms <= 0)) {
    stop("`X` must contain nonzero rows.")
  }
  X <- X / X_norms
  mu <- mu / sqrt(sum(mu^2))

  rho <- as.numeric(X %*% mu)
  a_matrix <- X %*% t(X)
  a_matrix <- pmin(pmax(a_matrix, -1), 1)

  cdf_object <- build_vmf_s2_projected_cdf_matrix(
    rho = rho,
    kappa = kappa,
    n_u = n_u
  )

  t(vapply(seq_along(rho), function(i) {
    interpolate_vmf_s2_upper_tail(
      cdf_values = cdf_object$cdf[, i],
      u_grid = cdf_object$u,
      a_values = a_matrix[i, ]
    )
  }, numeric(nrow(X))))
}
validate_vmf_s2_grid_profile <- function(n_checks = 200,
                                         kappa_values = c(0.5, 2, 5),
                                         n_u = 4097L,
                                         distance_type = "geodesic",
                                         seed = 1) {
  if (!is.null(seed)) {
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
    set.seed(seed)
  }
  errors <- numeric(0)

  for (kappa in kappa_values) {
    mu <- stats::rnorm(3)
    mu <- mu / sqrt(sum(mu^2))
    omega_grid <- matrix(stats::rnorm(n_checks * 3), ncol = 3)
    omega_grid <- omega_grid / sqrt(rowSums(omega_grid^2))
    t_max <- if (identical(distance_type, "geodesic")) pi else 2
    t_grid <- stats::runif(n_checks, 0, t_max)

    fast_matrix <- distance_profile_vmf_s2_grid(
      omega_grid = omega_grid,
      mu = mu,
      kappa = kappa,
      t_grid = t_grid,
      distance_type = distance_type,
      n_u = n_u
    )
    fast_values <- diag(fast_matrix)
    exact_values <- vapply(seq_len(n_checks), function(i) {
      distance_profile_vmf_s2_integral(
        omega = omega_grid[i, ],
        mu = mu,
        kappa = kappa,
        t_values = t_grid[i],
        distance_type = distance_type
      )
    }, numeric(1))

    errors <- c(errors, abs(fast_values - exact_values))
  }

  c(
    max_error = max(errors),
    mean_error = mean(errors),
    q95_error = unname(stats::quantile(errors, probs = 0.95, names = FALSE, type = 8))
  )
}
