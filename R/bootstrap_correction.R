
profile_deriv_cumtrapz <- function(grid, integrands) {
  increments <- 0.5 * diff(grid) *
    (integrands[-1L, , drop = FALSE] +
       integrands[-nrow(integrands), , drop = FALSE])
  rbind(0, apply(increments, 2L, cumsum))
}
profile_deriv_interpolate_columns <- function(grid, cumulative, xout) {
  matrix(apply(cumulative, 2L, function(y) {
    approx(grid, y, xout, rule = 2L, ties = "ordered")$y
  }), nrow = length(xout))
}
bessel_ratio_over_u <- function(u, q) {
  u <- as.numeric(u)
  if (any(!is.finite(u)) || any(u < 0)) {
    stop("Bessel-ratio arguments must be finite and nonnegative.")
  }

  output <- numeric(length(u))
  small <- u <= 1e-3
  if (any(small)) {
    u2 <- u[small]^2
    output[small] <- 1 / q - u2 / (q^2 * (q + 2))
  }
  if (any(!small)) {
    u_regular <- u[!small]
    numerator <- besselI(
      u_regular,
      nu = q / 2,
      expon.scaled = TRUE
    )
    denominator <- besselI(
      u_regular,
      nu = q / 2 - 1,
      expon.scaled = TRUE
    )
    ratio <- numerator / denominator
    if (any(!is.finite(ratio)) || any(ratio <= 0)) {
      stop("Could not evaluate a stable scaled-Bessel ratio.")
    }
    output[!small] <- ratio / u_regular
  }
  output
}
vmf_s1_deriv_table_xi <- function(omega, xi, grid_size) {
  omega <- as.numeric(omega)
  xi <- as.numeric(xi)
  omega <- omega / sqrt(sum(omega^2))
  tangent <- c(-omega[2L], omega[1L])
  kappa <- sqrt(sum(xi^2))
  normalizer <- 2 * pi * besselI(kappa, nu = 0, expon.scaled = TRUE)
  if (!is.finite(normalizer) || normalizer <= 0) {
    stop("Could not evaluate the scaled Bessel function for the circular vMF ",
         "derivative.")
  }
  a <- sum(xi * omega)
  b <- sum(xi * tangent)
  mean_angle <- atan2(b, a)
  mean_basis <- if (kappa > 0) (A_q(kappa, 1L) / kappa) * c(a, b) else c(0, 0)

  # The angular scale near the mode is O(kappa^(-1/2)).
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
  panels <- integrate_panels(grid[-grid_size], grid[-1L])
  reverse_order <- rev(seq_len(nrow(panels)))
  list(q = 1L, grid = grid, integrate_panels = integrate_panels,
       left = rbind(0, apply(panels, 2L, cumsum)),
       right = rbind(apply(panels[reverse_order, , drop = FALSE], 2L, cumsum)[reverse_order, ], 0),
       basis = rbind(omega, tangent))
}

evaluate_vmf_s1_deriv_table_xi <- function(table, t_values, distance_type) {
  diameter <- sphere_diameter(distance_type)
  cdf <- as.numeric(t_values >= diameter)
  derivative <- matrix(
    0,
    nrow = length(t_values),
    ncol = 2L
  )
  inside <- t_values > 0 & t_values < diameter
  if (any(inside)) {
    t <- t_values[inside]
    u <- if (distance_type == "geodesic") t else s1_chordal_half_width(t)
    i <- pmin(findInterval(u, table$grid), length(table$grid) - 1L)
    integral <- table$left[i, , drop = FALSE] + table$integrate_panels(
      table$grid[i], u)
    use_tail <- integral[, 1L] > 0.5
    if (any(use_tail)) {
      right <- i[use_tail] + 1L
      tail <- table$right[right, , drop = FALSE] +
        table$integrate_panels(u[use_tail], table$grid[right])
      # The integral of the score over the full circle is zero.
      integral[use_tail, ] <- cbind(1 - tail[, 1L], -tail[, -1L, drop = FALSE])
    }
    cdf[inside] <- integral[, 1L]
    derivative[inside, ] <- integral[, -1L, drop = FALSE] %*% table$basis
  }
  list(F = cdf, derivative = derivative)
}

vmf_profile_deriv_table_xi <- function(omega, xi, grid_size) {
  grid_size <- as.integer(grid_size)
  if (length(xi) == 2L) {
    return(vmf_s1_deriv_table_xi(omega, xi, grid_size))
  }
  s_grid <- seq(-1, 1, length.out = grid_size)
  projected <- vmf_projected_density_canonical(s_grid, xi = xi, omega = omega)
  ratio_over_u <- bessel_ratio_over_u(
    projected$u,
    q = projected$q
  )
  C <- projected$one_minus_s2 * ratio_over_u
  integrands <- cbind(
    F = projected$density,
    M1 = s_grid * projected$density,
    MC = C * projected$density
  )
  cumulative <- profile_deriv_cumtrapz(s_grid, integrands)

  list(
    grid = s_grid,
    cumulative = cumulative,
    a = projected$a,
    omega = projected$omega,
    kappa = projected$kappa,
    mu = if (projected$kappa > 0) {
      as.numeric(xi) / projected$kappa
    } else {
      default_unit_vector(projected$q + 1L)
    },
    q = projected$q
  )
}
vmf_profile_and_deriv_xi <- function(
  omega,
  xi,
  t_values,
  distance_type = c("geodesic", "chordal"),
  grid_size = 4097L
) {
  distance_type <- match.arg(distance_type)
  t_values <- as.numeric(t_values)
  table <- vmf_profile_deriv_table_xi(
    omega = omega,
    xi = xi,
    grid_size = grid_size
  )
  if (table$q == 1L) {
    return(evaluate_vmf_s1_deriv_table_xi(table, t_values, distance_type))
  }
  below <- t_values <= 0
  full <- t_values >= sphere_diameter(distance_type)
  interior <- !below & !full
  threshold <- rep.int(1, length(t_values))
  threshold[full] <- -1
  threshold[interior] <- sphere_distance_to_dot_threshold(t_values[interior],
                                                          distance_type)
  lower_moments <- profile_deriv_interpolate_columns(
    table$grid,
    table$cumulative,
    threshold
  )
  totals <- table$cumulative[nrow(table$cumulative), ]
  upper_moments <- matrix(
    totals,
    nrow = nrow(lower_moments),
    ncol = length(totals),
    byrow = TRUE
  ) - lower_moments
  F_value <- upper_moments[, 1L]
  M1 <- upper_moments[, 2L]
  MC <- upper_moments[, 3L]
  A_value <- A_q(table$kappa, table$q)
  derivative <- outer(M1 - table$a * MC, table$omega) +
    outer(table$kappa * MC - A_value * F_value, table$mu)

  if (any(below)) {
    F_value[below] <- 0
    derivative[below, ] <- 0
  }
  if (any(full)) {
    F_value[full] <- 1
    derivative[full, ] <- 0
  }

  list(
    F = pmin(pmax(F_value, 0), 1),
    derivative = derivative
  )
}
hvmf_canonical_score_matrix <- function(sample, xi) {
  xi <- as.numeric(xi)
  q <- length(xi) - 1L
  kappa_sq <- -hvmf_minkowski_inner_product(xi, xi)
  kappa <- sqrt(kappa_sq)
  mu <- xi / kappa
  B_value <- hvmf_mean_resultant_ratio(q, kappa)
  score <- sweep(sample, 2L, B_value * mu, "-")
  score[, 1L] <- -score[, 1L]
  score
}
hvmf_canonical_information <- function(xi) {
  xi <- as.numeric(xi)
  q <- length(xi) - 1L
  kappa_sq <- -hvmf_minkowski_inner_product(xi, xi)
  kappa <- sqrt(kappa_sq)
  mu <- xi / kappa
  J <- diag(c(-1, rep.int(1, q)))
  J_mu <- drop(J %*% mu)
  B_value <- hvmf_mean_resultant_ratio(q, kappa)
  B_prime <- B_value^2 - 1 - q * B_value / kappa
  information <- (B_value / kappa) * J +
    (B_value / kappa - B_prime) * tcrossprod(J_mu)
  (information + t(information)) / 2
}
hvmf_profile_deriv_table_xi <- function(omega, xi, upper, grid_size) {
  omega <- as.numeric(omega)
  xi <- as.numeric(xi)
  q <- length(xi) - 1L
  grid_size <- as.integer(grid_size)
  upper <- as.numeric(upper)
  kappa_sq <- -hvmf_minkowski_inner_product(xi, xi)
  kappa <- sqrt(kappa_sq)
  mu <- xi / kappa
  a <- hvmf_minkowski_inner_product(xi, omega)
  if (a > -kappa + 1e-10 * max(1, kappa)) {
    stop("The HvMF center and canonical parameter violate the reverse ",
         "Cauchy--Schwarz inequality.")
  }
  b_sq <- profile_deriv_nonnegative_square(
    a^2 - kappa^2,
    scale = max(a^2, kappa^2),
    label = "HvMF b^2"
  )
  b <- sqrt(b_sq)
  chi <- asinh(b / kappa)
  r_grid <- if (upper == 0) c(0, 0) else seq(0, upper, length.out = grid_size)
  density <- hvmf_radial_density(
    r_grid,
    q = q,
    kappa = kappa,
    chi = chi
  )
  sinh_r <- sinh(r_grid)
  u <- b * sinh_r
  D <- sinh_r^2 * bessel_ratio_over_u(u, q = q)
  integrands <- cbind(
    F = density,
    N1 = cosh(r_grid) * density,
    ND = D * density
  )
  cumulative <- profile_deriv_cumtrapz(r_grid, integrands)

  list(
    grid = r_grid,
    cumulative = cumulative,
    a = a,
    b = b,
    omega = omega,
    kappa = kappa,
    mu = mu,
    q = q
  )
}
hvmf_profile_and_deriv_xi <- function(
  omega,
  xi,
  t_values,
  grid_size = 4097L
) {
  t_values <- as.numeric(t_values)
  finite_values <- t_values[is.finite(t_values)]
  upper <- if (length(finite_values)) max(finite_values) else 0
  table <- hvmf_profile_deriv_table_xi(
    omega = omega,
    xi = xi,
    upper = upper,
    grid_size = grid_size
  )
  moments <- profile_deriv_interpolate_columns(
    table$grid,
    table$cumulative,
    pmin(t_values, max(table$grid))
  )
  F_value <- moments[, 1L]
  N1 <- moments[, 2L]
  ND <- moments[, 3L]
  B_value <- hvmf_mean_resultant_ratio(table$q, table$kappa)
  J_omega <- table$omega
  J_omega[[1L]] <- -J_omega[[1L]]
  J_mu <- table$mu
  J_mu[[1L]] <- -J_mu[[1L]]

  if (table$b == 0) {
    derivative <- outer(N1 - B_value * F_value, J_mu)
  } else {
    derivative <- outer(N1 + table$a * ND, J_omega) +
      outer(table$kappa * ND - B_value * F_value, J_mu)
  }
  at_zero <- t_values == 0
  at_infinity <- is.infinite(t_values) & t_values > 0
  if (any(at_zero)) {
    F_value[at_zero] <- 0
    derivative[at_zero, ] <- 0
  }
  if (any(at_infinity)) {
    F_value[at_infinity] <- 1
    derivative[at_infinity, ] <- 0
  }

  list(
    F = pmin(pmax(F_value, 0), 1),
    derivative = derivative
  )
}
# Auxiliary sample of score Monte Carlo: control$derivative_mc_size draws
# (default `size`) by `draw(size)`, with control$derivative_mc_seed if given;
# the caller's RNG state is restored afterwards
draw_derivative_sample <- function(control, size, draw) {
  size <- as.integer(control$derivative_mc_size %||% size)
  seed <- control$derivative_mc_seed
  if (!is.null(seed)) {
    seed <- as.integer(seed)
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
    set.seed(seed)
  }
  list(aux_sample = draw(size), derivative_mc_size = size,
       derivative_mc_seed = seed)
}
# Stop unless Vhat is finite, positive definite and well conditioned: its
# reciprocal condition number must exceed 1e-12, to retain about four
# significant digits in double precision
check_fast_vhat <- function(Vhat, label) {
  if (any(!is.finite(Vhat))) {
    stop("The ", label, " produced a non-finite Vhat.", call. = FALSE)
  }
  min_eigenvalue <- min(eigen((Vhat + t(Vhat)) / 2, symmetric = TRUE,
                              only.values = TRUE)$values)
  rcond_value <- rcond(Vhat)
  if (min_eigenvalue <= 0 || rcond_value <= 1e-12) {
    stop(sprintf(paste("The %s produced a singular, indefinite or",
                       "ill-conditioned Vhat: min_eigenvalue = %.6e,",
                       "rcond = %.6e."),
                 label, min_eigenvalue, rcond_value), call. = FALSE)
  }
}
# Score Monte Carlo preparation: the profile derivative is
# E[1{d(omega, X) <= t} psi(X)] under the fitted model, estimated with an
# auxiliary sample that also estimates Vhat = E[psi psi'] when not given
prep_fast_score_model <- function(data, control, score_matrix_fn, sample_fn,
                                  Vhat = NULL,
                                  vhat_method = "score_outer_product",
                                  default_mc_size = 1000L) {
  S_obs <- as.matrix(score_matrix_fn(data))
  aux <- draw_derivative_sample(control, default_mc_size, sample_fn)
  Psi_aux <- as.matrix(score_matrix_fn(aux$aux_sample))
  Vhat <- Vhat %||% (crossprod(Psi_aux) / nrow(Psi_aux))
  check_fast_vhat(Vhat, "fast multiplier preparation")
  c(aux, list(S_obs = S_obs, Vhat = Vhat, Psi_aux = Psi_aux,
              vhat_method = vhat_method))
}

profile_deriv_nonnegative_square <- function(value, scale, label) {
  if (!is.finite(value)) {
    stop(sprintf("The computed %s is not finite.", label))
  }
  if (value < -1e-10 * max(1, abs(scale))) {
    stop(sprintf(paste("The computed %s = %.17g is substantially negative;",
                       "the supplied parameters are incompatible."),
                 label, value))
  }
  max(value, 0)
}
