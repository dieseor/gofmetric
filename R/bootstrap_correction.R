
# Trapezoidal integrals of the columns of `integrands` over `grid`, from its
# start to each point of `xout` (constant beyond the grid)
profile_deriv_moments <- function(grid, integrands, xout) {
  increments <- 0.5 * diff(grid) *
    (integrands[-1L, , drop = FALSE] +
       integrands[-nrow(integrands), , drop = FALSE])
  cumulative <- rbind(0, apply(increments, 2L, cumsum))
  matrix(apply(cumulative, 2L, function(y) {
    approx(grid, y, xout, rule = 2L, ties = "ordered")$y
  }), nrow = length(xout))
}
# Profile and derivative set to 0 at the radii `zero` and to 1 and 0 at the
# radii `full`, with the profile clamped to [0, 1]
profile_deriv_finish <- function(F_value, derivative, zero, full) {
  F_value[zero] <- 0
  F_value[full] <- 1
  derivative[zero | full, ] <- 0
  list(F = pmin(pmax(F_value, 0), 1), derivative = derivative)
}
# A_{q-1}(u) / u, by its series for small u
bessel_ratio_over_u <- function(u, q) {
  output <- ifelse(u <= 1e-3, 1 / q - u^2 / (q^2 * (q + 2)),
                   A_q(u, q - 1L) / u)
  if (any(!is.finite(output) | output <= 0)) {
    stop("Could not evaluate a stable scaled-Bessel ratio.")
  }
  output
}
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
  # Integrals over the panels, accumulated from 0 and from pi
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
# Canonical parameter xi = kappa mu of the HvMF law: q, kappa, mu, the mean
# resultant ratio B and the signs of the Minkowski form
hvmf_canonical_state <- function(xi) {
  q <- length(xi) - 1L
  kappa <- sqrt(-hvmf_minkowski_inner_product(xi, xi))
  list(q = q, kappa = kappa, mu = xi / kappa,
       B = hvmf_mean_resultant_ratio(q, kappa), sign = c(-1, rep.int(1, q)))
}
hvmf_canonical_score_matrix <- function(sample, xi) {
  state <- hvmf_canonical_state(xi)
  sweep(sample, 2L, state$B * state$mu) * rep(state$sign, each = nrow(sample))
}
hvmf_canonical_information <- function(xi) {
  state <- hvmf_canonical_state(xi)
  B_over_kappa <- state$B / state$kappa
  B_prime <- state$B^2 - 1 - state$q * state$B / state$kappa
  B_over_kappa * diag(state$sign) +
    (B_over_kappa - B_prime) * tcrossprod(state$sign * state$mu)
}
hvmf_profile_and_deriv_xi <- function(
  omega,
  xi,
  t_values,
  grid_size = 4097L
) {
  state <- hvmf_canonical_state(xi)
  kappa <- state$kappa
  a <- hvmf_minkowski_inner_product(xi, omega)
  if (a > -kappa + 1e-10 * max(1, kappa)) {
    stop("The HvMF center and canonical parameter violate the reverse ",
         "Cauchy--Schwarz inequality.")
  }
  b <- sqrt(profile_deriv_nonnegative_square(
    a^2 - kappa^2,
    scale = max(a^2, kappa^2),
    label = "HvMF b^2"
  ))
  upper <- max(0, t_values[is.finite(t_values)])
  r_grid <- if (upper == 0) c(0, 0) else seq(0, upper, length.out = grid_size)
  density <- hvmf_radial_density(r_grid, q = state$q, kappa = kappa,
                                 chi = asinh(b / kappa))
  sinh_r <- sinh(r_grid)
  D <- sinh_r^2 * bessel_ratio_over_u(b * sinh_r, q = state$q)
  moments <- profile_deriv_moments(
    r_grid, cbind(density, cosh(r_grid) * density, D * density), t_values)
  F_value <- moments[, 1L]
  derivative <- outer(moments[, 2L] + a * moments[, 3L], state$sign * omega) +
    outer(kappa * moments[, 3L] - state$B * F_value, state$sign * state$mu)
  profile_deriv_finish(F_value, derivative, t_values <= 0, t_values == Inf)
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
