
profile_derivative_cumtrapz <- function(grid, integrands) {
  grid <- as.numeric(grid)
  integrands <- as.matrix(integrands)
  if (length(grid) != nrow(integrands) || length(grid) < 2L) {
    stop("The quadrature grid and integrands have incompatible dimensions.")
  }
  increments <- 0.5 * diff(grid) *
    (integrands[-1L, , drop = FALSE] +
       integrands[-nrow(integrands), , drop = FALSE])
  rbind(rep.int(0, ncol(integrands)), apply(increments, 2L, cumsum))
}
profile_derivative_interpolate_columns <- function(grid, cumulative, xout) {
  grid <- as.numeric(grid)
  cumulative <- as.matrix(cumulative)
  xout <- as.numeric(xout)
  values <- vapply(seq_len(ncol(cumulative)), function(j) {
    stats::approx(
      x = grid,
      y = cumulative[, j],
      xout = xout,
      rule = 2L,
      ties = "ordered"
    )$y
  }, numeric(length(xout)))
  matrix(
    values,
    nrow = length(xout),
    ncol = ncol(cumulative),
    dimnames = list(NULL, colnames(cumulative))
  )
}
profile_derivative_bessel_ratio_over_argument <- function(u, q) {
  u <- as.numeric(u)
  q <- as.integer(q)
  if (length(q) != 1L || !is.finite(q) || q < 2L) {
    stop("`q` must be an integer of at least two.")
  }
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
    numerator <- besselI(u_regular, nu = q / 2, expon.scaled = TRUE)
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
vmf_s1_derivative_table_xi <- function(omega, xi, grid_size) {
  omega <- as.numeric(omega)
  xi <- as.numeric(xi)
  if (length(omega) != 2L || any(!is.finite(c(omega, xi)))) {
    stop("The circular vMF derivative requires finite vectors in R^2.")
  }
  norm_omega <- sqrt(sum(omega^2))
  if (!is.finite(norm_omega) || norm_omega <= 0) {
    stop("`omega` must have strictly positive norm.")
  }
  omega <- omega / norm_omega
  tangent <- c(-omega[2L], omega[1L])
  kappa <- sqrt(sum(xi^2))
  normalizer <- 2 * pi * besselI(kappa, nu = 0, expon.scaled = TRUE)
  if (!is.finite(normalizer) || normalizer <= 0) {
    stop("Could not evaluate the scaled Bessel function for the circular vMF derivative.")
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
  rule <- rotational_gauss_legendre(8L)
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
    cbind(panel_sum(weighted),
          panel_sum(weighted * (cos(u) - mean_basis[1L])),
          panel_sum(weighted * (tangent_mean - mean_basis[2L])))
  }
  panels <- integrate_panels(grid[-grid_size], grid[-1L])
  reverse_order <- rev(seq_len(nrow(panels)))
  list(q = 1L, grid = grid, integrate_panels = integrate_panels,
       left = rbind(0, apply(panels, 2L, cumsum)),
       right = rbind(apply(panels[reverse_order, , drop = FALSE], 2L, cumsum)[reverse_order, ], 0),
       basis = rbind(omega, tangent))
}

evaluate_vmf_s1_derivative_table_xi <- function(table, t_values, distance_type) {
  diameter <- if (distance_type == "geodesic") pi else 2
  F <- as.numeric(t_values >= diameter)
  derivative <- matrix(0, nrow = length(t_values), ncol = 2L)
  inside <- t_values > 0 & t_values < diameter
  if (any(inside)) {
    t <- t_values[inside]
    u <- if (distance_type == "geodesic") t else s1_chordal_half_width(t)
    i <- pmin(findInterval(u, table$grid), length(table$grid) - 1L)
    integral <- table$left[i, , drop = FALSE] + table$integrate_panels(table$grid[i], u)
    use_tail <- integral[, 1L] > 0.5
    if (any(use_tail)) {
      right <- i[use_tail] + 1L
      tail <- table$right[right, , drop = FALSE] +
        table$integrate_panels(u[use_tail], table$grid[right])
      # The integral of the score over the full circle is zero.
      integral[use_tail, ] <- cbind(1 - tail[, 1L], -tail[, -1L, drop = FALSE])
    }
    F[inside] <- integral[, 1L]
    derivative[inside, ] <- integral[, -1L, drop = FALSE] %*% table$basis
  }
  list(F = F, derivative = derivative, table = table)
}

vmf_profile_derivative_table_xi <- function(omega,
                                            xi,
                                            grid_size = 4097L) {
  grid_size <- as.integer(grid_size)
  if (!is.finite(grid_size) || grid_size < 17L || grid_size %% 2L != 1L) {
    stop("The vMF derivative grid size must be an odd integer of at least 17.")
  }
  if (length(xi) == 2L) {
    return(vmf_s1_derivative_table_xi(omega, xi, grid_size))
  }
  s_grid <- seq(-1, 1, length.out = grid_size)
  projected <- vmf_projected_density_canonical(s_grid, xi = xi, omega = omega)
  ratio_over_u <- profile_derivative_bessel_ratio_over_argument(
    projected$u,
    q = projected$q
  )
  C <- projected$one_minus_s2 * ratio_over_u
  integrands <- cbind(
    F = projected$density,
    M1 = s_grid * projected$density,
    MC = C * projected$density
  )
  cumulative <- profile_derivative_cumtrapz(s_grid, integrands)
  colnames(cumulative) <- colnames(integrands)

  list(
    grid = s_grid,
    cumulative = cumulative,
    a = projected$a,
    b = projected$b,
    omega = projected$omega,
    xi = as.numeric(xi),
    kappa = projected$kappa,
    mu = if (projected$kappa > 0) {
      as.numeric(xi) / projected$kappa
    } else {
      c(1, rep.int(0, projected$q))
    },
    q = projected$q,
    density = projected$density,
    C = C
  )
}
vmf_profile_and_derivative_xi <- function(omega,
                                          xi,
                                          t_values,
                                          distance_type = c("geodesic", "chordal"),
                                          grid_size = 4097L,
                                          table = NULL) {
  distance_type <- match.arg(distance_type)
  t_values <- as.numeric(t_values)
  if (any(is.na(t_values))) {
    stop("`t_values` cannot contain missing values.")
  }
  if (is.null(table)) {
    table <- vmf_profile_derivative_table_xi(
      omega = omega,
      xi = xi,
      grid_size = grid_size
    )
  }
  if (table$q == 1L) {
    return(evaluate_vmf_s1_derivative_table_xi(table, t_values, distance_type))
  }
  below <- t_values <= 0
  full <- vmf_full_profile_radius(t_values, distance_type)
  interior <- !below & !full
  threshold <- rep.int(1, length(t_values))
  threshold[full] <- -1
  threshold[interior] <- if (identical(distance_type, "geodesic")) {
    cos(t_values[interior])
  } else {
    1 - t_values[interior]^2 / 2
  }
  threshold <- pmin(pmax(threshold, -1), 1)
  lower_moments <- profile_derivative_interpolate_columns(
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
  A_value <- if (table$kappa == 0) 0 else A_q(table$kappa, table$q)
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
    derivative = derivative,
    M1 = M1,
    MC = MC,
    table = table
  )
}
hvmf_canonical_score_matrix <- function(sample, xi) {
  sample <- normalize_hvmf_hq_data(sample)
  xi <- as.numeric(xi)
  q <- length(xi) - 1L
  if (ncol(sample) != length(xi)) {
    stop("The HvMF sample and canonical parameter have incompatible dimensions.")
  }
  kappa_sq <- -hvmf_minkowski_inner_product(xi, xi)
  if (!is.finite(kappa_sq) || kappa_sq <= 0 || xi[[1L]] <= 0) {
    stop("HvMF `xi` must lie in the future timelike cone.")
  }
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
  if (!is.finite(kappa_sq) || kappa_sq <= 0 || xi[[1L]] <= 0) {
    stop("HvMF `xi` must lie in the future timelike cone.")
  }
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
hvmf_profile_derivative_table_xi <- function(omega,
                                             xi,
                                             upper,
                                             grid_size = 4097L) {
  omega <- as.numeric(omega)
  xi <- as.numeric(xi)
  q <- length(xi) - 1L
  grid_size <- as.integer(grid_size)
  upper <- as.numeric(upper)
  if (q < 2L || length(omega) != length(xi)) {
    stop("Deterministic HvMF derivatives require vectors in R^(q+1), q >= 2.")
  }
  if (length(upper) != 1L || !is.finite(upper) || upper < 0) {
    stop("The HvMF derivative-table upper endpoint must be finite and nonnegative.")
  }
  if (!is.finite(grid_size) || grid_size < 3L) {
    stop("The HvMF derivative grid size must be an integer of at least three.")
  }
  normalize_hvmf_hq_data(omega, q = q)
  kappa_sq <- -hvmf_minkowski_inner_product(xi, xi)
  if (!is.finite(kappa_sq) || kappa_sq <= 0 || xi[[1L]] <= 0) {
    stop("HvMF `xi` must lie in the future timelike cone.")
  }
  kappa <- sqrt(kappa_sq)
  mu <- xi / kappa
  normalize_hvmf_hq_data(mu, q = q)
  a <- hvmf_minkowski_inner_product(xi, omega)
  if (a > -kappa + 1e-10 * max(1, kappa)) {
    stop("The HvMF center and canonical parameter violate the reverse Cauchy--Schwarz inequality.")
  }
  b_sq <- profile_derivative_nonnegative_square(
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
  D <- sinh_r^2 * profile_derivative_bessel_ratio_over_argument(u, q = q)
  integrands <- cbind(
    F = density,
    N1 = cosh(r_grid) * density,
    ND = D * density
  )
  cumulative <- profile_derivative_cumtrapz(r_grid, integrands)
  colnames(cumulative) <- colnames(integrands)

  list(
    grid = r_grid,
    cumulative = cumulative,
    a = a,
    b = b,
    omega = omega,
    xi = xi,
    kappa = kappa,
    mu = mu,
    q = q,
    density = density,
    D = D
  )
}
hvmf_profile_and_derivative_xi <- function(omega,
                                           xi,
                                           t_values,
                                           grid_size = 4097L,
                                           table = NULL) {
  t_values <- as.numeric(t_values)
  if (any(is.na(t_values)) || any(t_values < 0)) {
    stop("HvMF `t_values` must be nonnegative and cannot contain missing values.")
  }
  finite_values <- t_values[is.finite(t_values)]
  upper <- if (length(finite_values)) max(finite_values) else 0
  if (is.null(table)) {
    table <- hvmf_profile_derivative_table_xi(
      omega = omega,
      xi = xi,
      upper = upper,
      grid_size = grid_size
    )
  }
  moments <- profile_derivative_interpolate_columns(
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
    derivative = derivative,
    N1 = N1,
    ND = ND,
    table = table
  )
}
profile_derivative_stack_centers <- function(centers,
                                             thresholds,
                                             evaluator) {
  centers <- as.matrix(centers)
  thresholds <- as.matrix(thresholds)
  if (nrow(centers) != nrow(thresholds)) {
    stop("Derivative centers and threshold rows have incompatible dimensions.")
  }
  do.call(rbind, lapply(seq_len(nrow(centers)), function(i) {
    evaluator(centers[i, ], thresholds[i, ])
  }))
}
fast_multiplier_deterministic_vhat_diagnostics <- function(S_obs,
                                                            Vhat,
                                                            par0) {
  S_obs <- as.matrix(S_obs)
  Vhat <- as.matrix(Vhat)
  eigenvalues <- eigen(
    (Vhat + t(Vhat)) / 2,
    symmetric = TRUE,
    only.values = TRUE
  )$values
  rcond_value <- rcond(Vhat)
  list(
    S_obs_dim = dim(S_obs),
    Psi_aux_dim = c(0L, ncol(S_obs)),
    Vhat_dim = dim(Vhat),
    score_mean_aux = rep.int(0, ncol(S_obs)),
    score_mean_aux_norm = 0,
    Vhat_eigenvalues = as.numeric(eigenvalues),
    Vhat_rcond = as.numeric(rcond_value),
    Vhat_condition_number = if (rcond_value > 0) 1 / rcond_value else Inf,
    par0 = as.numeric(par0)
  )
}

fast_multiplier_numeric_jacobian <- function(fun,
                                             x0,
                                             step = NULL) {
  x0 <- as.numeric(x0)
  p <- length(x0)
  f0 <- as.numeric(fun(x0))
  m <- length(f0)

  if (is.null(step)) {
    step <- pmax(1e-6, abs(x0) * 1e-4)
  }
  step <- as.numeric(step)
  if (length(step) == 1L) {
    step <- rep.int(step, p)
  }
  if (length(step) != p || any(!is.finite(step)) || any(step <= 0)) {
    stop("`step` must be a strictly positive finite scalar or vector of length `length(x0)`.")
  }

  jacobian <- matrix(0, nrow = m, ncol = p)
  for (j in seq_len(p)) {
    delta <- rep.int(0, p)
    delta[[j]] <- step[[j]]
    f_plus <- as.numeric(fun(x0 + delta))
    f_minus <- as.numeric(fun(x0 - delta))
    if (length(f_plus) != m || length(f_minus) != m) {
      stop("The Jacobian target returned values of inconsistent length.")
    }
    jacobian[, j] <- (f_plus - f_minus) / (2 * step[[j]])
  }

  jacobian
}
fast_multiplier_parse_derivative_control <- function(control = list(),
                                                     default_method = "score_mc",
                                                     default_mc_size = 1000L) {
  default_method <- tolower(as.character(default_method))
  if (length(default_method) != 1L ||
      !default_method %in% c("score_mc", "quadrature")) {
    stop("`default_method` must be either 'score_mc' or 'quadrature'.")
  }
  check_derivative_selector(control$derivative_method, "quadrature")
  method_was_supplied <- !is.null(control$derivative_method)
  derivative_method_requested <- tolower(as.character(
    control$derivative_method %||% "auto"
  ))
  derivative_method <- derivative_method_requested
  supported_methods <- c("auto", "score_mc", "quadrature")
  if (length(derivative_method) != 1L ||
      !derivative_method %in% supported_methods) {
    stop(sprintf(
      "`control$derivative_method` must be one of %s.",
      paste(sprintf("'%s'", supported_methods), collapse = ", ")
    ))
  }
  if (identical(derivative_method, "auto")) {
    derivative_method <- default_method
  }

  derivative_mc_size <- control$derivative_mc_size %||% default_mc_size
  check_integer_argument(derivative_mc_size, "control$derivative_mc_size")
  derivative_mc_size <- as.integer(derivative_mc_size)

  derivative_mc_seed <- control$derivative_mc_seed %||% control$seed %||% NULL
  if (!is.null(derivative_mc_seed)) {
    check_integer_argument(derivative_mc_seed, "control$derivative_mc_seed",
                           lower = -.Machine$integer.max)
  }

  list(
    derivative_method_requested = derivative_method_requested,
    derivative_method = derivative_method,
    derivative_method_effective = derivative_method,
    derivative_method_selection_source = if (method_was_supplied) {
      if (identical(derivative_method_requested, "auto")) "explicit_auto" else "explicit"
    } else {
      "model_default"
    },
    derivative_mc_size = derivative_mc_size,
    derivative_mc_seed = if (is.null(derivative_mc_seed)) NULL else as.integer(derivative_mc_seed)
  )
}
fast_multiplier_parse_vhat_control <- function(control = list()) {
  vhat_method <- tolower(as.character(control$fast_multiplier_vhat_method %||% "score_outer_product"))
  supported_methods <- c("score_outer_product", "numeric_jacobian")
  if (!vhat_method %in% supported_methods) {
    stop(sprintf(
      "`control$fast_multiplier_vhat_method` must be one of %s.",
      paste(sprintf("'%s'", supported_methods), collapse = ", ")
    ))
  }

  rcond_tol <- as.numeric(control$fast_multiplier_vhat_rcond_tol %||% 1e-12)
  if (!is.finite(rcond_tol) || rcond_tol <= 0) {
    stop("`control$fast_multiplier_vhat_rcond_tol` must be a strictly positive finite number.")
  }

  list(
    vhat_method = vhat_method,
    rcond_tol = rcond_tol
  )
}
fast_multiplier_vhat_diagnostics <- function(S_obs,
                                             Psi_aux,
                                             Vhat,
                                             par0) {
  S_obs <- as.matrix(S_obs)
  Psi_aux <- as.matrix(Psi_aux)
  Vhat <- as.matrix(Vhat)
  score_mean_aux <- colMeans(Psi_aux)
  eigenvalues <- tryCatch(
    eigen((Vhat + t(Vhat)) / 2, symmetric = TRUE, only.values = TRUE)$values,
    error = function(e) rep.int(NA_real_, ncol(Vhat))
  )
  rcond_value <- tryCatch(rcond(Vhat), error = function(e) NA_real_)
  condition_number <- if (is.finite(rcond_value) && rcond_value > 0) {
    1 / rcond_value
  } else {
    Inf
  }

  list(
    S_obs_dim = dim(S_obs),
    Psi_aux_dim = dim(Psi_aux),
    Vhat_dim = dim(Vhat),
    score_mean_aux = score_mean_aux,
    score_mean_aux_norm = sqrt(sum(score_mean_aux^2)),
    Vhat_eigenvalues = as.numeric(eigenvalues),
    Vhat_rcond = as.numeric(rcond_value),
    Vhat_condition_number = as.numeric(condition_number),
    par0 = as.numeric(par0)
  )
}
fast_multiplier_validate_vhat <- function(Vhat,
                                          diagnostics,
                                          label = "fast multiplier preparation",
                                          rcond_tol = 1e-12) {
  if (any(!is.finite(Vhat))) {
    stop(sprintf(
      "The %s produced a non-finite `Vhat`. par0 = %s",
      label,
      paste(signif(diagnostics$par0, 8), collapse = ", ")
    ))
  }

  if (any(!is.finite(diagnostics$Vhat_eigenvalues))) {
    stop(sprintf(
      "The %s produced non-finite eigenvalues for `Vhat`. par0 = %s",
      label,
      paste(signif(diagnostics$par0, 8), collapse = ", ")
    ))
  }

  min_eig <- min(diagnostics$Vhat_eigenvalues)
  if (min_eig <= 0) {
    stop(sprintf(
      paste(
        "The %s produced a singular or indefinite `Vhat`.",
        "min_eigenvalue = %.6e, rcond = %.6e, condition_number = %.6e,",
        "score_mean_norm = %.6e, par0 = %s"
      ),
      label,
      min_eig,
      diagnostics$Vhat_rcond,
      diagnostics$Vhat_condition_number,
      diagnostics$score_mean_aux_norm,
      paste(signif(diagnostics$par0, 8), collapse = ", ")
    ))
  }

  if (!is.finite(diagnostics$Vhat_rcond) || diagnostics$Vhat_rcond <= rcond_tol) {
    stop(sprintf(
      paste(
        "The %s produced an ill-conditioned `Vhat`.",
        "rcond = %.6e <= %.6e, min_eigenvalue = %.6e, condition_number = %.6e,",
        "score_mean_norm = %.6e, par0 = %s"
      ),
      label,
      diagnostics$Vhat_rcond,
      rcond_tol,
      min_eig,
      diagnostics$Vhat_condition_number,
      diagnostics$score_mean_aux_norm,
      paste(signif(diagnostics$par0, 8), collapse = ", ")
    ))
  }
}
fast_multiplier_solve_vhat <- function(Vhat,
                                       rhs,
                                       label = "fast multiplier correction") {
  tryCatch(
    solve(Vhat, rhs),
    error = function(e) {
      stop(sprintf(
        "Could not invert `Vhat` while computing %s: %s",
        label,
        conditionMessage(e)
      ))
    }
  )
}
fast_multiplier_matrix_condition_diagnostics <- function(matrix_value) {
  matrix_value <- as.matrix(matrix_value)
  rcond_value <- tryCatch(rcond(matrix_value), error = function(e) NA_real_)
  list(
    eigenvalues = as.numeric(eigen((matrix_value + t(matrix_value)) / 2,
                                   symmetric = TRUE, only.values = TRUE)$values),
    rcond = as.numeric(rcond_value),
    condition_number = if (is.finite(rcond_value) && rcond_value > 0) {
      as.numeric(1 / rcond_value)
    } else {
      Inf
    }
  )
}
fast_multiplier_compute_D_ks <- function(spec,
                                         aux_sample,
                                         Psi_aux,
                                         ks_prep,
                                         control = list()) {
  if (is.null(ks_prep)) {
    return(NULL)
  }

  aux_distance_matrix <- spec$distance_matrix(aux_sample, ks_prep$omega_grid, control)
  if (identical(ks_prep$ks_grid_mode %||% "fixed", "sample_points_unique_distances")) {
    n_aux <- nrow(aux_distance_matrix)
    n_omega <- ncol(aux_distance_matrix)
    aux_order_matrix <- t(vapply(seq_len(n_omega), function(j) {
      as.integer(order(aux_distance_matrix[, j]))
    }, integer(n_aux)))
    aux_sorted_distance_matrix <- matrix(0, nrow = n_omega, ncol = n_aux)
    for (j in seq_len(n_omega)) {
      aux_sorted_distance_matrix[j, ] <- aux_distance_matrix[aux_order_matrix[j, ], j]
    }
    return(list(
      mode = "sample_points_unique_distances",
      aux_order_matrix = aux_order_matrix,
      aux_sorted_distance_matrix = aux_sorted_distance_matrix
    ))
  }

  n_aux <- nrow(aux_distance_matrix)
  threshold_matrix <- matrix(
    rep(as.numeric(ks_prep$t_grid), each = n_aux),
    nrow = n_aux,
    ncol = length(ks_prep$t_grid)
  )
  indicator_blocks <- lapply(seq_len(ncol(aux_distance_matrix)), function(k) {
    distance_block <- matrix(
      rep.int(aux_distance_matrix[, k], length(ks_prep$t_grid)),
      nrow = n_aux,
      ncol = length(ks_prep$t_grid),
      byrow = FALSE
    )
    (distance_block <= threshold_matrix) * 1
  })

  crossprod(do.call(cbind, indicator_blocks), Psi_aux) / nrow(Psi_aux)
}
fast_multiplier_compute_D_cvm <- function(spec,
                                          aux_sample,
                                          Psi_aux,
                                          data,
                                          cvm_prep,
                                          control = list()) {
  if (is.null(cvm_prep)) {
    return(NULL)
  }

  data_normalized <- spec_normalize_data(spec, data, control)
  aux_distance_matrix <- spec$distance_matrix(aux_sample, data_normalized, control)
  if (isTRUE(cvm_prep$light) &&
      !is.null(cvm_prep$order_matrix) &&
      !is.null(cvm_prep$sorted_distance_matrix)) {
    n_aux <- nrow(aux_distance_matrix)
    n_centers <- ncol(aux_distance_matrix)
    aux_order_matrix <- t(vapply(seq_len(n_centers), function(j) {
      as.integer(order(aux_distance_matrix[, j]))
    }, integer(n_aux)))
    aux_sorted_distance_matrix <- matrix(0, nrow = n_centers, ncol = n_aux)
    for (j in seq_len(n_centers)) {
      aux_sorted_distance_matrix[j, ] <- aux_distance_matrix[aux_order_matrix[j, ], j]
    }
    return(list(
      mode = "sample_points_unique_distances_sorted_rows",
      aux_order_matrix = aux_order_matrix,
      aux_sorted_distance_matrix = aux_sorted_distance_matrix
    ))
  }

  observed_distance_matrix <- cvm_prep$distance_matrix
  if (is.null(observed_distance_matrix)) {
    observed_distance_matrix <- spec$distance_matrix(data_normalized, data_normalized, control)
  }
  observed_distance_matrix <- as.matrix(observed_distance_matrix)
  n <- nrow(observed_distance_matrix)
  p <- ncol(Psi_aux)
  default_block_size <- max(1L, floor(as.integer(n) / 20L))
  block_size <- as.integer(control$fast_multiplier_cvm_block_size %||% default_block_size)
  if (!is.finite(block_size) || block_size <= 0L) {
    stop("`control$fast_multiplier_cvm_block_size` must be a strictly positive integer.")
  }

  D_cvm <- matrix(0, nrow = n * n, ncol = p)
  for (block_start in seq.int(1L, n, by = block_size)) {
    block_end <- min(block_start + block_size - 1L, n)
    block_rows <- block_end - block_start + 1L
    D_block <- matrix(0, nrow = block_rows * n, ncol = p)

    for (offset in seq_len(block_rows)) {
      center_idx <- block_start + offset - 1L
      indicator_block <- (
        matrix(
          rep.int(aux_distance_matrix[, center_idx], n),
          nrow = nrow(aux_distance_matrix),
          ncol = n,
          byrow = FALSE
        ) <= matrix(
          observed_distance_matrix[center_idx, ],
          nrow = nrow(aux_distance_matrix),
          ncol = n,
          byrow = TRUE
        )
      ) * 1
      D_block[((offset - 1L) * n + 1L):(offset * n), ] <- crossprod(indicator_block, Psi_aux) / nrow(Psi_aux)
    }

    idx_flat <- ((block_start - 1L) * n + 1L):(block_end * n)
    D_cvm[idx_flat, ] <- D_block
  }

  D_cvm
}
fast_multiplier_reuse_sample_ks_derivative_for_cvm <- function(D_ks,
                                                                cvm_prep) {
  if (!isTRUE(cvm_prep$shared_with_ks) ||
      !is.list(D_ks) ||
      !identical(D_ks$mode %||% "", "sample_points_unique_distances")) {
    return(NULL)
  }

  list(
    mode = "sample_points_unique_distances_sorted_rows",
    aux_order_matrix = D_ks$aux_order_matrix,
    aux_sorted_distance_matrix = D_ks$aux_sorted_distance_matrix,
    shared_with_ks = TRUE
  )
}
prepare_fast_multiplier_score_model <- function(spec,
                                                data,
                                                theta_hat,
                                                ks_prep = NULL,
                                                cvm_prep = NULL,
                                                control = list(),
                                                par0,
                                                score_matrix_fn,
                                                sample_fn,
                                                vhat_fn = NULL) {
  derivative_control <- fast_multiplier_parse_derivative_control(control)
  if (!identical(derivative_control$derivative_method, "score_mc")) {
    stop(sprintf(
      "Model '%s' does not implement deterministic profile derivatives.",
      spec$name
    ))
  }
  vhat_control <- fast_multiplier_parse_vhat_control(control)
  allow_invalid_vhat_diagnostics <- isTRUE(control$fast_multiplier_allow_singular_vhat_diagnostics %||% FALSE)
  data_normalized <- spec_normalize_data(spec, data, control)
  par0 <- as.numeric(par0)

  S_obs <- as.matrix(score_matrix_fn(data_normalized, par0))
  if (nrow(S_obs) != spec_n_obs(spec, data_normalized, control)) {
    stop("The fast multiplier observed score matrix has incompatible dimensions.")
  }

  if (!is.null(derivative_control$derivative_mc_seed)) {
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
    set.seed(derivative_control$derivative_mc_seed)
  }
  aux_sample <- sample_fn(derivative_control$derivative_mc_size, par0)
  Psi_aux <- as.matrix(score_matrix_fn(aux_sample, par0))
  if (ncol(S_obs) != ncol(Psi_aux)) {
    stop("The fast multiplier observed and auxiliary score matrices have incompatible column dimensions.")
  }

  Vhat <- if (is.function(vhat_fn)) {
    as.matrix(vhat_fn(
      data = data_normalized,
      par0 = par0,
      S_obs = S_obs,
      aux_sample = aux_sample,
      Psi_aux = Psi_aux
    ))
  } else if (identical(vhat_control$vhat_method, "numeric_jacobian")) {
    -fast_multiplier_numeric_jacobian(
      fun = function(par) {
        colMeans(score_matrix_fn(data_normalized, par))
      },
      x0 = par0
    )
  } else {
    crossprod(Psi_aux) / nrow(Psi_aux)
  }
  if (!identical(dim(Vhat), c(ncol(S_obs), ncol(S_obs)))) {
    stop("The fast multiplier preparation produced a `Vhat` with incompatible dimensions.")
  }

  vhat_diagnostics <- fast_multiplier_vhat_diagnostics(
    S_obs = S_obs,
    Psi_aux = Psi_aux,
    Vhat = Vhat,
    par0 = par0
  )
  if (!allow_invalid_vhat_diagnostics) {
    fast_multiplier_validate_vhat(
      Vhat = Vhat,
      diagnostics = vhat_diagnostics,
      label = sprintf("fast multiplier preparation for model '%s'", spec$name),
      rcond_tol = vhat_control$rcond_tol
    )
  }
  observed_cvm_distance_matrix <- NULL
  if (!is.null(cvm_prep) && !isTRUE(cvm_prep$light)) {
    observed_cvm_distance_matrix <- cvm_prep$distance_matrix
    if (is.null(observed_cvm_distance_matrix)) {
      observed_cvm_distance_matrix <- spec$distance_matrix(data_normalized, data_normalized, control)
    }
    observed_cvm_distance_matrix <- as.matrix(observed_cvm_distance_matrix)
  }

  D_ks <- fast_multiplier_compute_D_ks(
    spec = spec,
    aux_sample = aux_sample,
    Psi_aux = Psi_aux,
    ks_prep = ks_prep,
    control = control
  )
  D_cvm <- fast_multiplier_reuse_sample_ks_derivative_for_cvm(D_ks, cvm_prep)
  if (is.null(D_cvm)) {
    D_cvm <- fast_multiplier_compute_D_cvm(
      spec = spec,
      aux_sample = aux_sample,
      Psi_aux = Psi_aux,
      data = data_normalized,
      cvm_prep = cvm_prep,
      control = control
    )
  }

  list(
    S_obs = S_obs,
    Vhat = Vhat,
    Psi_aux = Psi_aux,
    vhat_method = if (is.function(vhat_fn)) "custom" else vhat_control$vhat_method,
    vhat_diagnostics = vhat_diagnostics,
    observed_cvm_distance_matrix = observed_cvm_distance_matrix,
    derivative_method = derivative_control$derivative_method,
    derivative_mc_size = derivative_control$derivative_mc_size,
    derivative_mc_seed = if (is.null(derivative_control$derivative_mc_seed)) NA_integer_ else derivative_control$derivative_mc_seed,
    D_ks = D_ks,
    D_cvm = D_cvm
  )
}

profile_derivative_nonnegative_square <- function(value,
                                                  scale,
                                                  label,
                                                  relative_tolerance = 1e-10) {
  value <- as.numeric(value)
  scale <- max(1, abs(as.numeric(scale)))
  if (!is.finite(value)) {
    stop(sprintf("The computed %s is not finite.", label))
  }
  if (value < -relative_tolerance * scale) {
    stop(sprintf(
      "The computed %s = %.17g is substantially negative; the supplied parameters are incompatible.",
      label,
      value
    ))
  }
  max(value, 0)
}

stack_deterministic_profile_derivatives <- function(
    ks_prep, cvm_prep, ks_centers, data_centers, evaluator, dense_distances) {
  D_ks <- if (is.null(ks_prep)) {
    NULL
  } else if (identical(ks_prep$ks_grid_mode %||% "fixed", "sample_points_unique_distances")) {
    list(mode = "sample_points_unique_distances",
         derivative_sorted = profile_derivative_stack_centers(
           ks_centers, ks_prep$sorted_distance_matrix, evaluator))
  } else {
    do.call(rbind, lapply(seq_len(nrow(ks_centers)), function(i) {
      evaluator(ks_centers[i, ], ks_prep$t_grid)
    }))
  }
  D_cvm <- if (is.null(cvm_prep)) {
    NULL
  } else if (isTRUE(cvm_prep$shared_with_ks) &&
             is.list(D_ks) && !is.null(D_ks$derivative_sorted)) {
    list(mode = "sample_points_unique_distances_sorted_rows",
         derivative_sorted = D_ks$derivative_sorted, shared_with_ks = TRUE)
  } else if (isTRUE(cvm_prep$light) && !is.null(cvm_prep$sorted_distance_matrix)) {
    list(mode = "sample_points_unique_distances_sorted_rows",
         derivative_sorted = profile_derivative_stack_centers(
           data_centers, cvm_prep$sorted_distance_matrix, evaluator))
  } else {
    profile_derivative_stack_centers(data_centers, dense_distances, evaluator)
  }
  list(D_ks = D_ks, D_cvm = D_cvm)
}
