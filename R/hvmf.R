# Check a user-supplied HvMF parameter and add the canonical parameter
# xi = kappa mu
normalize_hvmf_theta <- function(theta, ambient_dim) {
  if (!is.list(theta)) {
    stop("HvMF theta must be a list containing mu and kappa.")
  }

  mu <- theta[["mu"]]
  kappa <- as.numeric(theta[["kappa"]])

  # Scale mu onto the unit hyperboloid, like the data
  mu_matrix <- normalize_hvmf_hq_data(mu, common_scale = TRUE)
  if (nrow(mu_matrix) != 1L || ncol(mu_matrix) != ambient_dim) {
    stop("HvMF theta requires one direction matching the data dimension.")
  }
  mu <- as.numeric(mu_matrix)
  q <- length(mu) - 1L

  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("HvMF theta requires a strictly positive finite scalar kappa.")
  }

  list(xi = kappa * mu, mu = mu, kappa = kappa, q = q)
}
# Return the specified HvMF parameter (simple null) or fit it by weighted
# maximum likelihood
fit_hvmf_theta <- function(data, weights = NULL, null,
                           control = list()) {
  normalize_hvmf_theta(if (null$type == "simple") {
    null$theta
  } else {
    hvmf_mle_hq(data, weights = weights)
  }, ncol(data))
}
# Compute the analytic scores, Fisher information and profile derivatives of the
# HvMF model for the fast multiplier bootstrap
prep_hvmf_fast <- function(data, theta_hat, control) {
  xi_hat <- theta_hat$xi
  S_obs <- hvmf_canonical_score_matrix(data, xi = xi_hat)
  Vhat <- hvmf_canonical_information(xi_hat)
  grid_size <- as.integer(control$derivative_grid_size %||% 4097L)
  list(
    S_obs = S_obs, Vhat = Vhat, vhat_method = "analytic_fisher_information",
    derivative = function(i, thresholds) {
      hvmf_profile_and_deriv_xi(
        omega = data[i, ],
        xi = xi_hat,
        t_values = thresholds,
        grid_size = grid_size
      )$derivative
    }
  )
}
# Build the model spec of the hyperbolic von Mises-Fisher model on the
# hyperboloid
make_hvmf_spec <- function() {
  new_model_spec(
    name = "hvmf_geodesic",
    fit_theta = fit_hvmf_theta,
    distance_matrix = function(data, omega, control = list()) {
      t(hvmf_distance_matrix_normalized(omega, data))
    },
    # Radial CDF at the hyperbolic distance chi from omega to mu
    profile_eval = function(omega, t, theta, control = list()) {
      h2 <- theta$q == 2L
      chi <- acosh(pmax(-hvmf_minkowski_inner_product(theta$mu, omega), 1))
      hvmf_radial_cdf(as.numeric(t), q = theta$q, kappa = theta$kappa,
                      chi = chi, rel.tol = if (h2) 1e-6 else 1e-8,
                      abs.tol = if (h2) 1e-8 else 1e-10)
    },
    normalize_data = function(data, control) {
      normalize_hvmf_hq_data(data, common_scale = TRUE)
    },
    fast_multiplier_prepare = prep_hvmf_fast
  )
}

# Log normalizing constant of the HvMF density
hvmf_log_normalizing_constant <- function(q, kappa) {
  order <- (q - 1) / 2
  scaled_bessel_k <- besselK(kappa, nu = order, expon.scaled = TRUE)
  if (!is.finite(scaled_bessel_k) || scaled_bessel_k <= 0) {
    stop("Could not evaluate the scaled Bessel K function for the HvMF ",
         "normalising constant.")
  }

  kappa - log(2) - order * log(2 * pi / kappa) - log(scaled_bessel_k)
}
# Bessel ratio K_{(q+1)/2}(kappa) / K_{(q-1)/2}(kappa), which the MLE of kappa
# equates to R/W
hvmf_mean_resultant_ratio <- function(q, kappa) {
  value <- besselK(kappa, nu = (q + 1) / 2, expon.scaled = TRUE) /
    besselK(kappa, nu = (q - 1) / 2, expon.scaled = TRUE)
  if (!is.finite(value) || value <= 1) {
    stop("Could not evaluate the HvMF mean-resultant ratio.")
  }
  value
}
# Fit the HvMF model by weighted maximum likelihood
hvmf_mle_hq <- function(data, weights = NULL) {
  q <- ncol(data) - 1L

  if (is.null(weights)) weights <- rep.int(1, nrow(data))
  weights <- as.numeric(weights)
  W <- sum(weights)

  resultant <- colSums(data * weights)
  resultant_norm_sq <- -hvmf_minkowski_inner_product(resultant, resultant)
  if (!is.finite(resultant_norm_sq) || resultant_norm_sq <= 0) {
    stop("The weighted resultant has non-positive or non-finite hyperbolic ",
         "norm.")
  }
  R <- sqrt(resultant_norm_sq)
  ratio <- R / W
  if (!is.finite(ratio) || ratio <= 1 + 1e-10) {
    stop("Degenerate or near-degenerate HvMF MLE: R/W must be greater than ",
         "one.")
  }
  mu <- resultant / R
  # The likelihood equation is K_{(q+1)/2}(kappa) / K_{(q-1)/2}(kappa) = R/W;
  # for q = 2 the ratio is 1 + 1/kappa, so kappa = W/(R - W)
  if (q == 2L) {
    return(list(mu = mu, kappa = W / (R - W)))
  }
  objective <- function(kappa) hvmf_mean_resultant_ratio(q, kappa) - ratio
  upper <- max(1, 1 / (ratio - 1))
  while (objective(upper) > 0) {
    upper <- 2 * upper
    if (upper > 1e12) {
      stop("Could not bracket the HvMF concentration MLE.")
    }
  }
  list(mu = mu,
       kappa = uniroot(objective, lower = 1e-8, upper = upper,
                       tol = 1e-10)$root)
}

# Density of the distance u from a center at distance chi from mu. For
# lambda > 1e-6, the exponentially scaled Bessel I is merged into the exponent,
# -kappa cosh(u - chi), to avoid overflow.
hvmf_radial_density <- function(
  u,
  q,
  kappa,
  chi
) {
  chi <- as.numeric(chi)

  u <- as.numeric(u)
  log_density <- rep.int(-Inf, length(u))
  valid <- is.finite(u) & u > 0 & u < log(.Machine$double.xmax) - 2
  if (any(valid)) {
    u_valid <- u[valid]
    lambda <- kappa * sinh(chi) * sinh(u_valid)
    log_radial_jacobian <- (q - 1) * log(sinh(u_valid))
    log_angular_integral <- -rotasym::c_vMF(p = q, kappa = lambda, log = TRUE)
    base_exponent <- -kappa * cosh(chi) * cosh(u_valid)

    stable <- is.finite(lambda) & lambda > 1e-6
    if (any(stable)) {
      order <- q / 2 - 1
      scaled_bessel_i <- besselI(
        lambda[stable],
        nu = order,
        expon.scaled = TRUE
      )
      log_angular_integral[stable] <-
        (q / 2) * log(2 * pi) +
        log(scaled_bessel_i) -
        order * log(lambda[stable])
      base_exponent[stable] <- -kappa * cosh(u_valid[stable] - chi)
    }

    log_density[valid] <-
      hvmf_log_normalizing_constant(q = q, kappa = kappa) +
      log_radial_jacobian + base_exponent + log_angular_integral
  }

  exp(log_density)
}
# CDF of the distance from a center at distance chi from mu, by numerical
# integration of the radial density
hvmf_radial_cdf <- function(
  u,
  q,
  kappa,
  chi,
  rel.tol = 1e-8,
  abs.tol = 1e-10
) {
  chi <- as.numeric(chi)

  u <- as.numeric(u)
  output <- numeric(length(u))
  output[is.infinite(u) & u > 0] <- 1
  finite_positive <- is.finite(u) & u > 0
  output[finite_positive] <- vapply(u[finite_positive], function(upper_bound) {
    value <- integrate(hvmf_radial_density, lower = 0, upper = upper_bound,
                       q = q, kappa = kappa, chi = chi,
                       rel.tol = rel.tol, abs.tol = abs.tol)$value
    if (!is.finite(value)) stop("The HvMF radial integral is not finite.")
    value
  }, numeric(1))
  pmin(pmax(output, 0), 1)
}
# Check hyperboloid data and scale the rows so that <x, x>_M = -1
normalize_hvmf_hq_data <- function(data, common_scale = FALSE) {
  data <- as_row_matrix(data)

  if (nrow(data) == 0L || ncol(data) < 3L) {
    stop("data must be a non-empty n x (q + 1) matrix with q >= 2.")
  }

  if (!is.numeric(data) || any(!is.finite(data))) {
    stop("HvMF data must have finite numeric coordinates.")
  }
  if (any(data[, 1L] <= 0)) {
    stop("HvMF data rows must satisfy x[1] > 0.")
  }

  squared_radii <- data[, 1L]^2 - rowSums(data[, -1L, drop = FALSE]^2)
  if (any(!is.finite(squared_radii) | squared_radii <= 0)) {
    stop("HvMF data must have a finite, negative squared Minkowski norm.",
         call. = FALSE)
  }
  # Roundoff bound for the Minkowski norm of q + 1 coordinates
  rounding <- ncol(data) * .Machine$double.eps * data[, 1L]^2
  if (any(rounding >= squared_radii)) {
    stop("HvMF coordinates do not resolve a positive squared radius at this precision.",
         call. = FALSE)
  }
  # Also allow relative discrepancies in the input radii.
  tol <- 1e-12 * squared_radii + rounding
  scale_range <- c(max(squared_radii - tol), min(squared_radii + tol))
  unit <- scale_range[1L] <= 1 && scale_range[2L] >= 1
  if (common_scale && scale_range[1L] > scale_range[2L]) {
    stop("HvMF observations must lie on a common hyperboloid.", call. = FALSE)
  } else if (!common_scale && !unit) {
    stop("HvMF data rows must satisfy <x, x>_M = -1 up to tolerance.")
  }

  if (!unit) data <- data / sqrt(squared_radii)
  data
}
# Minkowski inner product -x_1 y_1 + x_2 y_2 + ... + x_{q+1} y_{q+1}
hvmf_minkowski_inner_product <- function(x, y) {
  -x[[1L]] * y[[1L]] + sum(x[-1L] * y[-1L])
}
# Hyperbolic distances between the rows of omega_matrix and of data_matrix
hvmf_distance_matrix_normalized <- function(omega_matrix, data_matrix) {
  minkowski_data <- data_matrix
  minkowski_data[, 1L] <- -minkowski_data[, 1L]
  acosh(pmax(-(omega_matrix %*% t(minkowski_data)), 1))
}

# Quantities derived from the canonical parameter xi = kappa mu: q, kappa, mu,
# the mean resultant ratio B and the signs of the Minkowski form
hvmf_canonical_state <- function(xi) {
  q <- length(xi) - 1L
  kappa <- sqrt(-hvmf_minkowski_inner_product(xi, xi))
  list(q = q, kappa = kappa, mu = xi / kappa,
       B = hvmf_mean_resultant_ratio(q, kappa), sign = c(-1, rep.int(1, q)))
}
# Scores of the canonical parameter xi at the rows of sample
hvmf_canonical_score_matrix <- function(sample, xi) {
  state <- hvmf_canonical_state(xi)
  sweep(sample, 2L, state$B * state$mu) * rep(state$sign, each = nrow(sample))
}
# Fisher information of the canonical parameter xi
hvmf_canonical_information <- function(xi) {
  state <- hvmf_canonical_state(xi)
  B_over_kappa <- state$B / state$kappa
  B_prime <- state$B^2 - 1 - state$q * state$B / state$kappa
  B_over_kappa * diag(state$sign) +
    (B_over_kappa - B_prime) * tcrossprod(state$sign * state$mu)
}
# Profile at omega and its derivative in xi, by trapezoidal integration of the
# radial density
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
