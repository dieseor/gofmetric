normalize_vmf_data <- function(data, control = list(), common_radius = TRUE) {
  jp_normalize_unit_matrix(data, "vMF data", min_ncol = 2L,
                           common_radius = common_radius)
}
default_unit_vector <- function(dim) c(1, numeric(dim - 1L))
normalize_vmf_theta <- function(theta, ambient_dim = NULL) {
  if (is.list(theta) && !is.null(theta$xi)) {
    theta <- theta$xi
  }

  if (is.numeric(theta) && !is.list(theta)) {
    xi <- as.numeric(theta)
    if (length(xi) < 2L) {
      stop("vMF xi must have length at least 2.")
    }
    if (any(!is.finite(xi))) {
      stop("vMF xi must be finite.")
    }

    kappa <- sqrt(sum(xi^2))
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

    mu <- as.numeric(theta$mu)
    kappa <- as.numeric(theta$kappa)

    if (length(mu) < 2L || any(!is.finite(mu))) {
      stop("vMF theta requires a finite vector mu of length at least 2.")
    }
    if (length(kappa) != 1L || !is.finite(kappa) || kappa < 0) {
      stop("vMF theta requires a nonnegative finite scalar kappa.")
    }

    mu_norm <- sqrt(sum(mu^2))
    if (mu_norm <= 0) {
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
solve_vmf_kappa_from_rbar <- function(r_bar, q) {
  if (r_bar <= 1e-10) return(0)
  if (r_bar >= 1 - 1e-10) return(1e6)
  objective <- function(kappa) A_q(kappa, q) - r_bar
  upper <- 1
  while (objective(upper) < 0) {
    if (upper >= 1e6) return(1e6)
    upper <- upper * 2
  }
  uniroot(objective, interval = c(0, upper), tol = 1e-10)$root
}
fit_vmf_theta <- function(data, weights = NULL, null,
                          control = list()) {
  if (null$type == "simple") {
    return(normalize_vmf_theta(
      null$theta,
      ambient_dim = ncol(data)
    ))
  }

  if (is.null(weights)) {
    # movMF expects rows as observations; it returns theta matrix with estimated
    # parameters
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
# Quadrature unless control$derivative_method asks for score Monte Carlo
prep_vmf_fast <- function(data, theta_hat, control, distance_type) {
  q <- theta_hat$q
  # Positive information matrix; the paper's V (expected score Jacobian) is -Vhat
  Vhat <- vmf_information(theta_hat$xi, q)
  if (identical(control$derivative_method, "score_mc")) {
    return(prep_fast_score_model(
      data, control,
      score_matrix_fn = function(sample) psi_xi(sample, theta_hat$xi, q),
      sample_fn = function(n_aux) {
        normalize_vmf_data(rotasym::r_vMF(n_aux, mu = theta_hat$mu,
                                          kappa = theta_hat$kappa), control)
      },
      Vhat = Vhat, vhat_method = "analytic_fisher_information"
    ))
  }
  if (any(!is.finite(Vhat))) {
    stop("The vMF fast multiplier preparation produced a non-finite Vhat.")
  }
  grid_size <- as.integer(control$derivative_grid_size %||% 4097L)
  list(
    S_obs = psi_xi(data, theta_hat$xi, q), Vhat = Vhat,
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
make_vmf_spec <- function(distance_type = c("chordal", "geodesic")) {
  distance_type <- match.arg(distance_type)

  new_model_spec(
    name = sprintf("vmf_%s", distance_type),
    fit_theta = fit_vmf_theta,
    distance_matrix = function(data, omega, control = list()) {
      sphere_distance_matrix_normalized(data, omega, distance_type)
    },
    profile_eval = function(omega, t, theta, control = list()) {
      profile_vmf(
        omega = omega,
        mu = theta$mu,
        kappa = theta$kappa,
        t_values = as.numeric(t),
        distance_type = distance_type
      )
    },
    normalize_data = normalize_vmf_data,
    fast_multiplier_prepare = function(...) {
      prep_vmf_fast(..., distance_type = distance_type)
    }
  )
}

A_q <- function(kappa, q) {
  ratio <- besselI(kappa, nu = (q + 1) / 2, expon.scaled = TRUE) /
    besselI(kappa, nu = (q - 1) / 2, expon.scaled = TRUE)
  ratio[kappa == 0] <- 0
  ratio
}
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
# Scores of the rows of x
psi_xi <- function(x, xi, q) {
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

vmf_fixed_kappa_validate <- function(kappa) {
  if (!is_finite_numeric_scalar(kappa) || kappa <= 0) {
    stop("The fixed vMF concentration kappa must be a strictly positive ",
         "finite scalar.", call. = FALSE)
  }
  as.numeric(kappa)
}
vmf_fixed_kappa_tangent_basis <- function(mu) {
  mu <- mu / sqrt(sum(mu^2))
  ambient_dim <- length(mu)
  anchor <- which.max(abs(mu))
  canonical <- diag(ambient_dim)[, -anchor, drop = FALSE]
  projected <- canonical - tcrossprod(mu, drop(crossprod(mu, canonical)))
  decomposition <- qr(projected, tol = 1e-12)
  if (decomposition$rank != ambient_dim - 1L) {
    stop("Could not construct a full-rank tangent basis for the fixed-kappa ",
         "vMF model.", call. = FALSE)
  }
  qr.Q(decomposition, complete = FALSE)
}
# kappa was validated by gof_test()
fit_vmf_fixed_kappa_theta <- function(data, weights = NULL, null,
                                      control = list(), kappa) {
  if (null$type == "simple") {
    theta <- if (is.list(null$theta)) null$theta else list(mu = null$theta)
    if (!is.null(theta$kappa) &&
        abs(vmf_fixed_kappa_validate(theta$kappa) - kappa) >
          1e-12 * max(1, kappa)) {
      stop("theta$kappa is inconsistent with the fixed concentration ",
           "argument kappa.", call. = FALSE)
    }
    return(normalize_vmf_theta(list(mu = theta$mu, kappa = kappa),
                               ncol(data)))
  }
  resultant <- colSums(data * probability_weights(weights, nrow(data)))
  if (sqrt(sum(resultant^2)) <= 1e-12) {
    stop("Fixed-kappa vMF MLE has a zero resultant direction.", call. = FALSE)
  }
  normalize_vmf_theta(list(mu = resultant, kappa = kappa), ncol(data))
}
# Scores, information and profile derivatives in the tangent coordinates v at
# mu, where xi = kappa mu(v) has Jacobian P = kappa B. The scores and the
# information use the fixed kappa itself: recomputing it from xi, as the vMF
# preparation does, drifts and can overflow besselI for kappa near 1e5.
prep_vmf_fixed_kappa_fast <- function(data, theta_hat, control,
                                      distance_type) {
  B <- vmf_fixed_kappa_tangent_basis(theta_hat$mu)
  P <- theta_hat$kappa * B
  information <- theta_hat$kappa * A_q(theta_hat$kappa, theta_hat$q)
  if (!is.finite(information) || information <= 0) {
    stop("Fixed-kappa vMF Fisher information is non-positive or non-finite.",
         call. = FALSE)
  }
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
make_vmf_fixed_kappa_spec <- function(kappa,
                                      distance_type = c(
                                        "chordal", "geodesic")) {
  distance_type <- match.arg(distance_type)
  modifyList(make_vmf_spec(distance_type), list(
    name = sprintf("vmf_fixed_kappa_%s", distance_type),
    fit_theta = function(...) fit_vmf_fixed_kappa_theta(..., kappa = kappa),
    fast_multiplier_prepare = function(...) {
      prep_vmf_fixed_kappa_fast(..., distance_type = distance_type)
    }
  ))
}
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
# Density of s = <X, omega> at s, with the u and 1 - s^2 of its conditional
# law, from the state of xi and omega
vmf_projected_density_canonical <- function(s, state) {
  q <- state$q
  one_minus_s2 <- pmax(0, 1 - s^2)
  u <- state$b * sqrt(one_minus_s2)
  power_term <- if (q == 2L) 0 else ((q - 2) / 2) * log(one_minus_s2)
  log_density <- state$log_normalizing_constant -
    rotasym::c_vMF(q, u, log = TRUE) + state$a * s + power_term
  list(density = exp(log_density), u = u, one_minus_s2 = one_minus_s2)
}
