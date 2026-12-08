normalize_hvmf_data <- function(data, control = list()) {
  tol <- as.numeric(control$hvmf_tol %||% 1e-10)
  normalize_hvmf_hq_data(data, tol = tol)
}
normalize_hvmf_theta <- function(theta, control = list()) {
  tol <- as.numeric(control$hvmf_tol %||% 1e-10)

  if (!is.list(theta)) {
    stop("HvMF theta must be a list containing mu and kappa.")
  }

  mu <- theta$mu
  kappa <- as.numeric(theta$kappa)

  mu_matrix <- normalize_hvmf_hq_data(mu, tol = tol)
  mu <- as.numeric(mu_matrix[1L, , drop = TRUE])
  q <- length(mu) - 1L

  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("HvMF theta requires a strictly positive finite scalar kappa.")
  }

  sinh_chi <- sqrt(sum(mu[-1L]^2))
  chi <- asinh(sinh_chi)
  output <- list(
    xi = kappa * mu,
    mu = mu,
    kappa = kappa,
    chi = chi,
    sinh_chi = sinh_chi,
    spatial_direction = if (sinh_chi > sqrt(.Machine$double.eps)) {
      mu[-1L] / sinh_chi
    } else {
      c(1, rep.int(0, q - 1L))
    },
    q = q
  )
  if (q == 2L) {
    theta_angle <- atan2(mu[[3L]], mu[[2L]])
    output$theta <- theta_angle
    output$theta_deg <- (theta_angle * 180 / pi) %% 360
  }
  output
}
fit_hvmf_theta <- function(data, weights = NULL, null,
                           control = list()) {
  x <- normalize_hvmf_data(data, control)

  if (null$type == "simple") {
    return(normalize_hvmf_theta(null$theta, control = control))
  }

  tol <- as.numeric(control$hvmf_tol %||% 1e-10)
  fit <- hvmf_mle_hq(x, weights = weights, tol = tol)

  normalize_hvmf_theta(
    list(mu = fit$mu, kappa = fit$kappa),
    control = control
  )
}
hvmf_hq_theta_from_coordinates <- function(par, q, control = list()) {
  par <- as.numeric(par)
  if (length(par) != q + 1L || any(!is.finite(par))) {
    stop("General HvMF coordinates must have length q + 1.")
  }
  eta <- par[seq_len(q)]
  kappa <- exp(par[[q + 1L]])
  mu <- c(sqrt(1 + sum(eta^2)), eta)
  normalize_hvmf_theta(list(mu = mu, kappa = kappa), control = control)
}
prep_hvmf_hq_fast <- function(
  spec,
  data,
  theta_hat,
  ks_prep = NULL,
  cvm_prep = NULL,
  control = list()
) {
  x <- normalize_hvmf_data(data, control)
  theta_hat <- normalize_hvmf_theta(theta_hat, control = control)
  q <- theta_hat$q
  eta_hat <- theta_hat$mu[-1L]
  par0 <- c(eta_hat, log(theta_hat$kappa))

  state_from_par <- function(par) {
    hvmf_hq_theta_from_coordinates(par, q = q, control = control)
  }
  score_matrix_fn <- function(sample, par) {
    theta_state <- state_from_par(par)
    sample <- normalize_hvmf_data(sample, control)
    eta <- theta_state$mu[-1L]
    mu0 <- theta_state$mu[[1L]]
    kappa <- theta_state$kappa
    minkowski_mu <- -sample[, 1L] * mu0 +
      rowSums(sample[, -1L, drop = FALSE] * rep(eta, each = nrow(sample)))
    location_score <- kappa * (
      sample[, -1L, drop = FALSE] - tcrossprod(sample[, 1L], eta / mu0)
    )
    kappa_score <- kappa * (
      hvmf_mean_resultant_ratio(q, kappa) + minkowski_mu
    )
    cbind(location_score, kappa_score)
  }
  sample_fn <- function(n_aux, par) {
    theta_state <- state_from_par(par)
    rhvmf_polar(n_aux, mu = theta_state$mu, kappa = theta_state$kappa)
  }

  prep_fast_score_model(
    spec = spec,
    data = x,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control,
    par0 = par0,
    score_matrix_fn = score_matrix_fn,
    sample_fn = sample_fn
  )
}
prep_hvmf_quadrature_fast <- function(data, theta_hat, ks_prep = NULL,
                                      cvm_prep = NULL, control = list()) {

  x <- normalize_hvmf_data(data, control)
  theta_hat <- normalize_hvmf_theta(theta_hat, control = control)
  q <- theta_hat$q
  p <- q + 1L
  xi_hat <- theta_hat$xi
  S_obs <- hvmf_canonical_score_matrix(x, xi = xi_hat)

  grid_size <- as.integer(control$derivative_grid_size %||% 4097L)
  evaluate_derivative <- function(omega, thresholds) {
    hvmf_profile_and_deriv_xi(
      omega = omega,
      xi = xi_hat,
      t_values = thresholds,
      grid_size = grid_size
    )$derivative
  }

  tables <- stack_deterministic_profile_derivs(
    ks_prep, cvm_prep, normalize_hvmf_data(ks_prep$omega_grid, control),
    x, evaluate_derivative
  )
  D_ks <- tables$D_ks
  D_cvm <- tables$D_cvm
  Vhat <- hvmf_canonical_information(xi_hat)
  vhat_diagnostics <- fast_deterministic_vhat_diagnostics(
    S_obs = S_obs,
    Vhat = Vhat,
    par0 = xi_hat
  )
  fast_validate_vhat(
    Vhat = Vhat,
    diagnostics = vhat_diagnostics,
    label = "HvMF quadrature fast multiplier preparation",
    rcond_tol = 1e-12
  )
  list(
    S_obs = S_obs,
    Vhat = Vhat,
    Psi_aux = matrix(numeric(0), nrow = 0L, ncol = p),
    vhat_method = "analytic_fisher_information",
    vhat_diagnostics = vhat_diagnostics,
    derivative_method = "quadrature",
    derivative_mc_size = NA_integer_,
    derivative_mc_seed = NA_integer_,
    derivative_grid_size = grid_size,
    canonical_parameter = "xi",
    D_ks = D_ks,
    D_cvm = D_cvm
  )
}
prep_hvmf_fast <- function(
  spec,
  data,
  theta_hat,
  ks_prep = NULL,
  cvm_prep = NULL,
  control = list()
) {
  derivative_control <- fast_parse_deriv_control(
    control,
    default_method = "quadrature"
  )
  if (identical(derivative_control$derivative_method, "quadrature")) {
    return(prep_hvmf_quadrature_fast(data = data,
                                     theta_hat = theta_hat, ks_prep = ks_prep,
                                     cvm_prep = cvm_prep, control = control))
  }

  prep_hvmf_hq_fast(
    spec = spec,
    data = data,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control
  )
}
make_hvmf_spec <- function() {
  new_model_spec(
    name = "hvmf_geodesic",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_hvmf_theta(
        data = data,
        weights = weights,
        null = null,
        control = control
      )
    },
    distance_matrix = function(data, omega, control = list()) {
      x <- normalize_hvmf_data(data, control)
      omega_matrix <- normalize_hvmf_data(omega, control)

      if (ncol(x) != ncol(omega_matrix)) {
        stop("data and omega have incompatible ambient dimensions.")
      }

      t(hvmf_distance_matrix_hq(omega_matrix, x))
    },
    profile_eval = function(omega, t, theta, control = list()) {
      theta <- normalize_hvmf_theta(theta, control = control)
      if (theta$q == 2L) {
        return(profile_hvmf(
          omega = omega,
          mu = theta$mu,
          kappa = theta$kappa,
          t_values = as.numeric(t)
        ))
      }
      hvmf_profile_hq_integral(
        omega = omega,
        mu = theta$mu,
        kappa = theta$kappa,
        t_values = as.numeric(t)
      )
    },
    normalize_data = function(data, control, keep_scale = FALSE) {
      tol <- min(control$hvmf_tol %||% 1e-10, 1e-12)
      normalize_hvmf_hq_data(data, tol = tol, common_scale = TRUE,
                             keep_scale = keep_scale)
    },
    n_obs = function(data, control = list()) nrow(data),
    observation_at = function(data, idx, control = list()) data[idx, , drop = TRUE],
    extras = list(
      normalize_centers = function(omega, control, reference_scale) {
        tol <- min(control$hvmf_tol %||% 1e-10, 1e-12)
        normalize_hvmf_hq_data(omega, tol = tol,
                               reference_scale = reference_scale)
      },
      fast_multiplier_prepare = function(
        data,
        theta_hat,
        ks_prep = NULL,
        cvm_prep = NULL,
        control = list()
      ) {
        prep_hvmf_fast(
          spec = make_hvmf_spec(),
          data = data,
          theta_hat = theta_hat,
          ks_prep = ks_prep,
          cvm_prep = cvm_prep,
          control = control
        )
      }
    )
  )
}

hvmf_validate_dimension <- function(q) {
  q_numeric <- as.numeric(q)
  if (length(q_numeric) != 1L || !is.finite(q_numeric) ||
      q_numeric < 2 || q_numeric != floor(q_numeric)) {
    stop("q must be an integer greater than or equal to 2.")
  }
  as.integer(q_numeric)
}
hvmf_validate_kappa <- function(kappa) {
  kappa <- as.numeric(kappa)
  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("kappa must be a strictly positive finite scalar.")
  }
  kappa
}
hvmf_log_normalizing_constant <- function(q, kappa) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  order <- (q - 1) / 2
  scaled_bessel_k <- besselK(kappa, nu = order, expon.scaled = TRUE)
  if (!is.finite(scaled_bessel_k) || scaled_bessel_k <= 0) {
    stop("Could not evaluate the scaled Bessel K function for the HvMF ",
         "normalising constant.")
  }

  kappa - log(2) - order * log(2 * pi / kappa) - log(scaled_bessel_k)
}
hvmf_mle_h2 <- function(data, weights = NULL, tol = 1e-10) {
  data <- normalize_hvmf_h2_data(data, tol = tol)
  n <- nrow(data)

  if (is.null(weights)) {
    weights <- rep.int(1, n)
  }

  weights <- as.numeric(weights)
  W <- sum(weights)

  S <- colSums(data * weights)
  S_inner <- hvmf_minkowski_inner_product(S, S)
  R_sq <- -S_inner
  if (!is.finite(R_sq) || R_sq <= 0) {
    stop("The weighted resultant has non-positive or non-finite hyperbolic ",
         "norm.")
  }

  R <- sqrt(R_sq)
  if (!is.finite(R)) {
    stop("The weighted resultant has non-finite hyperbolic length.")
  }
  if (R <= W + tol) {
    stop("Degenerate or near-degenerate HvMF MLE: R/W must be greater than 1.")
  }

  xi_hat <- S / R
  xi_inner <- hvmf_minkowski_inner_product(xi_hat, xi_hat)

  kappa_hat <- W / (R - W)

  sinh_chi_hat <- sqrt(sum(xi_hat[-1L]^2))
  chi_hat <- asinh(sinh_chi_hat)
  theta_hat <- atan2(xi_hat[[3L]], xi_hat[[2L]])
  theta_hat_deg <- (theta_hat * 180 / pi) %% 360

  list(
    xi = xi_hat,
    mu = xi_hat,
    kappa = kappa_hat,
    chi = chi_hat,
    sinh_chi = sinh_chi_hat,
    theta = theta_hat,
    theta_deg = theta_hat_deg,
    R = R,
    W = W,
    xi_inner = xi_inner,
    resultant = S
  )
}
hvmf_mean_resultant_ratio <- function(q, kappa) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  nu <- (q - 1) / 2
  numerator <- besselK(kappa, nu = nu + 1, expon.scaled = TRUE)
  denominator <- besselK(
    kappa,
    nu = nu,
    expon.scaled = TRUE
  )
  value <- numerator / denominator
  if (!is.finite(value) || value <= 1) {
    stop("Could not evaluate the HvMF mean-resultant ratio.")
  }
  value
}
hvmf_kappa_from_mean_resultant_ratio <- function(q, ratio) {
  q <- hvmf_validate_dimension(q)
  ratio <- as.numeric(ratio)

  objective <- function(kappa) hvmf_mean_resultant_ratio(q, kappa) - ratio
  lower <- 1e-8
  upper <- max(1, 1 / (ratio - 1))
  while (objective(upper) > 0) {
    upper <- 2 * upper
    if (!is.finite(upper) || upper > 1e12) {
      stop("Could not bracket the HvMF concentration MLE.")
    }
  }
  stats::uniroot(objective, lower = lower, upper = upper, tol = 1e-10)$root
}
hvmf_mle_hq <- function(data, weights = NULL, tol = 1e-10) {
  x <- normalize_hvmf_hq_data(data, tol = tol)
  q <- ncol(x) - 1L
  if (q == 2L) return(hvmf_mle_h2(x, weights = weights, tol = tol))

  n <- nrow(x)
  if (is.null(weights)) weights <- rep.int(1, n)
  weights <- as.numeric(weights)
  W <- sum(weights)

  resultant <- colSums(x * weights)
  resultant_norm_sq <- -hvmf_minkowski_inner_product(resultant, resultant)
  if (!is.finite(resultant_norm_sq) || resultant_norm_sq <= 0) {
    stop("The weighted resultant has non-positive or non-finite hyperbolic ",
         "norm.")
  }
  R <- sqrt(resultant_norm_sq)
  ratio <- R / W
  if (!is.finite(ratio) || ratio <= 1 + tol) {
    stop("Degenerate or near-degenerate HvMF MLE: R/W must be greater than ",
         "one.")
  }
  mu <- resultant / R
  kappa <- hvmf_kappa_from_mean_resultant_ratio(q, ratio)
  list(
    xi = mu,
    mu = mu,
    kappa = kappa,
    q = q,
    R = R,
    W = W,
    resultant = resultant,
    resultant_ratio = ratio,
    xi_inner = hvmf_minkowski_inner_product(mu, mu)
  )
}

hvmf_radial_density <- function(
  u,
  q,
  kappa,
  chi,
  log = FALSE
) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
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

  if (log) log_density else exp(log_density)
}
hvmf_radial_cdf <- function(
  u,
  q,
  kappa,
  chi,
  rel.tol = 1e-8,
  abs.tol = 1e-10
) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  chi <- as.numeric(chi)

  u <- as.numeric(u)
  output <- numeric(length(u))
  output[is.infinite(u) & u > 0] <- 1
  finite_positive <- is.finite(u) & u > 0
  if (any(finite_positive)) {
    output[finite_positive] <- vapply(u[finite_positive], function(upper_bound) {
      integral <- stats::integrate(
        hvmf_radial_density,
        lower = 0,
        upper = upper_bound,
        q = q,
        kappa = kappa,
        chi = chi,
        rel.tol = rel.tol,
        abs.tol = abs.tol,
        stop.on.error = FALSE
      )
      if (!identical(integral$message, "OK") || !is.finite(integral$value)) {
        stop(sprintf(
          "Could not integrate the HvMF radial density up to u = %.8g.",
          upper_bound))
      }
      integral$value
    }, numeric(1))
  }
  pmin(pmax(output, 0), 1)
}
hvmf_build_radial_quantile_table <- function(q,
                                             kappa,
                                             chi,
                                             p_max = 0.999,
                                             probability_step = 0.01,
                                             upper = 3) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)

  cdf_u <- function(upper_bounds) {
    hvmf_radial_cdf(
      u = upper_bounds,
      q = q,
      kappa = kappa,
      chi = chi,
      rel.tol = 1e-8,
      abs.tol = 1e-10
    )
  }

  effective_upper <- upper
  upper_cdf <- cdf_u(effective_upper)
  while (upper_cdf < p_max) {
    effective_upper <- 2 * effective_upper
    if (!is.finite(effective_upper) || effective_upper > 96) {
      stop("Could not bracket the requested HvMF radial quantiles.")
    }
    upper_cdf <- cdf_u(effective_upper)
  }

  probabilities <- seq(0, p_max, by = probability_step)
  if (tail(probabilities, 1L) < p_max) {
    probabilities <- c(probabilities, p_max)
  }
  probabilities <- unique(pmin(probabilities, p_max))

  quantile_values <- vapply(probabilities, function(probability) {
    if (probability == 0) {
      return(0)
    }
    stats::uniroot(
      function(u) cdf_u(u) - probability,
      lower = 0,
      upper = effective_upper,
      extendInt = "upX"
    )$root
  }, numeric(1))

  output <- data.frame(
    base = probabilities,
    quantile_values = quantile_values
  )
  attr(output, "upper") <- effective_upper
  output
}
# Radial part by inversion of a cached quantile table (one per q, kappa and
# chi); angular part von Mises-Fisher around the spatial mean direction.
rhvmf_polar <- local({
  quantile_cache <- new.env(parent = emptyenv())

  function(n, mu, kappa) {
    n <- as.integer(n)
    mu <- as.numeric(mu)
    q <- length(mu) - 1L
    mu <-
      as.numeric(normalize_hvmf_hq_data(mu, q = q, tol = 1e-10)[1L, , drop = TRUE])
    kappa <- hvmf_validate_kappa(kappa)
    p_max <- 0.999

    spatial_norm <- sqrt(sum(mu[-1L]^2))
    chi <- asinh(spatial_norm)
    mean_direction <- if (spatial_norm > sqrt(.Machine$double.eps)) {
      mu[-1L] / spatial_norm
    } else {
      c(1, rep.int(0, q - 1L))
    }

    cache_key <- paste(
      q,
      formatC(kappa, digits = 17, format = "fg"),
      formatC(chi, digits = 17, format = "fg"),
      sep = "_"
    )
    if (exists(cache_key, envir = quantile_cache, inherits = FALSE)) {
      quantile_table <- get(cache_key, envir = quantile_cache, inherits = FALSE)
    } else {
      quantile_table <- hvmf_build_radial_quantile_table(
        q = q,
        kappa = kappa,
        chi = chi,
        p_max = p_max
      )
      assign(cache_key, quantile_table, envir = quantile_cache)
    }

    radial_probability <- stats::runif(n, min = 0, max = p_max)
    u <- stats::approx(
      x = quantile_table$base,
      y = quantile_table$quantile_values,
      xout = radial_probability,
      rule = 2
    )$y
    lambda <- kappa * sinh(chi) * sinh(u)
    angular_part <- matrix(NA_real_, nrow = n, ncol = q)
    zero_lambda <- !is.finite(lambda) | lambda <= .Machine$double.eps

    if (any(zero_lambda)) {
      if (q == 2L) {
        uniform_angles <- stats::runif(sum(zero_lambda), min = -pi, max = pi)
        angular_part[zero_lambda, ] <- cbind(cos(uniform_angles),
                                             sin(uniform_angles))
      } else {
        angular_part[zero_lambda, ] <- rotasym::r_unif_sphere(
          n = sum(zero_lambda),
          p = q
        )
      }
    }

    for (index in which(!zero_lambda)) {
      angular_part[index, ] <- rotasym::r_vMF(
        n = 1L,
        mu = mean_direction,
        kappa = lambda[[index]]
      )
    }

    cbind(cosh(u), sinh(u) * angular_part)
  }
})
hvmf_profile_hq_integral <- function(
  omega,
  mu,
  kappa,
  t_values,
  rel.tol = 1e-8,
  abs.tol = 1e-10
) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  q <- length(mu) - 1L
  normalize_hvmf_hq_data(omega, q = q)
  normalize_hvmf_hq_data(mu, q = q)
  chi <- acosh(pmax(-hvmf_minkowski_inner_product(mu, omega), 1))
  hvmf_radial_cdf(
    u = t_values,
    q = q,
    kappa = kappa,
    chi = chi,
    rel.tol = rel.tol,
    abs.tol = abs.tol
  )
}
profile_hvmf <- function(
  omega,
  mu,
  kappa,
  t_values
) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)

  chi <- acosh(pmax(-hvmf_minkowski_inner_product(mu, omega), 1))
  hvmf_radial_cdf(
    t_values,
    q = 2L,
    kappa = kappa,
    chi = chi,
    rel.tol = 1e-6,
    abs.tol = 1e-8
  )
}
