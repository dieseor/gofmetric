hvmf_radial_density <- function(u, q, kappa, chi, log = FALSE) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  chi <- as.numeric(chi)
  if (length(chi) != 1L || !is.finite(chi) || chi < 0) {
    stop("`chi` must be a finite nonnegative scalar.")
  }
  if (!requireNamespace("rotasym", quietly = TRUE)) {
    stop("Package 'rotasym' is required for the HvMF radial density.")
  }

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

  if (isTRUE(log)) log_density else exp(log_density)
}
hvmf_radial_cdf <- function(u,
                            q,
                            kappa,
                            chi,
                            rel.tol = 1e-8,
                            abs.tol = 1e-10) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  chi <- as.numeric(chi)
  if (length(chi) != 1L || !is.finite(chi) || chi < 0) {
    stop("`chi` must be a finite nonnegative scalar.")
  }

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
        stop(sprintf("Could not integrate the HvMF radial density up to u = %.8g.", upper_bound))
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
  chi <- as.numeric(chi)
  p_max <- as.numeric(p_max)
  probability_step <- as.numeric(probability_step)
  upper <- as.numeric(upper)

  if (length(chi) != 1L || !is.finite(chi) || chi < 0) {
    stop("`chi` must be a finite nonnegative scalar.")
  }
  if (length(p_max) != 1L || !is.finite(p_max) || p_max <= 0 || p_max >= 1) {
    stop("`p_max` must be a finite scalar in (0, 1).")
  }
  if (length(probability_step) != 1L || !is.finite(probability_step) ||
      probability_step <= 0 || probability_step > p_max) {
    stop("`probability_step` must be a finite scalar in (0, p_max].")
  }
  if (length(upper) != 1L || !is.finite(upper) || upper <= 0) {
    stop("`upper` must be a strictly positive finite scalar.")
  }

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
hvmf_mean_projection_density <- function(y, q, kappa, log = FALSE) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  y <- as.numeric(y)

  log_density <- rep.int(-Inf, length(y))
  valid <- is.finite(y) & y >= 1
  if (any(valid)) {
    y_valid <- y[valid]
    power <- (q - 2) / 2
    log_polynomial <- if (power == 0) {
      numeric(length(y_valid))
    } else {
      polynomial_log_base <- rep.int(-Inf, length(y_valid))
      above_boundary <- y_valid > 1
      polynomial_log_base[above_boundary] <-
        2 * log(y_valid[above_boundary]) +
        log1p(-1 / y_valid[above_boundary]^2)
      power * polynomial_log_base
    }
    log_sphere_area <- log(2) + (q / 2) * log(pi) - lgamma(q / 2)
    log_density[valid] <-
      hvmf_log_normalizing_constant(q = q, kappa = kappa) +
      log_sphere_area + log_polynomial - kappa * y_valid
  }

  if (isTRUE(log)) log_density else exp(log_density)
}
hvmf_polar_sample_core <- local({
  quantile_cache <- new.env(parent = emptyenv())

  function(n,
           mu,
           kappa,
           delta = 0,
           tangent = NULL,
           check = TRUE,
           p_max = 0.999,
           probability_step = 0.01,
           upper = 3) {
    n_numeric <- as.numeric(n)
    if (length(n_numeric) != 1L || !is.finite(n_numeric) ||
        n_numeric < 1 || n_numeric != floor(n_numeric)) {
      stop("`n` must be a strictly positive integer.")
    }
    n <- as.integer(n_numeric)

    mu <- as.numeric(mu)
    if (length(mu) < 3L || any(!is.finite(mu))) {
      stop("`mu` must be a finite numeric vector of length q + 1 with q >= 2.")
    }
    q <- length(mu) - 1L
    if (isTRUE(check)) {
      mu <- as.numeric(normalize_hvmf_hq_data(mu, q = q, tol = 1e-10)[1L, , drop = TRUE])
    }

    kappa <- hvmf_validate_kappa(kappa)
    delta <- as.numeric(delta)
    if (length(delta) != 1L || !is.finite(delta) || delta < 0 || delta > pi) {
      stop("`delta` must be a finite scalar in [0, pi].")
    }
    p_max <- as.numeric(p_max)
    probability_step <- as.numeric(probability_step)
    upper <- as.numeric(upper)
    if (length(p_max) != 1L || !is.finite(p_max) || p_max <= 0 || p_max >= 1) {
      stop("`p_max` must be a finite scalar in (0, 1).")
    }
    if (length(probability_step) != 1L || !is.finite(probability_step) ||
        probability_step <= 0 || probability_step > p_max) {
      stop("`probability_step` must be a finite scalar in (0, p_max].")
    }
    if (length(upper) != 1L || !is.finite(upper) || upper <= 0) {
      stop("`upper` must be a strictly positive finite scalar.")
    }
    if (!requireNamespace("rotasym", quietly = TRUE)) {
      stop("Package 'rotasym' is required for the polar HvMF sampler.")
    }

    spatial_norm <- sqrt(sum(mu[-1L]^2))
    chi <- asinh(spatial_norm)
    mean_direction <- if (spatial_norm > sqrt(.Machine$double.eps)) {
      mu[-1L] / spatial_norm
    } else {
      c(1, rep.int(0, q - 1L))
    }

    tangent_direction <- NULL
    if (delta > 0) {
      if (is.null(tangent)) {
        if (q != 2L) {
          stop("`tangent` is required for a positive angular displacement when q > 2.")
        }
        tangent_direction <- c(-mean_direction[[2L]], mean_direction[[1L]])
      } else {
        tangent <- as.numeric(tangent)
        if (length(tangent) != q || any(!is.finite(tangent))) {
          stop("`tangent` must be a finite numeric vector of length q.")
        }
        tangent_residual <- tangent - sum(tangent * mean_direction) * mean_direction
        tangent_norm <- sqrt(sum(tangent_residual^2))
        if (!is.finite(tangent_norm) || tangent_norm <= 1e-10) {
          stop("`tangent` must have a nonzero component orthogonal to the spatial mean direction.")
        }
        tangent_direction <- tangent_residual / tangent_norm
      }
    }

    cache_key <- paste(
      q,
      formatC(kappa, digits = 17, format = "fg"),
      formatC(chi, digits = 17, format = "fg"),
      formatC(p_max, digits = 17, format = "fg"),
      formatC(probability_step, digits = 17, format = "fg"),
      formatC(upper, digits = 17, format = "fg"),
      sep = "_"
    )
    if (exists(cache_key, envir = quantile_cache, inherits = FALSE)) {
      quantile_table <- get(cache_key, envir = quantile_cache, inherits = FALSE)
    } else {
      quantile_table <- hvmf_build_radial_quantile_table(
        q = q,
        kappa = kappa,
        chi = chi,
        p_max = p_max,
        probability_step = probability_step,
        upper = upper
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
    signs <- if (delta == 0) {
      rep.int(0, n)
    } else {
      sample(c(-1, 1), size = n, replace = TRUE)
    }
    angular_part <- matrix(NA_real_, nrow = n, ncol = q)
    zero_lambda <- !is.finite(lambda) | lambda <= .Machine$double.eps

    if (any(zero_lambda)) {
      if (q == 2L) {
        uniform_angles <- stats::runif(sum(zero_lambda), min = -pi, max = pi)
        angular_part[zero_lambda, ] <- cbind(cos(uniform_angles), sin(uniform_angles))
      } else {
        angular_part[zero_lambda, ] <- rotasym::r_unif_sphere(
          n = sum(zero_lambda),
          p = q
        )
      }
    }

    for (index in which(!zero_lambda)) {
      conditional_mean <- if (delta == 0) {
        mean_direction
      } else {
        cos(delta) * mean_direction +
          signs[[index]] * sin(delta) * tangent_direction
      }
      angular_part[index, ] <- rotasym::r_vMF(
        n = 1L,
        mu = conditional_mean,
        kappa = lambda[[index]]
      )
    }

    x <- cbind(cosh(u), sinh(u) * angular_part)

    if (isTRUE(check)) {
      minkowski_norms <- -x[, 1L]^2 + rowSums(x[, -1L, drop = FALSE]^2)
      if (any(!is.finite(x)) || any(abs(minkowski_norms + 1) > 1e-8)) {
        stop("Sampler output does not satisfy <x, x>_M = -1 up to tolerance.")
      }
      if (any(x[, 1L] <= 0)) {
        stop("Sampler output must satisfy x[1] > 0.")
      }
    }

    x
  }
})
rhvmf_polar <- function(n,
                        mu,
                        kappa,
                        check = TRUE,
                        p_max = 0.999,
                        probability_step = 0.01,
                        upper = 3) {
  hvmf_polar_sample_core(
    n = n,
    mu = mu,
    kappa = kappa,
    delta = 0,
    check = check,
    p_max = p_max,
    probability_step = probability_step,
    upper = upper
  )
}
rhvmf_angular_mixture <- function(n,
                                  mu,
                                  kappa,
                                  delta,
                                  tangent = NULL,
                                  check = TRUE,
                                  p_max = 0.999,
                                  probability_step = 0.01,
                                  upper = 3) {
  hvmf_polar_sample_core(
    n = n,
    mu = mu,
    kappa = kappa,
    delta = delta,
    tangent = tangent,
    check = check,
    p_max = p_max,
    probability_step = probability_step,
    upper = upper
  )
}
rhvmf_h2_polar <- function(n, mu, kappa, check = TRUE) {
  rhvmf_polar(n = n, mu = mu, kappa = kappa, check = check)
}
rhvmf_h2_angular_mixture <- function(n, mu, kappa, delta, check = TRUE) {
  rhvmf_angular_mixture(
    n = n,
    mu = mu,
    kappa = kappa,
    delta = delta,
    tangent = NULL,
    check = check
  )
}
hvmf_distance_profile_tabulated <- function(t_values,
                                            q,
                                            kappa,
                                            chi,
                                            grid_size = 4097L) {
  q <- hvmf_validate_dimension(q)
  kappa <- hvmf_validate_kappa(kappa)
  chi <- as.numeric(chi)
  t_values <- as.numeric(t_values)
  grid_size <- as.integer(grid_size)
  if (length(chi) != 1L || !is.finite(chi) || chi < 0) {
    stop("`chi` must be a finite nonnegative scalar.")
  }
  if (any(!is.finite(t_values)) || any(t_values < 0)) {
    stop("`t_values` must be finite and nonnegative.")
  }
  if (!is.finite(grid_size) || grid_size < 3L) {
    stop("`grid_size` must be an integer of at least three.")
  }
  upper <- max(t_values)
  if (upper == 0) return(rep.int(0, length(t_values)))

  grid <- seq(0, upper, length.out = grid_size)
  density <- hvmf_radial_density(grid, q = q, kappa = kappa, chi = chi)
  increments <- diff(grid) * (density[-1L] + density[-length(density)]) / 2
  cdf <- c(0, cumsum(increments))
  values <- stats::approx(grid, cdf, xout = t_values, rule = 2)$y
  pmin(pmax(values, 0), 1)
}
hvmf_distance_profile_hq <- function(omega, mu, kappa, t_values,
                                     grid_size = 4097L) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  q <- length(mu) - 1L
  normalize_hvmf_hq_data(omega, q = q)
  normalize_hvmf_hq_data(mu, q = q)
  chi <- acosh(pmax(-hvmf_minkowski_inner_product(mu, omega), 1))
  hvmf_distance_profile_tabulated(
    t_values = t_values, q = q, kappa = kappa, chi = chi,
    grid_size = grid_size
  )
}
hvmf_distance_profile_hq_integral <- function(omega, mu, kappa, t_values,
                                              rel.tol = 1e-8,
                                              abs.tol = 1e-10) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  q <- length(mu) - 1L
  normalize_hvmf_hq_data(omega, q = q)
  normalize_hvmf_hq_data(mu, q = q)
  chi <- acosh(pmax(-hvmf_minkowski_inner_product(mu, omega), 1))
  hvmf_radial_cdf(
    u = t_values, q = q, kappa = kappa, chi = chi,
    rel.tol = rel.tol, abs.tol = abs.tol
  )
}
theoretical_distance_profile_hvmf <- function(omega, mu, kappa, t_values,
                                              backend = c("r", "cpp")) {
  call_profile_backend(
    .theoretical_distance_profile_hvmf_impl, match.call(), parent.frame(),
    backend, missing(backend),
    r_only = "theoretical_distance_profile_hvmf"
  )
}
.theoretical_distance_profile_hvmf_impl <- function(omega, mu, kappa, t_values) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  t_values <- as.numeric(t_values)

  if (length(omega) != 3L || length(mu) != 3L) {
    stop("`omega` and `mu` must both have length 3.")
  }

  mu_omega <- minkowski_inner_product(mu, omega)
  q <- length(mu) - 1L

  sapply(t_values, function(t) {
    density_R <- function(r) {
      nu <- (q - 1) / 2
      log_bessel_k <- log(besselK(kappa, nu = nu, expon.scaled = TRUE)) - kappa

      log_sinh_power_term <- (q - 1) * log(sinh(r))
      log_exp_term <- kappa * mu_omega * cosh(r)
      log_numerator <- nu * log(kappa) - nu * log(2 * pi) - log(2) - log_bessel_k +
        log_sinh_power_term + log_exp_term

      mu_omega_sq_minus_1 <- mu_omega^2 - 1
      if (mu_omega_sq_minus_1 < 0) {
        if (abs(mu_omega_sq_minus_1) < 1e-12) {
          mu_omega_sq_term <- 0
        } else {
          stop(paste(
            "Mathematical error: mu_omega^2 - 1 =",
            mu_omega_sq_minus_1,
            "unexpected negative value inside square root."
          ))
        }
      } else {
        mu_omega_sq_term <- mu_omega_sq_minus_1
      }

      kappa_vmf <- kappa * sinh(r) * sqrt(mu_omega_sq_term)
      log_denominator <- rotasym::c_vMF(p = q, kappa = kappa_vmf, log = TRUE)

      exp(log_numerator - log_denominator)
    }

    cdf_result <- integrate(
      density_R,
      lower = 0,
      upper = t,
      rel.tol = 1e-6,
      abs.tol = 1e-8,
      stop.on.error = FALSE
    )

    cdf_result$value
  })
}
hvmf_projection_density_h2 <- function(y, alpha, kappa) {
  y <- as.numeric(y)
  alpha <- as.numeric(alpha)
  kappa <- as.numeric(kappa)

  if (length(alpha) != 1L || !is.finite(alpha) || alpha < 1) {
    stop("`alpha` must be a finite scalar with alpha >= 1.")
  }
  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("`kappa` must be a strictly positive finite scalar.")
  }

  output <- numeric(length(y))
  valid <- is.finite(y) & (y >= 1)
  if (!any(valid)) {
    return(output)
  }

  beta_sq <- max(alpha^2 - 1, 0)
  beta <- sqrt(beta_sq)
  y_valid <- y[valid]
  radial_term <- sqrt(pmax(y_valid^2 - 1, 0))

  if (beta == 0) {
    log_density <- log(kappa) + kappa - kappa * y_valid
  } else {
    z <- kappa * beta * radial_term
    log_i0 <- log(besselI(z, nu = 0, expon.scaled = TRUE)) + z
    log_density <- log(kappa) + kappa - kappa * alpha * y_valid + log_i0
  }

  output[valid] <- exp(log_density)
  output
}
hvmf_tabulate_projection_cdf_h2 <- function(alpha,
                                            kappa,
                                            y_max,
                                            grid_size = 4097L,
                                            grid = NULL) {
  alpha <- as.numeric(alpha)
  kappa <- as.numeric(kappa)
  y_max <- as.numeric(y_max)

  if (length(alpha) != 1L || !is.finite(alpha) || alpha < 1) {
    stop("`alpha` must be a finite scalar with alpha >= 1.")
  }
  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("`kappa` must be a strictly positive finite scalar.")
  }
  if (length(y_max) != 1L || !is.finite(y_max) || y_max < 1) {
    stop("`y_max` must be a finite scalar with y_max >= 1.")
  }

  if (is.null(grid)) {
    grid_size <- as.integer(grid_size)
    if (!is.finite(grid_size) || grid_size < 2L) {
      stop("`grid_size` must be an integer >= 2.")
    }
    y_grid <- seq(1, y_max, length.out = grid_size)
  } else {
    y_grid <- sort(as.numeric(grid))
    if (length(y_grid) < 2L) {
      stop("`grid` must contain at least two points.")
    }
    if (any(!is.finite(y_grid))) {
      stop("`grid` must be finite.")
    }
    if (min(y_grid) < 1 || max(y_grid) > y_max) {
      stop("`grid` must be contained in [1, y_max].")
    }
    if (y_grid[[1L]] > 1) {
      y_grid <- c(1, y_grid)
    }
    if (y_grid[[length(y_grid)]] < y_max) {
      y_grid <- c(y_grid, y_max)
    }
    y_grid <- unique(y_grid)
  }

  density_values <- hvmf_projection_density_h2(
    y = y_grid,
    alpha = alpha,
    kappa = kappa
  )

  cdf_values <- numeric(length(y_grid))
  if (length(y_grid) >= 2L) {
    increments <- diff(y_grid) * (density_values[-1L] + density_values[-length(y_grid)]) / 2
    cdf_values[-1L] <- cumsum(increments)
  }

  cdf_values <- pmin(pmax(cdf_values, 0), 1)
  cdf_values[[1L]] <- 0

  data.frame(
    y = y_grid,
    cdf = cdf_values
  )
}
hvmf_prepare_projection_cdf_interpolator <- function(cdf_table) {
  if (!is.data.frame(cdf_table) || !all(c("y", "cdf") %in% names(cdf_table))) {
    stop("`cdf_table` must be a data frame with columns `y` and `cdf`.")
  }

  y_grid <- as.numeric(cdf_table$y)
  cdf_grid <- as.numeric(cdf_table$cdf)
  if (length(y_grid) == 0L) {
    stop("`cdf_table` cannot be empty.")
  }

  if (length(y_grid) == 1L) {
    return(list(
      type = "constant",
      x_min = y_grid[[1L]],
      x_max = y_grid[[1L]],
      y_min = cdf_grid[[1L]],
      y_max = cdf_grid[[1L]]
    ))
  }

  list(
    type = "spline",
    x_min = y_grid[[1L]],
    x_max = y_grid[[length(y_grid)]],
    y_min = min(cdf_grid),
    y_max = max(cdf_grid),
    fn = stats::splinefun(
      x = y_grid,
      y = cdf_grid,
      method = "monoH.FC"
    )
  )
}
hvmf_eval_projection_cdf_tabulated_linear <- function(y, cdf_table) {
  y <- as.numeric(y)

  if (!is.data.frame(cdf_table) || !all(c("y", "cdf") %in% names(cdf_table))) {
    stop("`cdf_table` must be a data frame with columns `y` and `cdf`.")
  }

  y_grid <- as.numeric(cdf_table$y)
  cdf_grid <- as.numeric(cdf_table$cdf)
  if (length(y_grid) == 0L) {
    stop("`cdf_table` cannot be empty.")
  }
  if (length(y_grid) == 1L) {
    output <- rep(cdf_grid[[1L]], length(y))
    output[y <= y_grid[[1L]]] <- 0
    return(pmin(pmax(output, 0), 1))
  }

  output <- approx(
    x = y_grid,
    y = cdf_grid,
    xout = y,
    method = "linear",
    ties = "ordered",
    rule = 2
  )$y

  output[y <= 1] <- 0
  pmin(pmax(output, 0), 1)
}
hvmf_eval_projection_cdf_tabulated_spline <- function(y,
                                                      cdf_table,
                                                      interpolator = NULL) {
  y <- as.numeric(y)
  interpolator <- interpolator %||% hvmf_prepare_projection_cdf_interpolator(cdf_table)

  if (identical(interpolator$type, "constant")) {
    output <- rep(interpolator$y_min, length(y))
    output[y <= interpolator$x_min] <- 0
    return(pmin(pmax(output, 0), 1))
  }

  y_eval <- pmin(pmax(y, interpolator$x_min), interpolator$x_max)
  output <- interpolator$fn(y_eval)
  output[y <= 1] <- 0
  pmin(pmax(output, 0), 1)
}
hvmf_cvm_profile_matrix_tabulated <- function(data,
                                              theta,
                                              grid_size = 4097L,
                                              distance_matrix = NULL,
                                              tol = 1e-10) {
  x <- normalize_hvmf_h2_data(data, tol = tol)
  if (!is.list(theta)) {
    stop("`theta` must be a list containing `mu` and `kappa`.")
  }
  mu_matrix <- normalize_hvmf_h2_data(theta$mu, tol = tol)
  mu <- as.numeric(mu_matrix[1L, , drop = TRUE])
  kappa <- as.numeric(theta$kappa)
  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("HvMF theta requires a strictly positive finite scalar `kappa`.")
  }
  n <- nrow(x)

  if (is.null(distance_matrix)) {
    y_matrix <- pmax(cosh(t(hvmf_distance_matrix(x, x))), 1)
  } else {
    distance_matrix <- as.matrix(distance_matrix)
    if (!all(dim(distance_matrix) == c(n, n))) {
      stop("`distance_matrix` must be an n x n matrix compatible with `data`.")
    }
    y_matrix <- pmax(cosh(distance_matrix), 1)
  }

  alpha_values <- as.numeric(x %*% c(mu[[1L]], -mu[[2L]], -mu[[3L]]))
  alpha_values <- pmax(alpha_values, 1)

  output <- matrix(0, nrow = n, ncol = n)
  for (i in seq_len(n)) {
    row_y <- pmax(y_matrix[i, ], 1)
    cdf_table <- hvmf_tabulate_projection_cdf_h2(
      alpha = alpha_values[[i]],
      kappa = kappa,
      y_max = max(row_y),
      grid_size = grid_size
    )
    cdf_interpolator <- hvmf_prepare_projection_cdf_interpolator(cdf_table)
    output[i, ] <- hvmf_eval_projection_cdf_tabulated_spline(
      y = row_y,
      cdf_table = cdf_table,
      interpolator = cdf_interpolator
    )
  }

  output
}
hvmf_cvm_profile_matrix_tabulated_linear <- function(data,
                                                     theta,
                                                     grid_size = 4097L,
                                                     distance_matrix = NULL,
                                                     tol = 1e-10) {
  x <- normalize_hvmf_h2_data(data, tol = tol)
  if (!is.list(theta)) {
    stop("`theta` must be a list containing `mu` and `kappa`.")
  }
  mu_matrix <- normalize_hvmf_h2_data(theta$mu, tol = tol)
  mu <- as.numeric(mu_matrix[1L, , drop = TRUE])
  kappa <- as.numeric(theta$kappa)
  if (length(kappa) != 1L || !is.finite(kappa) || kappa <= 0) {
    stop("HvMF theta requires a strictly positive finite scalar `kappa`.")
  }
  n <- nrow(x)

  if (is.null(distance_matrix)) {
    y_matrix <- pmax(cosh(t(hvmf_distance_matrix(x, x))), 1)
  } else {
    distance_matrix <- as.matrix(distance_matrix)
    if (!all(dim(distance_matrix) == c(n, n))) {
      stop("`distance_matrix` must be an n x n matrix compatible with `data`.")
    }
    y_matrix <- pmax(cosh(distance_matrix), 1)
  }

  alpha_values <- as.numeric(x %*% c(mu[[1L]], -mu[[2L]], -mu[[3L]]))
  alpha_values <- pmax(alpha_values, 1)

  output <- matrix(0, nrow = n, ncol = n)
  for (i in seq_len(n)) {
    row_y <- pmax(y_matrix[i, ], 1)
    cdf_table <- hvmf_tabulate_projection_cdf_h2(
      alpha = alpha_values[[i]],
      kappa = kappa,
      y_max = max(row_y),
      grid_size = grid_size
    )
    output[i, ] <- hvmf_eval_projection_cdf_tabulated_linear(row_y, cdf_table)
  }

  output
}
