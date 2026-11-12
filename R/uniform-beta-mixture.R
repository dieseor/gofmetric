
prepare_uniform_beta_mixture_fast_multiplier <- function(spec,
                                                         data,
                                                         theta_hat,
                                                         ks_prep = NULL,
                                                         cvm_prep = NULL,
                                                         control = list()) {
  x <- normalize_uniform_beta_mixture_data(data, control)
  theta_hat <- normalize_uniform_beta_mixture_theta(theta_hat, ambient_dim = ncol(x))
  fast_shape_regular_eps <- as.numeric(control$uniform_beta_mixture_fast_shape_regular_eps %||% 0)
  shape_values <- c(theta_hat$alpha, theta_hat$beta)
  if (any(!is.finite(shape_values))) {
    stop("The fitted uniform_beta_mixture shape parameters are not finite.")
  }
  if (min(shape_values) <= 1 + fast_shape_regular_eps) {
    return(list(
      fallback_to_reestimated = TRUE,
      fallback_reason = "uniform_beta_mixture_shape_nonregular"
    ))
  }

  chart <- fast_multiplier_sphere_chart(theta_hat$mu)
  par0 <- c(
    0,
    0,
    stats::qlogis(theta_hat$weight_uniform),
    log(theta_hat$alpha),
    log(theta_hat$beta)
  )
  weight_eps <- as.numeric(control$uniform_beta_mixture_weight_eps %||% 0.01)
  shape_lower <- as.numeric(control$uniform_beta_mixture_shape_lower %||% 0.05)
  shape_upper <- as.numeric(control$uniform_beta_mixture_shape_upper %||% 1e3)
  y_eps <- as.numeric(control$uniform_beta_mixture_eps %||% 1e-12)

  state_from_par <- function(par) {
    mapped <- fast_multiplier_sphere_chart_map(chart, par[1:2])
    normalize_uniform_beta_mixture_theta(
      list(
        mu = mapped$mu,
        weight_uniform = rotational_bounded_weight(par[[3L]], weight_eps = weight_eps),
        alpha = rotational_positive_parameter(par[[4L]], lower = shape_lower, upper = shape_upper),
        beta = rotational_positive_parameter(par[[5L]], lower = shape_lower, upper = shape_upper)
      ),
      ambient_dim = ncol(x)
    )
  }

  score_matrix_fn <- function(sample, par) {
    theta_state <- state_from_par(par)
    sample <- normalize_uniform_beta_mixture_data(sample, control)
    jac_mu <- fast_multiplier_sphere_chart_jacobian(chart, par[1:2])
    z <- pmin(pmax(as.numeric(sample %*% theta_state$mu), -1), 1)
    y <- rotational_clamp_unit_interval((z + 1) / 2, eps = y_eps)
    log_b <- stats::dbeta(y, theta_state$alpha, theta_state$beta, log = TRUE)
    log_m <- rotational_logsumexp2(
      log(theta_state$weight_uniform),
      log1p(-theta_state$weight_uniform) + log_b
    )
    r_beta <- exp(log1p(-theta_state$weight_uniform) + log_b - log_m)
    r_uniform <- 1 - r_beta

    g_beta <- (theta_state$alpha - 1) / y - (theta_state$beta - 1) / (1 - y)
    coeff_mu <- 0.5 * r_beta * g_beta
    score_mu <- t(vapply(seq_len(nrow(sample)), function(i) {
      drop(t(jac_mu) %*% (coeff_mu[[i]] * sample[i, ]))
    }, numeric(2L)))

    cbind(
      score_mu,
      r_uniform - theta_state$weight_uniform,
      theta_state$alpha * r_beta * (
        log(y) - digamma(theta_state$alpha) + digamma(theta_state$alpha + theta_state$beta)
      ),
      theta_state$beta * r_beta * (
        log1p(-y) - digamma(theta_state$beta) + digamma(theta_state$alpha + theta_state$beta)
      )
    )
  }

  sample_fn <- function(n_aux, par) {
    theta_state <- state_from_par(par)
    r_sph_uniform_beta_mixture(
      n = n_aux,
      mu = theta_state$mu,
      weight_uniform = theta_state$weight_uniform,
      alpha = theta_state$alpha,
      beta = theta_state$beta
    )
  }

  prepare_fast_multiplier_score_model(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control,
    par0 = par0,
    score_matrix_fn = score_matrix_fn,
    sample_fn = sample_fn
  )
}


normalize_uniform_beta_mixture_data <- function(data, control = list()) {
  x <- jp_normalize_unit_matrix(data, arg_name = "`data`", min_ncol = 3L)
  if (ncol(x) != 3L) {
    stop("Rotational uniform-beta-mixture data must be a non-empty S^2 sample with three columns.")
  }
  x
}


normalize_uniform_beta_mixture_theta <- function(theta, ambient_dim = 3L) {
  uniform_beta_mixture_normalize_theta(theta, ambient_dim = ambient_dim)
}


fit_uniform_beta_mixture_theta <- function(data,
                                           weights = NULL,
                                           null,
                                           control = list()) {
  x <- normalize_uniform_beta_mixture_data(data, control)

  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least the field `type`.")
  }

  if (identical(null$type, "simple")) {
    return(normalize_uniform_beta_mixture_theta(null$theta, ambient_dim = ncol(x)))
  }

  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }

  fit <- uniform_beta_mixture_mle_s2_weighted(
    x = x,
    weights = weights,
    control = control
  )

  normalize_uniform_beta_mixture_theta(fit, ambient_dim = ncol(x))
}


make_uniform_beta_mixture_spec <- function(distance_type = c("chordal", "geodesic")) {
  distance_type <- match.arg(distance_type)

  new_model_spec(
    name = sprintf("uniform_beta_mixture_%s", distance_type),
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_uniform_beta_mixture_theta(
        data = data,
        weights = weights,
        null = null,
        control = control
      )
    },
    distance_matrix = function(data, omega, control = list()) {
      x <- normalize_uniform_beta_mixture_data(data, control)
      omega_matrix <- normalize_uniform_beta_mixture_data(omega, control)

      if (ncol(x) != ncol(omega_matrix)) {
        stop("`data` and `omega` have incompatible ambient dimensions.")
      }

      dot_products <- pmin(pmax(x %*% t(omega_matrix), -1), 1)
      if (identical(distance_type, "chordal")) {
        sqrt(2 * (1 - dot_products))
      } else {
        acos(dot_products)
      }
    },
    profile_eval = function(omega, t, theta, control = list()) {
      theta <- normalize_uniform_beta_mixture_theta(theta)
      distance_profile_uniform_beta_mixture(
        omega = omega,
        t_values = as.numeric(t),
        mu = theta$mu,
        weight_uniform = theta$weight_uniform,
        alpha = theta$alpha,
        beta = theta$beta,
        distance_type = distance_type,
        method = control$uniform_beta_mixture_profile_method %||% "legendre",
        l_max = as.integer(control$uniform_beta_mixture_L_max %||% 150L),
        quad_n = as.integer(control$uniform_beta_mixture_quad_n %||% 1000L),
        tol = as.numeric(control$uniform_beta_mixture_tol %||% 1e-6),
        eps = as.numeric(control$uniform_beta_mixture_eps %||% 1e-12),
        validate_against_integral = isTRUE(control$uniform_beta_mixture_validate_against_integral),
        validation_tol = as.numeric(control$uniform_beta_mixture_validation_tol %||% 5e-6)
      )
    },
    normalize_data = normalize_uniform_beta_mixture_data,
    n_obs = function(data, control = list()) {
      nrow(normalize_uniform_beta_mixture_data(data, control))
    },
    observation_at = function(data, idx, control = list()) {
      normalize_uniform_beta_mixture_data(data, control)[idx, , drop = TRUE]
    },
    extras = list(
      profile_matrix_eval = function(omega_grid, t_grid, theta, control = list()) {
        theta <- normalize_uniform_beta_mixture_theta(theta)
        distance_profile_uniform_beta_mixture_grid(
          omega_grid = omega_grid,
          mu = theta$mu,
          weight_uniform = theta$weight_uniform,
          alpha = theta$alpha,
          beta = theta$beta,
          t_grid = t_grid,
          distance_type = distance_type,
          method = control$uniform_beta_mixture_profile_method %||% "legendre",
          l_max = as.integer(control$uniform_beta_mixture_L_max %||% 150L),
          quad_n = as.integer(control$uniform_beta_mixture_quad_n %||% 1000L),
          tol = as.numeric(control$uniform_beta_mixture_tol %||% 1e-6),
          eps = as.numeric(control$uniform_beta_mixture_eps %||% 1e-12)
        )
      },
      sample_profile_matrix_eval = function(data, distance_matrix, theta, control = list()) {
        if (!identical(distance_type, "geodesic")) {
          return(NULL)
        }

        theta <- normalize_uniform_beta_mixture_theta(theta)
        distance_profile_uniform_beta_mixture_cvm_grid(
          X = data,
          mu = theta$mu,
          weight_uniform = theta$weight_uniform,
          alpha = theta$alpha,
          beta = theta$beta,
          distance_matrix = distance_matrix,
          method = control$uniform_beta_mixture_profile_method %||% "legendre",
          l_max = as.integer(control$uniform_beta_mixture_L_max %||% 150L),
          quad_n = as.integer(control$uniform_beta_mixture_quad_n %||% 1000L),
          tol = as.numeric(control$uniform_beta_mixture_tol %||% 1e-6),
          eps = as.numeric(control$uniform_beta_mixture_eps %||% 1e-12)
        )
      },
      distance_type = distance_type,
      unknown_param = "theta",
      weighted_mle = TRUE,
      fast_multiplier_prepare = function(data,
                                         theta_hat,
                                         ks_prep = NULL,
                                         cvm_prep = NULL,
                                         control = list()) {
        prepare_uniform_beta_mixture_fast_multiplier(
          spec = make_uniform_beta_mixture_spec(distance_type = distance_type),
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


beta_mixture2_gauss_jacobi <- function(n, alpha, beta) {
  n <- as.integer(n)
  alpha <- as.numeric(alpha)
  beta <- as.numeric(beta)
  if (length(n) != 1L || !is.finite(n) || n < 1L) {
    stop("`n` must be a strictly positive integer.")
  }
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
    offdiag <- sqrt(
      4 * k_off * (k_off + alpha) * (k_off + beta) * (k_off + ab) /
        ((2 * k_off + ab)^2 * ((2 * k_off + ab)^2 - 1))
    )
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


uniform_beta_mixture_normalize_theta <- function(theta,
                                                 ambient_dim = 3L) {
  if (!is.list(theta)) {
    stop("Uniform-beta-mixture theta must be a list.")
  }

  params <- uniform_beta_mixture_validate_parameters(
    mu = theta$mu,
    weight_uniform = theta$weight_uniform,
    alpha = theta$alpha,
    beta = theta$beta
  )
  if (params$ambient_dim != ambient_dim) {
    stop("Uniform-beta-mixture theta has incompatible ambient dimension.")
  }
  params
}


distance_profile_uniform_beta_mixture <- function(omega,
                                                  t_values,
                                                  mu,
                                                  weight_uniform,
                                                  alpha,
                                                  beta,
                                                  distance_type = c("geodesic", "chordal"),
                                                  method = c("legendre", "integral"),
                                                  l_max = 150L,
                                                  quad_n = 1000L,
                                                  tol = 1e-10,
                                                  eps = 1e-12,
                                                  validate_against_integral = FALSE,
                                                  validation_tol = 5e-6) {
  distance_type <- match.arg(distance_type)
  method <- match.arg(method)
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
        method = method,
        l_max = l_max,
        quad_n = quad_n,
        tol = tol,
        eps = eps,
        validate_against_integral = validate_against_integral,
        validation_tol = validation_tol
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

  if (identical(method, "integral")) {
    return(rotational_distance_profile_integral(
      omega = omega,
      t_values = t_values,
      mu = theta$mu,
      density_gz = function(z) {
        uniform_beta_mixture_density_gz(
          z = z,
          weight_uniform = theta$weight_uniform,
          alpha = theta$alpha,
          beta = theta$beta,
          eps = eps
        )
      },
      distance_type = distance_type,
      quad_n = quad_n
    ))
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

  if (isTRUE(validate_against_integral)) {
    out_integral <- rotational_distance_profile_integral(
      omega = omega,
      t_values = t_values,
      mu = theta$mu,
      density_gz = function(z) {
        uniform_beta_mixture_density_gz(
          z = z,
          weight_uniform = theta$weight_uniform,
          alpha = theta$alpha,
          beta = theta$beta,
          eps = eps
        )
      },
      distance_type = distance_type,
      quad_n = quad_n
    )
    discrepancy <- max(abs(out - out_integral))
    if (discrepancy > validation_tol) {
      stop(sprintf(
        "Uniform-beta-mixture Legendre profile validation failed: max discrepancy %.3e exceeds %.3e.",
        discrepancy,
        validation_tol
      ))
    }
  }

  out
}


distance_profile_uniform_beta_mixture_grid <- function(omega_grid,
                                                       mu,
                                                       weight_uniform,
                                                       alpha,
                                                       beta,
                                                       t_grid,
                                                       distance_type = c("geodesic", "chordal"),
                                                       method = c("legendre", "integral"),
                                                       l_max = 150L,
                                                       quad_n = 1000L,
                                                       tol = 1e-10,
                                                       eps = 1e-12) {
  distance_type <- match.arg(distance_type)
  method <- match.arg(method)
  theta <- uniform_beta_mixture_validate_parameters(
    mu = mu,
    weight_uniform = weight_uniform,
    alpha = alpha,
    beta = beta
  )

  if (identical(method, "integral")) {
    omega_grid <- jp_normalize_unit_matrix(omega_grid, arg_name = "`omega_grid`", min_ncol = 3L)
    quad <- rotational_gauss_legendre(as.integer(quad_n))
    weighted_density <- quad$weights * uniform_beta_mixture_density_gz(
      z = quad$nodes,
      weight_uniform = theta$weight_uniform,
      alpha = theta$alpha,
      beta = theta$beta,
      eps = eps
    )
    out <- projection_profile_matrix_integral(
      omega_grid = omega_grid,
      t_grid = t_grid,
      mu = theta$mu,
      z_nodes = quad$nodes,
      weighted_density = weighted_density,
      distance_type = distance_type
    )
    thresholds <- sphere_distance_to_dot_threshold(t_grid, distance_type = distance_type)
    r_values <- as.numeric(omega_grid %*% theta$mu)
    pos_idx <- which(abs(r_values - 1) <= 1e-12)
    if (length(pos_idx) > 0L) {
      out[pos_idx, ] <- 1 - uniform_beta_mixture_cdf_y(
        y = (thresholds + 1) / 2,
        weight_uniform = theta$weight_uniform,
        alpha = theta$alpha,
        beta = theta$beta
      )
    }
    neg_idx <- which(abs(r_values + 1) <= 1e-12)
    if (length(neg_idx) > 0L) {
      out[neg_idx, ] <- uniform_beta_mixture_cdf_y(
        y = (1 - thresholds) / 2,
        weight_uniform = theta$weight_uniform,
        alpha = theta$alpha,
        beta = theta$beta
      )
    }
    return(out)
  }

  coeffs <- uniform_beta_mixture_legendre_coefficients(
    theta = theta,
    l_max = l_max,
    quad_n = quad_n,
    tol = tol
  )$coefficients
  rotational_profile_matrix_legendre(
    t_grid = t_grid,
    omega_grid = omega_grid,
    mu = theta$mu,
    coeffs = coeffs,
    Lmax = l_max,
    distance_type = distance_type
  )
}


distance_profile_uniform_beta_mixture_cvm_grid <- function(X,
                                                           mu,
                                                           weight_uniform,
                                                           alpha,
                                                           beta,
                                                           distance_matrix = NULL,
                                                           method = c("legendre", "integral"),
                                                           l_max = 150L,
                                                           quad_n = 1000L,
                                                           tol = 1e-10,
                                                           eps = 1e-12) {
  method <- match.arg(method)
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

  if (identical(method, "integral")) {
    quad <- rotational_gauss_legendre(as.integer(quad_n))
    weighted_density <- quad$weights * uniform_beta_mixture_density_gz(
      z = quad$nodes,
      weight_uniform = theta$weight_uniform,
      alpha = theta$alpha,
      beta = theta$beta,
      eps = eps
    )
    return(projection_sample_profile_matrix_integral(
      X = X,
      mu = theta$mu,
      z_nodes = quad$nodes,
      weighted_density = weighted_density
    ))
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


beta_mixture2_moment_match <- function(y,
                                                  weights,
                                                  shape_floor = 1e-3,
                                                  shape_ceiling = 1e4) {
  y <- rotational_clamp_unit_interval(y, eps = 1e-8)
  weights <- jp_normalize_probability_weights(weights, length(y))
  m <- min(max(rotational_weighted_mean(y, weights), 1e-4), 1 - 1e-4)
  v <- rotational_weighted_variance(y, weights, center = m)
  max_var <- m * (1 - m) * (1 - 1e-6)
  v <- min(max(v, 1e-6), max_var)
  precision <- min(max(m * (1 - m) / v - 1, 2 * shape_floor), shape_ceiling)

  list(
    alpha = min(max(m * precision, shape_floor), shape_ceiling),
    beta = min(max((1 - m) * precision, shape_floor), shape_ceiling)
  )
}


beta_mixture2_legendre_expectations_one_beta <- function(alpha, beta, l_max, quad_n) {
  alpha <- as.numeric(alpha)
  beta <- as.numeric(beta)
  l_max <- as.integer(l_max)
  quad_n <- as.integer(quad_n)
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 ||
      length(beta) != 1L || !is.finite(beta) || beta <= 0) {
    stop("Beta shape parameters must be finite and strictly positive.")
  }
  if (length(l_max) != 1L || !is.finite(l_max) || l_max < 0L) {
    stop("`l_max` must be a nonnegative integer.")
  }

  n_nodes <- max(quad_n, as.integer(ceiling((l_max + 1L) / 2)))
  jacobi <- beta_mixture2_gauss_jacobi(
    n = n_nodes,
    alpha = beta - 1,
    beta = alpha - 1
  )
  normalized_weights <- jacobi$weights / jacobi$total_mass
  legendre_matrix <- rotational_legendre_matrix(jacobi$nodes, l_max = l_max)
  expectations <- as.numeric(crossprod(legendre_matrix, normalized_weights))

  list(
    expectations = expectations,
    mass_error = abs(sum(normalized_weights) - 1),
    n_nodes = n_nodes
  )
}


uniform_beta_mixture_validate_parameters <- function(mu,
                                                     weight_uniform,
                                                     alpha,
                                                     beta) {
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = 3L)
  if (length(mu) != 3L) {
    stop("Rotational uniform-beta-mixture utilities currently support only S^2.")
  }

  weight_uniform <- as.numeric(weight_uniform)
  alpha <- as.numeric(alpha)
  beta <- as.numeric(beta)

  if (length(weight_uniform) != 1L || !is.finite(weight_uniform) ||
      weight_uniform <= 0 || weight_uniform >= 1) {
    stop("`weight_uniform` must be a finite scalar in (0, 1).")
  }
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 ||
      length(beta) != 1L || !is.finite(beta) || beta <= 0) {
    stop("Uniform-beta-mixture shape parameters must be finite and strictly positive.")
  }

  list(
    mu = mu,
    weight_uniform = weight_uniform,
    alpha = alpha,
    beta = beta,
    ambient_dim = 3L
  )
}


uniform_beta_mixture_density_y <- function(y,
                                           weight_uniform,
                                           alpha,
                                           beta,
                                           log = FALSE,
                                           eps = 1e-12) {
  y <- rotational_clamp_unit_interval(as.numeric(y), eps = eps)
  log_density <- rotational_logsumexp2(
    log(weight_uniform),
    log1p(-weight_uniform) + stats::dbeta(y, shape1 = alpha, shape2 = beta, log = TRUE)
  )
  if (log) log_density else exp(log_density)
}


uniform_beta_mixture_cdf_y <- function(y,
                                       weight_uniform,
                                       alpha,
                                       beta) {
  y <- as.numeric(y)
  out <- numeric(length(y))
  out[y <= 0] <- 0
  out[y >= 1] <- 1
  active <- which(y > 0 & y < 1)
  if (length(active) == 0L) {
    return(out)
  }

  out[active] <- weight_uniform * y[active] +
    (1 - weight_uniform) * stats::pbeta(y[active], shape1 = alpha, shape2 = beta)
  pmin(pmax(out, 0), 1)
}


uniform_beta_mixture_density_h <- function(z,
                                           weight_uniform,
                                           alpha,
                                           beta,
                                           eps = 1e-12) {
  z <- as.numeric(z)
  y <- rotational_clamp_unit_interval((z + 1) / 2, eps = eps)
  out <- numeric(length(z))
  valid <- z >= -1 & z <= 1
  if (!any(valid)) {
    return(out)
  }

  out[valid] <- uniform_beta_mixture_density_y(
    y = y[valid],
    weight_uniform = weight_uniform,
    alpha = alpha,
    beta = beta,
    log = FALSE,
    eps = eps
  )
  out
}


uniform_beta_mixture_density_gz <- function(z,
                                            weight_uniform,
                                            alpha,
                                            beta,
                                            eps = 1e-12) {
  0.5 * uniform_beta_mixture_density_h(
    z = z,
    weight_uniform = weight_uniform,
    alpha = alpha,
    beta = beta,
    eps = eps
  )
}


d_sph_uniform_beta_mixture_s2 <- function(x,
                                          mu,
                                          weight_uniform,
                                          alpha,
                                          beta,
                                          log = FALSE,
                                          eps = 1e-12) {
  x <- jp_normalize_unit_matrix(x, arg_name = "`x`", min_ncol = 3L)
  params <- uniform_beta_mixture_validate_parameters(
    mu = mu,
    weight_uniform = weight_uniform,
    alpha = alpha,
    beta = beta
  )
  y <- rotational_clamp_unit_interval(
    (pmin(pmax(as.numeric(x %*% params$mu), -1), 1) + 1) / 2,
    eps = eps
  )
  log_density <- -log(4 * pi) + uniform_beta_mixture_density_y(
    y = y,
    weight_uniform = params$weight_uniform,
    alpha = params$alpha,
    beta = params$beta,
    log = TRUE,
    eps = eps
  )
  if (log) log_density else exp(log_density)
}


uniform_beta_mixture_weighted_loglik_s2 <- function(mu,
                                                    weight_uniform,
                                                    alpha,
                                                    beta,
                                                    x,
                                                    prob_weights = NULL,
                                                    eps = 1e-12) {
  params <- uniform_beta_mixture_validate_parameters(
    mu = mu,
    weight_uniform = weight_uniform,
    alpha = alpha,
    beta = beta
  )
  x <- jp_normalize_unit_matrix(x, arg_name = "`x`", min_ncol = 3L)
  prob_weights <- if (is.null(prob_weights)) {
    rep(1 / nrow(x), nrow(x))
  } else {
    jp_normalize_probability_weights(prob_weights, nrow(x))
  }

  y <- rotational_clamp_unit_interval(
    (pmin(pmax(as.numeric(x %*% params$mu), -1), 1) + 1) / 2,
    eps = eps
  )
  sum(prob_weights * uniform_beta_mixture_density_y(
    y = y,
    weight_uniform = params$weight_uniform,
    alpha = params$alpha,
    beta = params$beta,
    log = TRUE,
    eps = eps
  ))
}


uniform_beta_mixture_start_thetas_s2 <- function(x,
                                                 weights = NULL,
                                                 control = list()) {
  x <- jp_normalize_unit_matrix(x, arg_name = "`x`", min_ncol = 3L)
  prob_weights <- if (is.null(weights)) {
    rep(1 / nrow(x), nrow(x))
  } else {
    jp_normalize_probability_weights(weights, nrow(x))
  }

  warm_start <- control$uniform_beta_mixture_start_theta %||%
    control$theta_start %||%
    control$jp_mle_start_theta %||%
    NULL
  out <- list()
  if (!is.null(warm_start)) {
    warm_start <- uniform_beta_mixture_normalize_theta(warm_start, ambient_dim = 3L)
    out[[length(out) + 1L]] <- warm_start
    if (isTRUE(control$uniform_beta_mixture_warm_start_only %||% FALSE)) {
      return(list(warm_start))
    }
  }

  resultant <- colSums(x * prob_weights)
  second_moment <- rotational_weighted_covariance_matrix(x, prob_weights)
  eig <- eigen(second_moment, symmetric = TRUE)
  mu_candidates <- rotational_unique_mu_candidates(list(
    resultant,
    -resultant,
    eig$vectors[, which.max(eig$values)],
    -eig$vectors[, which.max(eig$values)],
    eig$vectors[, which.min(eig$values)],
    -eig$vectors[, which.min(eig$values)],
    c(0, 0, 1),
    c(0, 0, -1)
  ))

  split_probs <- c(0.15, 0.25, 0.35, 0.5)
  for (mu0 in mu_candidates) {
    y <- rotational_clamp_unit_interval((pmin(pmax(as.numeric(x %*% mu0), -1), 1) + 1) / 2, eps = 1e-8)
    for (split_prob in split_probs) {
      threshold <- rotational_weighted_quantile(y, prob_weights, prob = split_prob)
      beta_group <- y > threshold
      if (all(beta_group) || !any(beta_group)) {
        next
      }

      w_beta <- prob_weights[beta_group]
      weight_uniform0 <- sum(prob_weights[!beta_group])
      if (weight_uniform0 <= 1e-6 || weight_uniform0 >= 1 - 1e-6) {
        next
      }

      beta_start <- beta_mixture2_moment_match(y[beta_group], w_beta / sum(w_beta))
      out[[length(out) + 1L]] <- uniform_beta_mixture_normalize_theta(list(
        mu = mu0,
        weight_uniform = weight_uniform0,
        alpha = beta_start$alpha,
        beta = beta_start$beta
      ))
    }
  }

  if (length(out) == 0L) {
    out[[1L]] <- uniform_beta_mixture_normalize_theta(list(
      mu = c(0, 0, 1),
      weight_uniform = 0.2,
      alpha = 8,
      beta = 2
    ))
  }

  out
}


uniform_beta_mixture_pack_par <- function(theta,
                                          control = list()) {
  theta <- uniform_beta_mixture_normalize_theta(theta, ambient_dim = 3L)
  list(
    par = c(
      stats::qlogis(theta$weight_uniform),
      log(theta$alpha),
      log(theta$beta),
      theta$mu
    ),
    theta = theta
  )
}


uniform_beta_mixture_unpack_par <- function(par,
                                            control = list()) {
  shape_lower <- as.numeric(control$uniform_beta_mixture_shape_lower %||% 0.05)
  shape_upper <- as.numeric(control$uniform_beta_mixture_shape_upper %||% 1e3)
  weight_eps <- as.numeric(control$uniform_beta_mixture_weight_eps %||% 0.01)

  mu_raw <- par[4:6]
  mu_hat <- rotational_unit_vector_fallback(mu_raw)
  uniform_beta_mixture_normalize_theta(list(
    mu = mu_hat,
    weight_uniform = rotational_bounded_weight(par[[1L]], weight_eps = weight_eps),
    alpha = rotational_positive_parameter(par[[2L]], lower = shape_lower, upper = shape_upper),
    beta = rotational_positive_parameter(par[[3L]], lower = shape_lower, upper = shape_upper)
  ))
}


uniform_beta_mixture_mle_s2_weighted <- function(x,
                                                 weights = NULL,
                                                 control = list()) {
  x <- jp_normalize_unit_matrix(x, arg_name = "`x`", min_ncol = 3L)
  prob_weights <- if (is.null(weights)) {
    rep(1 / nrow(x), nrow(x))
  } else {
    jp_normalize_probability_weights(weights, nrow(x))
  }

  candidate_thetas <- uniform_beta_mixture_start_thetas_s2(
    x = x,
    weights = prob_weights,
    control = control
  )
  candidate_thetas <- candidate_thetas[seq_len(min(length(candidate_thetas), as.integer(control$uniform_beta_mixture_n_starts %||% 12L)))]

  objective <- function(par) {
    theta <- uniform_beta_mixture_unpack_par(par, control = control)
    value <- -uniform_beta_mixture_weighted_loglik_s2(
      mu = theta$mu,
      weight_uniform = theta$weight_uniform,
      alpha = theta$alpha,
      beta = theta$beta,
      x = x,
      prob_weights = prob_weights,
      eps = as.numeric(control$uniform_beta_mixture_eps %||% 1e-12)
    )
    if (!is.finite(value)) {
      .Machine$double.xmax / 100
    } else {
      value
    }
  }

  optim_method <- control$uniform_beta_mixture_optim_method %||% "BFGS"
  optim_control <- control$uniform_beta_mixture_optim_control %||% list(maxit = 400L, reltol = 1e-9)

  best <- NULL
  for (theta0 in candidate_thetas) {
    par0 <- uniform_beta_mixture_pack_par(theta0, control = control)$par
    opt <- try(stats::optim(
      par = par0,
      fn = objective,
      method = optim_method,
      control = optim_control
    ), silent = TRUE)
    if (inherits(opt, "try-error")) {
      next
    }

    theta_hat <- uniform_beta_mixture_unpack_par(opt$par, control = control)
    if (is.null(best) || opt$value < best$opt$value) {
      best <- list(theta = theta_hat, opt = opt, start_theta = theta0)
    }
  }

  if ((is.null(best) || isTRUE(best$opt$convergence != 0L)) &&
      isTRUE(control$uniform_beta_mixture_warm_start_only %||% FALSE)) {
    fallback_control <- control
    fallback_control$uniform_beta_mixture_warm_start_only <- FALSE
    return(uniform_beta_mixture_mle_s2_weighted(
      x = x,
      weights = prob_weights,
      control = fallback_control
    ))
  }

  if (is.null(best)) {
    stop("Uniform-beta-mixture weighted MLE failed for all starting values.")
  }

  c(
    best$theta,
    list(
      loglik = -best$opt$value,
      opt = best$opt,
      weighted_mle = TRUE,
      start_theta = best$start_theta
    )
  )
}


uniform_beta_mixture_legendre_coefficients <- function(theta,
                                                       l_max = 150L,
                                                       quad_n = 1000L,
                                                       tol = 1e-10) {
  theta <- uniform_beta_mixture_normalize_theta(theta, ambient_dim = 3L)
  l_max <- as.integer(l_max)
  quad_n <- as.integer(quad_n)
  tol <- as.numeric(tol)

  if (length(l_max) != 1L || !is.finite(l_max) || l_max < 0L) {
    stop("`l_max` must be a nonnegative integer.")
  }
  if (length(quad_n) != 1L || !is.finite(quad_n) || quad_n < 1L) {
    stop("`quad_n` must be a strictly positive integer.")
  }

  beta_part <- beta_mixture2_legendre_expectations_one_beta(
    alpha = theta$alpha,
    beta = theta$beta,
    l_max = l_max,
    quad_n = quad_n
  )
  ell <- 0:l_max
  coeffs <- numeric(l_max + 1L)
  coeffs[[1L]] <- 1
  if (l_max >= 1L) {
    coeffs[-1L] <- (1 - theta$weight_uniform) *
      (2 * ell[-1L] + 1) * beta_part$expectations[-1L]
  }

  if (any(!is.finite(coeffs))) {
    stop("Uniform-beta-mixture Legendre coefficient computation produced nonfinite coefficients.")
  }

  a0_error <- abs(beta_part$expectations[[1L]] - 1)
  if (a0_error > tol) {
    stop(sprintf("Uniform-beta-mixture coefficient check failed: |a0 - 1| = %.3e.", a0_error))
  }

  list(
    coefficients = coeffs,
    a0_error = a0_error,
    mass_error = beta_part$mass_error,
    method = "gauss_jacobi",
    quad_n = beta_part$n_nodes
  )
}


r_sph_uniform_beta_mixture <- function(n,
                                       mu,
                                       weight_uniform,
                                       alpha,
                                       beta,
                                       check = TRUE) {
  n <- as.integer(n)
  if (length(n) != 1L || !is.finite(n) || n < 1L) {
    stop("`n` must be a strictly positive integer.")
  }

  theta <- uniform_beta_mixture_validate_parameters(
    mu = mu,
    weight_uniform = weight_uniform,
    alpha = alpha,
    beta = beta
  )

  x <- matrix(0, nrow = n, ncol = 3L)
  component_uniform <- stats::runif(n) <= theta$weight_uniform
  n_uniform <- sum(component_uniform)
  n_beta <- n - n_uniform

  if (n_uniform > 0L) {
    x[component_uniform, ] <- jp_uniform_sphere(n = n_uniform, ambient_dim = 3L)
  }
  if (n_beta > 0L) {
    y <- stats::rbeta(n_beta, shape1 = theta$alpha, shape2 = theta$beta)
    z <- pmin(pmax(2 * y - 1, -1), 1)
    phi <- stats::runif(n_beta, min = 0, max = 2 * pi)
    basis <- jp_orthonormal_complement(theta$mu)
    tangent <- tcrossprod(cos(phi), basis[, 1L]) + tcrossprod(sin(phi), basis[, 2L])
    radial <- sqrt(pmax(0, 1 - z^2))
    x[!component_uniform, ] <- tcrossprod(z, theta$mu) + sweep(tangent, 1L, radial, FUN = "*")
  }

  if (isTRUE(check)) {
    norms <- sqrt(rowSums(x^2))
    if (any(!is.finite(norms)) || max(abs(norms - 1)) > 1e-8) {
      stop("Uniform-beta-mixture sampler returned non-unit vectors.")
    }
  }

  x
}


rotational_weighted_mean <- function(x, weights) {
  sum(as.numeric(weights) * as.numeric(x))
}


rotational_weighted_variance <- function(x, weights, center = NULL) {
  x <- as.numeric(x)
  weights <- as.numeric(weights)
  if (is.null(center)) {
    center <- rotational_weighted_mean(x, weights)
  }
  sum(weights * (x - center)^2)
}


rotational_weighted_quantile <- function(x, weights, prob) {
  x <- as.numeric(x)
  weights <- as.numeric(weights)
  prob <- as.numeric(prob)

  if (length(prob) != 1L || !is.finite(prob) || prob < 0 || prob > 1) {
    stop("`prob` must be a finite scalar in [0, 1].")
  }

  ord <- order(x)
  x_sorted <- x[ord]
  w_sorted <- weights[ord]
  cum_weights <- cumsum(w_sorted)
  total <- cum_weights[[length(cum_weights)]]
  x_sorted[[which(cum_weights >= prob * total)[[1L]]]]
}


rotational_weighted_covariance_matrix <- function(x, weights) {
  x <- as.matrix(x)
  weights <- as.numeric(weights)
  center <- colSums(x * weights)
  centered <- sweep(x, 2L, center, FUN = "-")
  crossprod(sweep(centered, 1L, sqrt(weights), FUN = "*"))
}


rotational_unit_vector_fallback <- function(x,
                                            fallback = c(0, 0, 1),
                                            tol = 1e-12) {
  x <- as.numeric(x)
  norm_x <- sqrt(sum(x^2))
  if (!is.finite(norm_x) || norm_x <= tol) {
    fallback <- as.numeric(fallback)
    fallback / sqrt(sum(fallback^2))
  } else {
    x / norm_x
  }
}


rotational_unique_mu_candidates <- function(mu_candidates,
                                            tol = 1e-8) {
  out <- list()
  for (mu in mu_candidates) {
    mu_vec <- rotational_unit_vector_fallback(mu)
    keep <- TRUE
    if (length(out) > 0L) {
      for (existing in out) {
        if (max(abs(mu_vec - existing)) <= tol || max(abs(mu_vec + existing)) <= tol) {
          keep <- FALSE
          break
        }
      }
    }
    if (keep) {
      out[[length(out) + 1L]] <- mu_vec
    }
  }
  out
}
