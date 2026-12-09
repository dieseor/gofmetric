prep_uniform_beta_mixture_fast <- function(
  spec,
  data,
  theta_hat,
  ks_prep = NULL,
  cvm_prep = NULL,
  control = list()
) {
  x <- data
  chart <- sphere_chart(theta_hat$mu)
  par0 <- c(
    0,
    0,
    stats::qlogis(theta_hat$weight_uniform),
    log(theta_hat$alpha),
    log(theta_hat$beta)
  )
  weight_eps <- 0.01
  shape_lower <- 0.05
  shape_upper <- 1e3
  y_eps <- 1e-12

  state_from_par <- function(par) {
    list(
      mu = sphere_chart_map(chart, par[1:2])$mu,
      weight_uniform = rotational_bounded_weight(par[[3L]],
                                                 weight_eps = weight_eps),
      alpha = rotational_positive_parameter(par[[4L]], lower = shape_lower,
                                            upper = shape_upper),
      beta = rotational_positive_parameter(par[[5L]], lower = shape_lower,
                                           upper = shape_upper)
    )
  }

  score_matrix_fn <- function(sample, par) {
    theta_state <- state_from_par(par)
    jac_mu <- sphere_chart_jacobian(chart, par[1:2])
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
    score_mu <- sphere_direction_score(sample, jac_mu, coeff_mu)

    cbind(
      score_mu,
      r_uniform - theta_state$weight_uniform,
      theta_state$alpha * r_beta * (
        log(y) - digamma(theta_state$alpha) +
          digamma(theta_state$alpha + theta_state$beta)
      ),
      theta_state$beta * r_beta * (
        log1p(-y) - digamma(theta_state$beta) +
          digamma(theta_state$alpha + theta_state$beta)
      )
    )
  }

  sample_fn <- function(n_aux, par) {
    theta_state <- state_from_par(par)
    normalize_uniform_beta_mixture_data(r_sph_uniform_beta_mixture(
      n = n_aux,
      mu = theta_state$mu,
      weight_uniform = theta_state$weight_uniform,
      alpha = theta_state$alpha,
      beta = theta_state$beta
    ), control)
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
normalize_uniform_beta_mixture_data <- function(data, control = list(), common_radius = FALSE,
                               reference_scale = NULL, keep_scale = FALSE) {
  x <- jp_normalize_unit_matrix(data, arg_name = "data",
                                common_radius = common_radius,
                                reference_scale = reference_scale,
                                keep_scale = keep_scale)
  if (ncol(x) != 3L) {
    stop("Rotational uniform-beta-mixture data must be a non-empty S^2 ",
         "sample with three columns.")
  }
  x
}
fit_uniform_beta_mixture_theta <- function(
  data,
  weights = NULL,
  null,
  control = list()
) {
  x <- data

  if (null$type == "simple") {
    return(normalize_uniform_beta_mixture_theta(
      null$theta,
      ambient_dim = ncol(x)
    ))
  }

  fit <- uniform_beta_mixture_mle_s2_weighted(
    x = x,
    weights = weights,
    control = control
  )

  if (!is.null(weights)) warn_bootstrap_optim(fit$opt)
  if (is.null(weights)) {
    warn_bootstrap_optim(fit$opt, "Observed uniform-beta fit")
  }
  uniform_beta_mixture_pars(fit$mu, fit$weight_uniform, fit$alpha, fit$beta)
}
make_uniform_beta_mixture_spec <- function(distance_type = c("chordal",
                                                             "geodesic")) {
  distance_type <- match.arg(distance_type)

  profile_eval <- function(omega, t, theta, control = list(),
                           get_coefficients = NULL) {
    profile_uniform_beta_mixture(
      omega = omega,
      t_values = as.numeric(t),
      mu = theta$mu,
      weight_uniform = theta$weight_uniform,
      alpha = theta$alpha,
      beta = theta$beta,
      distance_type = distance_type,
      l_max = as.integer(control$profile_l_max %||% 150L),
      quad_n = as.integer(control$profile_quad_n %||% 100L),
      tol = 1e-6,
      get_coefficients = get_coefficients
    )
  }

  observation_at <- function(data, idx) data[idx, , drop = TRUE]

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
      if (ncol(data) != ncol(omega)) {
        stop("data and omega have incompatible ambient dimensions.")
      }

      sphere_distance_matrix_normalized(data, omega, distance_type)
    },
    profile_eval = profile_eval,
    normalize_data = function(data, control, keep_scale = FALSE) {
      normalize_uniform_beta_mixture_data(data, control, common_radius = TRUE,
                         keep_scale = keep_scale)
    },
    n_obs = nrow,
    observation_at = observation_at,
    extras = list(
      # Refits start from the observed estimate unless a refit start is given
      refit_from_estimate = TRUE,
      normalize_centers = function(omega, control, reference_scale) {
        normalize_uniform_beta_mixture_data(omega, control, reference_scale = reference_scale)
      },
      sample_profile_matrix_eval = function(
        data,
        distance_matrix,
        theta,
        control = list()
      ) {
        if (!identical(distance_type, "geodesic")) {
          # All centers in this matrix share the coefficients of the same fit.
          coefficients <- NULL
          get_coefficients <- function(theta, l_max, quad_n, tol) {
            if (is.null(coefficients)) {
              coefficients <<- uniform_beta_mixture_legendre_coefs(
                theta = theta,
                l_max = l_max,
                quad_n = quad_n,
                tol = tol
              )$coefficients
            }
            coefficients
          }

          n <- nrow(distance_matrix)
          output <- matrix(
            0,
            nrow = n,
            ncol = n
          )
          for (i in seq_len(n)) {
            omega_i <- observation_at(data, i)
            output[i, ] <- as.numeric(profile_eval(
              omega_i, distance_matrix[i, ], theta, control, get_coefficients
            ))
          }
          return(output)
        }

        profile_uniform_beta_mixture_cvm_grid(
          X = data,
          mu = theta$mu,
          weight_uniform = theta$weight_uniform,
          alpha = theta$alpha,
          beta = theta$beta,
          distance_matrix = distance_matrix,
          l_max = as.integer(control$profile_l_max %||% 150L),
          quad_n = as.integer(control$profile_quad_n %||% 100L),
          tol = 1e-6
        )
      },
      fast_multiplier_fallback = function(data, theta_hat, control) {
        if (min(theta_hat$alpha, theta_hat$beta) <= 1) {
          return("uniform_beta_mixture_shape_nonregular")
        }
        NULL
      },
      fast_multiplier_prepare = function(data, theta_hat, ks_prep = NULL,
                                         cvm_prep = NULL, control = list()) {
        prep_uniform_beta_mixture_fast(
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

# Validates a user parameter (null$theta or a start)
normalize_uniform_beta_mixture_theta <- function(
  theta,
  ambient_dim = 3L
) {
  if (!is.list(theta)) {
    stop("Uniform-beta-mixture theta must be a list.")
  }
  mu <- jp_normalize_unit_vector(theta$mu, arg_name = "mu", min_length = 3L)
  weight_uniform <- as.numeric(theta$weight_uniform)
  alpha <- as.numeric(theta$alpha)
  beta <- as.numeric(theta$beta)
  if (length(mu) != 3L || ambient_dim != 3L) {
    stop("Uniform-beta-mixture theta has incompatible ambient dimension.")
  }
  if (length(weight_uniform) != 1L || !is.finite(weight_uniform) ||
      weight_uniform <= 0 || weight_uniform >= 1) {
    stop("weight_uniform must be a finite scalar in (0, 1).")
  }
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 ||
      length(beta) != 1L || !is.finite(beta) || beta <= 0) {
    stop("Uniform-beta-mixture shape parameters must be finite and strictly ",
         "positive.")
  }
  list(mu = mu, weight_uniform = weight_uniform, alpha = alpha, beta = beta,
       ambient_dim = 3L)
}

beta_mixture2_moment_match <- function(
  y,
  weights,
  shape_floor = 1e-3,
  shape_ceiling = 1e4
) {
  y <- rotational_clamp_unit_interval(y, eps = 1e-8)
  weights <- normalize_probability_weights(weights)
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
# Parameter list with mu as a unit vector; the fit, the starts and the
# objective build theta through it
uniform_beta_mixture_pars <- function(mu, weight_uniform, alpha, beta) {
  list(
    mu = mu / sqrt(sum(mu^2)),
    weight_uniform = weight_uniform,
    alpha = alpha,
    beta = beta,
    ambient_dim = 3L
  )
}
uniform_beta_mixture_density_y <- function(
  y,
  weight_uniform,
  alpha,
  beta,
  log = FALSE,
  eps = 1e-12
) {
  y <- rotational_clamp_unit_interval(as.numeric(y), eps = eps)
  log_density <- rotational_logsumexp2(
    log(weight_uniform),
    log1p(-weight_uniform) + stats::dbeta(y, shape1 = alpha, shape2 = beta,
                                          log = TRUE)
  )
  if (log) log_density else exp(log_density)
}
uniform_beta_mixture_weighted_loglik_s2 <- function(
  mu,
  weight_uniform,
  alpha,
  beta,
  x,
  prob_weights = NULL,
  eps = 1e-12
) {
  # The objective passes any nonzero mu; use its direction
  mu <- mu / sqrt(sum(mu^2))
  prob_weights <- if (is.null(prob_weights)) {
    rep(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(prob_weights)
  }

  y <- rotational_clamp_unit_interval(
    (pmin(pmax(as.numeric(x %*% mu), -1), 1) + 1) / 2,
    eps = eps
  )
  sum(prob_weights * uniform_beta_mixture_density_y(
    y = y,
    weight_uniform = weight_uniform,
    alpha = alpha,
    beta = beta,
    log = TRUE,
    eps = eps
  ))
}
uniform_beta_mixture_start_thetas_s2 <- function(x, weights = NULL, control = list()) {
  prob_weights <- if (is.null(weights)) {
    rep(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights)
  }

  out <- list()
  if (!is.null(control$theta_start)) {
    out[[1L]] <- normalize_uniform_beta_mixture_theta(control$theta_start,
                                                      ambient_dim = 3L)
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
    y <- rotational_clamp_unit_interval(
      (pmin(pmax(as.numeric(x %*% mu0), -1), 1) + 1) / 2, eps = 1e-8)
    for (split_prob in split_probs) {
      threshold <- rotational_weighted_quantile(y, prob_weights,
                                                prob = split_prob)
      beta_group <- y > threshold
      if (all(beta_group) || !any(beta_group)) {
        next
      }

      w_beta <- prob_weights[beta_group]
      weight_uniform0 <- sum(prob_weights[!beta_group])
      if (weight_uniform0 <= 1e-6 || weight_uniform0 >= 1 - 1e-6) {
        next
      }

      beta_start <- beta_mixture2_moment_match(y[beta_group],
                                               w_beta / sum(w_beta))
      out[[length(out) + 1L]] <- uniform_beta_mixture_pars(
        mu0, weight_uniform0, beta_start$alpha, beta_start$beta)
    }
  }

  if (length(out) == 0L) {
    out[[1L]] <- uniform_beta_mixture_pars(c(0, 0, 1), 0.2, 8, 2)
  }

  out
}
uniform_beta_mixture_pack_par <- function(theta, control = list()) {
  theta <- uniform_beta_mixture_pars(theta$mu, theta$weight_uniform,
                                     theta$alpha, theta$beta)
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
uniform_beta_mixture_unpack_par <- function(
  par,
  control = list()
) {
  shape_lower <- 0.05
  shape_upper <- 1e3
  weight_eps <- 0.01

  mu_raw <- par[4:6]
  uniform_beta_mixture_pars(
    mu = rotational_unit_vector_fallback(mu_raw),
    weight_uniform = rotational_bounded_weight(par[[1L]],
                                               weight_eps = weight_eps),
    alpha = rotational_positive_parameter(par[[2L]], lower = shape_lower,
                                          upper = shape_upper),
    beta = rotational_positive_parameter(par[[3L]], lower = shape_lower,
                                         upper = shape_upper)
  )
}
# A refit with a start (the observed estimate) first runs a short
# optimization from that start alone, and the multistart led by it only if
# this does not converge.
uniform_beta_mixture_mle_s2_weighted <- function(x, weights = NULL, control = list(),
                                warm_start = !is.null(weights) &&
                                  !is.null(control$theta_start)) {
  prob_weights <- if (is.null(weights)) {
    rep(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights)
  }

  candidate_thetas <- if (warm_start) {
    list(normalize_uniform_beta_mixture_theta(control$theta_start,
                                              ambient_dim = 3L))
  } else {
    uniform_beta_mixture_start_thetas_s2(
      x = x,
      weights = prob_weights,
      control = control
    )
  }
  candidate_thetas <- candidate_thetas[seq_len(min(length(candidate_thetas),
                                                   12L))]

  objective <- function(par) {
    theta <- uniform_beta_mixture_unpack_par(par, control = control)
    value <- -uniform_beta_mixture_weighted_loglik_s2(
      mu = theta$mu,
      weight_uniform = theta$weight_uniform,
      alpha = theta$alpha,
      beta = theta$beta,
      x = x,
      prob_weights = prob_weights,
      eps = 1e-12
    )
    if (!is.finite(value)) {
      .Machine$double.xmax / 100
    } else {
      value
    }
  }

  optim_method <- "BFGS"
  optim_control <- control[["optim"]] %||% if (warm_start) {
    list(maxit = 80L, reltol = 1e-6)
  } else {
    list(maxit = 400L, reltol = 1e-9)
  }

  fits <- lapply(candidate_thetas, function(theta0) {
    par0 <- uniform_beta_mixture_pack_par(theta0, control = control)$par
    try(stats::optim(
      par = par0,
      fn = objective,
      method = optim_method,
      control = optim_control
    ), silent = TRUE)
  })
  selection <- select_optim_candidate(fits)
  best <- if (!is.null(selection)) {
    list(
      theta = uniform_beta_mixture_unpack_par(selection$fit$par, control = control),
      opt = selection$fit,
      start_theta = candidate_thetas[[selection$index]]
    )
  }

  if (warm_start && (is.null(best) || isTRUE(best$opt$convergence != 0L))) {
    control$optim <- optim_control
    return(uniform_beta_mixture_mle_s2_weighted(
      x = x,
      weights = prob_weights,
      control = control,
      warm_start = FALSE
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
      start_theta = best$start_theta
    )
  )
}
r_sph_uniform_beta_mixture <- function(
  n,
  mu,
  weight_uniform,
  alpha,
  beta
) {
  n <- as.integer(n)
  theta <- uniform_beta_mixture_pars(mu, weight_uniform, alpha, beta)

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
    tangent <- tcrossprod(cos(phi), basis[, 1L]) + tcrossprod(sin(phi),
                                                              basis[, 2L])
    radial <- sqrt(pmax(0, 1 - z^2))
    x[!component_uniform, ] <- tcrossprod(z, theta$mu) + sweep(
      tangent, 1L, radial, FUN = "*")
  }

  x
}
