small_circle_norm_const <- function(kappa, nu) {
  root_kappa <- sqrt(as.numeric(kappa))
  (sqrt(pi) / (2 * root_kappa)) * (
    small_circle_erf(root_kappa * (1 - nu)) +
      small_circle_erf(root_kappa * (1 + nu))
  )
}
small_circle_dlogc_dkappa <- function(kappa, nu) {
  c_value <- small_circle_norm_const(kappa, nu)
  -1 / (2 * kappa) +
    (
      (1 - nu) * exp(-kappa * (1 - nu)^2) +
        (1 + nu) * exp(-kappa * (1 + nu)^2)
    ) / (2 * kappa * c_value)
}
small_circle_dlogc_dnu <- function(kappa, nu) {
  c_value <- small_circle_norm_const(kappa, nu)
  (exp(-kappa * (1 + nu)^2) - exp(-kappa * (1 - nu)^2)) / c_value
}
small_circle_component_scores <- function(s, kappa, nu) {
  cbind(-small_circle_dlogc_dkappa(kappa, nu) - (s - nu)^2,
        -small_circle_dlogc_dnu(kappa, nu) + 2 * kappa * (s - nu))
}
normalize_small_circle_data <- function(data, control = list(), common_radius = FALSE,
                              reference_scale = NULL, keep_scale = FALSE) {
  x <- jp_normalize_unit_matrix(data, arg_name = "data",
                                common_radius = common_radius,
                                reference_scale = reference_scale,
                                keep_scale = keep_scale)
  if (ncol(x) != 3L) {
    stop("Small Circle data must be a non-empty S^2 sample with three columns.")
  }
  x
}
normalize_small_circle_theta <- function(theta, ambient_dim = 3L) {
  if (!is.list(theta)) {
    stop("Small Circle theta must be a list containing mu, kappa and nu.")
  }

  params <- small_circle_validate_pars(mu = theta$mu, kappa = theta$kappa, nu = theta$nu,
                             allow_negative_nu = TRUE)
  canonical <- small_circle_canonicalize_theta(params$mu, params$nu)
  params$mu <- canonical$mu
  params$nu <- canonical$nu

  if (length(params$mu) != ambient_dim) {
    stop("Small Circle theta has incompatible ambient dimension.")
  }

  list(mu = params$mu, kappa = params$kappa, nu = params$nu,
       ambient_dim = length(params$mu))
}
fit_small_circle_theta <- function(data, weights = NULL, null, control = list()) {
  x <- data

  if (null$type == "simple") {
    return(normalize_small_circle_theta(null$theta, ambient_dim = ncol(x)))
  }

  fit <- small_circle_mle_s2_weighted(x = x, weights = weights, control = control)

  if (!is.null(weights)) warn_bootstrap_optim(fit$opt)
  theta <- normalize_small_circle_theta(fit, ambient_dim = ncol(x))
  if (is.null(weights)) {
    warn_bootstrap_optim(fit$opt, "Observed small-circle fit")
  }
  theta
}
prep_small_circle_fast <- function(spec, data, theta_hat, ks_prep = NULL, cvm_prep = NULL,
                         control = list()) {
  x <- data
  theta_hat <- normalize_small_circle_theta(theta_hat, ambient_dim = ncol(x))
  chart <- sphere_chart(theta_hat$mu)
  par0 <- c(0, 0, theta_hat$kappa, theta_hat$nu)

  state_from_par <- function(par) {
    mapped <- sphere_chart_map(chart, par[1:2])
    normalize_small_circle_theta(list(mu = mapped$mu, kappa = par[[3L]], nu = par[[4L]]),
                       ambient_dim = ncol(x))
  }

  score_matrix_fn <- function(sample, par) {
    theta_state <- state_from_par(par)
    jac_mu <- sphere_chart_jacobian(chart, par[1:2])
    z <- pmin(pmax(as.numeric(sample %*% theta_state$mu), -1), 1)
    coeff_mu <- -2 * theta_state$kappa * (z - theta_state$nu)
    score_mu <- sphere_direction_score(sample, jac_mu, coeff_mu)
    score_scalar <- small_circle_component_scores(s = z,
                                                     kappa = theta_state$kappa,
                                                     nu = theta_state$nu)
    cbind(score_mu, score_scalar)
  }

  sample_fn <- function(n_aux, par) {
    theta_state <- state_from_par(par)
    normalize_small_circle_data(r_sph_small_circle(
      n = n_aux,
      mu = theta_state$mu,
      kappa = theta_state$kappa,
      nu = theta_state$nu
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
make_small_circle_spec <- function(distance_type = c("chordal", "geodesic")) {
  distance_type <- match.arg(distance_type)

  profile_eval <- function(omega, t, theta, control = list(),
                           get_coefficients = NULL) {
    theta <- normalize_small_circle_theta(theta)
    profile_small_circle(omega = omega, t_values = as.numeric(t), mu = theta$mu,
               kappa = theta$kappa, nu = theta$nu,
               distance_type = distance_type,
               l_max = as.integer(control$profile_l_max %||% 200L),
               quad_n = as.integer(control$profile_quad_n %||% 400L),
               tol = 1e-10, get_coefficients = get_coefficients)
  }

  new_model_spec(
    name = sprintf("small_circle_%s", distance_type),
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_small_circle_theta(data = data, weights = weights, null = null,
                   control = control)
    },
    distance_matrix = function(data, omega, control = list()) {
      if (ncol(data) != ncol(omega)) {
        stop("data and omega have incompatible ambient dimensions.")
      }

      sphere_distance_matrix_normalized(data, omega, distance_type)
    },
    profile_eval = profile_eval,
    normalize_data = function(data, control, keep_scale = FALSE) {
      normalize_small_circle_data(data, control, common_radius = TRUE,
                        keep_scale = keep_scale)
    },
    n_obs = function(data, control = list()) nrow(data),
    observation_at = function(data, idx, control = list()) data[idx, , drop = TRUE],
    extras = list(
      normalize_centers = function(omega, control, reference_scale) {
        normalize_small_circle_data(omega, control, reference_scale = reference_scale)
      },
      sample_profile_matrix_eval = function(data, distance_matrix, theta,
                                            control = list()) {
        if (!identical(distance_type, "geodesic")) {
          coefficients <- NULL
          get_coefficients <- function(params, l_max, quad_n, tol) {
            if (is.null(coefficients)) {
              coefficients <<- small_circle_legendre_coefs(params$kappa, params$nu, l_max,
                                                quad_n, tol)$coefficients
            }
            coefficients
          }

          n <- nrow(distance_matrix)
          output <- matrix(0, nrow = n, ncol = n)
          for (i in seq_len(n)) {
            omega_i <- data[i, , drop = TRUE]
            output[i, ] <- as.numeric(profile_eval(
              omega_i, distance_matrix[i, ], theta, control, get_coefficients
            ))
          }
          return(output)
        }

        theta <- normalize_small_circle_theta(theta)
        profile_small_circle_cvm_grid(
          X = data,
          mu = theta$mu,
          kappa = theta$kappa,
          nu = theta$nu,
          l_max = as.integer(control$profile_l_max %||% 200L),
          quad_n = as.integer(control$profile_quad_n %||% 400L),
          tol = 1e-10
        )
      },
      fast_multiplier_prepare = function(data, theta_hat, ks_prep = NULL,
                                         cvm_prep = NULL, control = list()) {
        prep_small_circle_fast(
          spec = make_small_circle_spec(distance_type = distance_type),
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

small_circle_validate_pars <- function(mu, kappa, nu, allow_negative_nu = FALSE) {
  mu <- jp_normalize_unit_vector(mu, arg_name = "mu", min_length = 3L)
  if (length(mu) != 3L) {
    stop("The Small Circle implementation currently supports only S^2, i.e. ",
         "mu of length 3.")
  }

  kappa <- as.numeric(kappa)
  nu <- as.numeric(nu)
  if (length(kappa) != 1L || !is.finite(kappa) || kappa < 0) {
    stop("kappa must be a finite scalar in [0, Inf).")
  }
  if (length(nu) != 1L || !is.finite(nu)) {
    stop("nu must be a finite scalar.")
  }

  if (!allow_negative_nu && (nu < 0 || nu >= 1)) {
    stop("nu must lie in [0, 1).")
  }
  if (allow_negative_nu && abs(nu) >= 1) {
    stop("nu must lie in (-1, 1) before canonicalization.")
  }

  list(mu = mu, kappa = kappa, nu = nu)
}
small_circle_canonicalize_theta <- function(mu, nu, tol = 1e-12) {
  mu <- jp_normalize_unit_vector(mu, arg_name = "mu", min_length = 3L)
  nu <- as.numeric(nu)
  if (length(nu) != 1L || !is.finite(nu) || abs(nu) >= 1) {
    stop("nu must be a finite scalar in (-1, 1).")
  }

  if (nu < 0) {
    mu <- -mu
    nu <- -nu
  }
  if (abs(nu) <= tol) {
    nu <- 0
  }

  list(mu = mu, nu = nu)
}
small_circle_erf <- function(x) {
  2 * stats::pnorm(sqrt(2) * as.numeric(x)) - 1
}
small_circle_log_norm_constant <- function(kappa, nu) {
  # Keep the scalar-kappa small-circle model while allowing batched axial
  # offsets.
  params <- small_circle_validate_pars(mu = c(0, 0, 1), kappa = kappa, nu = 0)
  nu <- as.numeric(nu)
  if (length(nu) == 0L || any(!is.finite(nu)) || any(nu < 0 | nu >= 1)) {
    stop("nu must contain finite values in [0, 1).")
  }
  if (params$kappa <= 0) {
    return(rep(0, length(nu)))
  }

  root_kappa <- sqrt(params$kappa)
  erf_sum <- small_circle_erf(root_kappa * (1 - nu)) +
    small_circle_erf(root_kappa * (1 + nu))
  log(sqrt(pi) / (4 * root_kappa)) + log(erf_sum)
}
r_sph_small_circle <- function(n, mu, kappa, nu) {
  n <- as.integer(n)
  params <- small_circle_validate_pars(mu = mu, kappa = kappa, nu = nu)
  if (params$kappa <= 0) {
    return(jp_uniform_sphere(n = n, ambient_dim = 3L))
  }

  sigma <- 1 / sqrt(2 * params$kappa)
  lower_prob <- stats::pnorm((-1 - params$nu) / sigma)
  upper_prob <- stats::pnorm((1 - params$nu) / sigma)
  uniforms <- stats::runif(n)
  z <-
    params$nu +
      sigma * stats::qnorm(lower_prob + uniforms * (upper_prob - lower_prob))
  z <- pmin(pmax(z, -1), 1)

  phi <- stats::runif(n, min = 0, max = 2 * pi)
  basis <- jp_orthonormal_complement(params$mu)
  tangent <- tcrossprod(cos(phi), basis[, 1L]) + tcrossprod(sin(phi),
                                                            basis[, 2L])
  radial <- sqrt(pmax(0, 1 - z^2))
  x <- tcrossprod(z, params$mu) + sweep(tangent, 1, radial, "*")

  x
}
small_circle_weighted_loglik_s2 <- function(mu, kappa, nu, x, prob_weights = NULL) {
  params <- small_circle_validate_pars(mu = mu, kappa = kappa, nu = nu)
  prob_weights <- if (is.null(prob_weights)) {
    rep(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(prob_weights)
  }

  projections <- as.numeric(x %*% params$mu)
  -small_circle_log_norm_constant(params$kappa, params$nu) -
    params$kappa * sum(prob_weights * (projections - params$nu)^2)
}
small_circle_start_theta_s2 <- function(x, weights = NULL, nu_min = 1e-6, nu_eps = 1e-6,
                              kappa_min = 1e-8, kappa_max = 1e6) {
  prob_weights <- if (is.null(weights)) {
    rep(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights)
  }

  xbar <- colSums(x * prob_weights)
  weighted_x <- sweep(x, 1, sqrt(prob_weights), "*")
  s_matrix <- crossprod(weighted_x)
  sigma_matrix <- s_matrix - tcrossprod(xbar)
  eig <- eigen(sigma_matrix, symmetric = TRUE)
  mu0 <- eig$vectors[, which.min(eig$values)]
  nu0 <- sum(mu0 * xbar)
  canonical <- small_circle_canonicalize_theta(mu0, nu0)
  mu0 <- canonical$mu
  nu0 <- canonical$nu
  nu0 <- min(max(nu0, nu_min), 1 - nu_eps)

  t3 <- max(min(eig$values), .Machine$double.eps)
  kappa0 <- min(max(1 / (2 * t3), kappa_min), kappa_max)

  list(mu = mu0, kappa = kappa0, nu = nu0)
}
small_circle_mle_s2_weighted <- function(x, weights = NULL, control = list()) {
  prob_weights <- if (is.null(weights)) {
    rep(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights)
  }

  nu_eps <- 1e-6
  kappa_min <- 1e-8
  kappa_max <- 1e6
  nu_optim <- match.arg("logistic", choices = c("logistic", "box"))
  theta_start <-
    control$small_circle_mle_start_theta %||% control$theta_start %||% NULL

  if (is.null(theta_start)) {
    theta_start <- small_circle_start_theta_s2(x = x, weights = prob_weights,
                                     nu_min = nu_eps, nu_eps = nu_eps,
                                     kappa_min = kappa_min,
                                     kappa_max = kappa_max)
  } else {
    theta_start <- small_circle_validate_pars(mu = theta_start$mu,
                                    kappa = theta_start$kappa,
                                    nu = theta_start$nu,
                                    allow_negative_nu = TRUE)
    canonical <- small_circle_canonicalize_theta(theta_start$mu, theta_start$nu)
    theta_start$mu <- canonical$mu
    theta_start$nu <- min(max(canonical$nu, nu_eps), 1 - nu_eps)
    theta_start$kappa <- min(max(theta_start$kappa, kappa_min), kappa_max)
  }

  objective <- function(par) {
    if (identical(nu_optim, "logistic")) {
      kappa_value <- min(max(log1p(exp(par[[1L]])), kappa_min), kappa_max)
      nu_value <- small_circle_logistic_bounded(par[[2L]], upper = 1 - nu_eps)
    } else {
      kappa_value <- min(max(par[[1L]], kappa_min), kappa_max)
      nu_value <- min(max(par[[2L]], 0), 1 - nu_eps)
    }

    mu_raw <- par[3:5]
    mu_norm <- sqrt(sum(mu_raw^2))
    if (!is.finite(mu_norm) || mu_norm <= 0) {
      return(.Machine$double.xmax / 100)
    }

    mu_value <- mu_raw / mu_norm
    value <- -small_circle_weighted_loglik_s2(mu = mu_value, kappa = kappa_value,
                                    nu = nu_value, x = x,
                                    prob_weights = prob_weights)
    if (!is.finite(value)) {
      return(.Machine$double.xmax / 100)
    }
    value
  }

  optim_control <- control$small_circle_optim_control %||% list(maxit = 500L,
                                                                reltol = 1e-10)
  if (identical(nu_optim, "logistic")) {
    opt <- stats::optim(
      par = c(log(expm1(theta_start$kappa)),
              small_circle_inverse_logistic_bounded(theta_start$nu, upper = 1 - nu_eps),
              theta_start$mu),
      fn = objective,
      method = "BFGS",
      control = optim_control
    )
    kappa_hat <- min(max(log1p(exp(opt$par[[1L]])), kappa_min), kappa_max)
    nu_hat <- small_circle_logistic_bounded(opt$par[[2L]], upper = 1 - nu_eps)
  } else {
    optim_method_box <- "L-BFGS-B"
    if (identical(optim_method_box, "L-BFGS-B") &&
        !is.null(optim_control$reltol)) {
      reltol_value <- as.numeric(optim_control$reltol)
      if (length(reltol_value) == 1L && is.finite(reltol_value) &&
          reltol_value > 0) {
        optim_control$factr <- reltol_value / .Machine$double.eps
      }
      optim_control$reltol <- NULL
    }
    lower_bounds <- c(kappa_min, 0, rep(-Inf, 3L))
    upper_bounds <- c(kappa_max, 1 - nu_eps, rep(Inf, 3L))
    opt <- stats::optim(
      par = c(theta_start$kappa, theta_start$nu, theta_start$mu),
      fn = objective,
      method = optim_method_box,
      lower = lower_bounds,
      upper = upper_bounds,
      control = optim_control
    )
    kappa_hat <- min(max(opt$par[[1L]], kappa_min), kappa_max)
    nu_hat <- min(max(opt$par[[2L]], 0), 1 - nu_eps)
  }

  mu_hat <- opt$par[3:5] / sqrt(sum(opt$par[3:5]^2))
  canonical <- small_circle_canonicalize_theta(mu_hat, nu_hat)

  list(mu = canonical$mu, kappa = kappa_hat, nu = canonical$nu,
       loglik = -opt$value, opt = opt, weighted_mle = TRUE,
       start_theta = theta_start, nu_optim = nu_optim)
}

# Mathematical and numerical helpers: simplex.

small_circle_logistic_bounded <- function(x, upper = 1 - 1e-6) {
  upper / (1 + exp(-x))
}
small_circle_inverse_logistic_bounded <- function(y, upper = 1 - 1e-6) {
  y <- min(max(y, 1e-8), upper - 1e-8)
  stats::qlogis(y / upper)
}
