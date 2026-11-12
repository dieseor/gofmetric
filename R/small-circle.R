
fast_multiplier_small_circle_norm_constant <- function(kappa, nu) {
  root_kappa <- sqrt(as.numeric(kappa))
  (sqrt(pi) / (2 * root_kappa)) * (
    small_circle_erf(root_kappa * (1 - nu)) +
      small_circle_erf(root_kappa * (1 + nu))
  )
}


fast_multiplier_small_circle_dlogc_dkappa <- function(kappa, nu) {
  c_value <- fast_multiplier_small_circle_norm_constant(kappa, nu)
  -1 / (2 * kappa) +
    (
      (1 - nu) * exp(-kappa * (1 - nu)^2) +
        (1 + nu) * exp(-kappa * (1 + nu)^2)
    ) / (2 * kappa * c_value)
}


fast_multiplier_small_circle_dlogc_dnu <- function(kappa, nu) {
  c_value <- fast_multiplier_small_circle_norm_constant(kappa, nu)
  (
    exp(-kappa * (1 + nu)^2) -
      exp(-kappa * (1 - nu)^2)
  ) / c_value
}


fast_multiplier_small_circle_component_scores_natural <- function(s,
                                                                  kappa,
                                                                  nu) {
  cbind(
    -fast_multiplier_small_circle_dlogc_dkappa(kappa, nu) - (s - nu)^2,
    -fast_multiplier_small_circle_dlogc_dnu(kappa, nu) + 2 * kappa * (s - nu)
  )
}


normalize_small_circle_data <- function(data, control = list()) {
  x <- jp_normalize_unit_matrix(data, arg_name = "`data`", min_ncol = 3L)
  if (ncol(x) != 3L) {
    stop("Small Circle data must be a non-empty S^2 sample with three columns.")
  }
  x
}


normalize_small_circle_theta <- function(theta, ambient_dim = 3L) {
  if (!is.list(theta)) {
    stop("Small Circle theta must be a list containing `mu`, `kappa` and `nu`.")
  }

  params <- small_circle_validate_parameters(
    mu = theta$mu,
    kappa = theta$kappa,
    nu = theta$nu,
    allow_negative_nu = TRUE
  )
  canonical <- small_circle_canonicalize_theta(params$mu, params$nu)
  params$mu <- canonical$mu
  params$nu <- canonical$nu

  if (length(params$mu) != ambient_dim) {
    stop("Small Circle theta has incompatible ambient dimension.")
  }

  list(
    mu = params$mu,
    kappa = params$kappa,
    nu = params$nu,
    ambient_dim = length(params$mu)
  )
}


fit_small_circle_theta <- function(data,
                                   weights = NULL,
                                   null,
                                   control = list()) {
  x <- normalize_small_circle_data(data, control)

  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least the field `type`.")
  }

  if (identical(null$type, "simple")) {
    return(normalize_small_circle_theta(null$theta, ambient_dim = ncol(x)))
  }

  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }

  fit <- small_circle_mle_s2_weighted(
    x = x,
    weights = weights,
    control = control
  )

  normalize_small_circle_theta(fit, ambient_dim = ncol(x))
}


prepare_small_circle_fast_multiplier <- function(spec,
                                                 data,
                                                 theta_hat,
                                                 ks_prep = NULL,
                                                 cvm_prep = NULL,
                                                 control = list()) {
  x <- normalize_small_circle_data(data, control)
  theta_hat <- normalize_small_circle_theta(theta_hat, ambient_dim = ncol(x))
  chart <- fast_multiplier_sphere_chart(theta_hat$mu)
  par0 <- c(0, 0, theta_hat$kappa, theta_hat$nu)

  state_from_par <- function(par) {
    mapped <- fast_multiplier_sphere_chart_map(chart, par[1:2])
    normalize_small_circle_theta(
      list(mu = mapped$mu, kappa = par[[3L]], nu = par[[4L]]),
      ambient_dim = ncol(x)
    )
  }

  score_matrix_fn <- function(sample, par) {
    theta_state <- state_from_par(par)
    sample <- normalize_small_circle_data(sample, control)
    jac_mu <- fast_multiplier_sphere_chart_jacobian(chart, par[1:2])
    z <- pmin(pmax(as.numeric(sample %*% theta_state$mu), -1), 1)
    coeff_mu <- -2 * theta_state$kappa * (z - theta_state$nu)
    score_mu <- t(vapply(seq_len(nrow(sample)), function(i) {
      drop(t(jac_mu) %*% (coeff_mu[[i]] * sample[i, ]))
    }, numeric(2L)))
    score_scalar <- fast_multiplier_small_circle_component_scores_natural(
      s = z,
      kappa = theta_state$kappa,
      nu = theta_state$nu
    )
    cbind(score_mu, score_scalar)
  }

  sample_fn <- function(n_aux, par) {
    theta_state <- state_from_par(par)
    r_sph_small_circle(
      n = n_aux,
      mu = theta_state$mu,
      kappa = theta_state$kappa,
      nu = theta_state$nu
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


make_small_circle_spec <- function(distance_type = c("chordal", "geodesic")) {
  distance_type <- match.arg(distance_type)

  new_model_spec(
    name = sprintf("small_circle_%s", distance_type),
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_small_circle_theta(
        data = data,
        weights = weights,
        null = null,
        control = control
      )
    },
    distance_matrix = function(data, omega, control = list()) {
      x <- normalize_small_circle_data(data, control)
      omega_matrix <- normalize_small_circle_data(omega, control)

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
      theta <- normalize_small_circle_theta(theta)
      distance_profile_small_circle(
        omega = omega,
        t_values = as.numeric(t),
        mu = theta$mu,
        kappa = theta$kappa,
        nu = theta$nu,
        distance_type = distance_type,
        method = control$small_circle_profile_method %||% "legendre",
        l_max = as.integer(control$small_circle_L_max %||% 200L),
        quad_n = as.integer(control$small_circle_quad_n %||% 400L),
        tol = as.numeric(control$small_circle_tol %||% 1e-10),
        validate_against_integral = isTRUE(control$small_circle_validate_against_integral),
        validation_tol = as.numeric(control$small_circle_validation_tol %||% 5e-6)
      )
    },
    normalize_data = normalize_small_circle_data,
    n_obs = function(data, control = list()) {
      nrow(normalize_small_circle_data(data, control))
    },
    observation_at = function(data, idx, control = list()) {
      normalize_small_circle_data(data, control)[idx, , drop = TRUE]
    },
    extras = list(
      profile_matrix_eval = function(omega_grid, t_grid, theta, control = list()) {
        theta <- normalize_small_circle_theta(theta)
        distance_profile_small_circle_grid(
          omega_grid = omega_grid,
          mu = theta$mu,
          kappa = theta$kappa,
          nu = theta$nu,
          t_grid = t_grid,
          distance_type = distance_type,
          method = control$small_circle_profile_method %||% "legendre",
          l_max = as.integer(control$small_circle_L_max %||% 200L),
          quad_n = as.integer(control$small_circle_quad_n %||% 400L),
          tol = as.numeric(control$small_circle_tol %||% 1e-10)
        )
      },
      sample_profile_matrix_eval = function(data, distance_matrix, theta, control = list()) {
        if (!identical(distance_type, "geodesic")) {
          return(NULL)
        }

        theta <- normalize_small_circle_theta(theta)
        distance_profile_small_circle_cvm_grid(
          X = data,
          mu = theta$mu,
          kappa = theta$kappa,
          nu = theta$nu,
          method = control$small_circle_profile_method %||% "legendre",
          l_max = as.integer(control$small_circle_L_max %||% 200L),
          quad_n = as.integer(control$small_circle_quad_n %||% 400L),
          tol = as.numeric(control$small_circle_tol %||% 1e-10)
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
        prepare_small_circle_fast_multiplier(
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


small_circle_logistic_bounded <- function(x, upper = 1 - 1e-6) {
  upper / (1 + exp(-x))
}


small_circle_inverse_logistic_bounded <- function(y, upper = 1 - 1e-6) {
  y <- min(max(y, 1e-8), upper - 1e-8)
  stats::qlogis(y / upper)
}


small_circle_validate_parameters <- function(mu, kappa, nu, allow_negative_nu = FALSE) {
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = 3L)
  if (length(mu) != 3L) {
    stop("The Small Circle implementation currently supports only S^2, i.e. `mu` of length 3.")
  }

  kappa <- as.numeric(kappa)
  nu <- as.numeric(nu)
  if (length(kappa) != 1L || !is.finite(kappa) || kappa < 0) {
    stop("`kappa` must be a finite scalar in [0, Inf).")
  }
  if (length(nu) != 1L || !is.finite(nu)) {
    stop("`nu` must be a finite scalar.")
  }

  if (!allow_negative_nu && (nu < 0 || nu >= 1)) {
    stop("`nu` must lie in [0, 1).")
  }
  if (allow_negative_nu && abs(nu) >= 1) {
    stop("`nu` must lie in (-1, 1) before canonicalization.")
  }

  list(mu = mu, kappa = kappa, nu = nu)
}


small_circle_canonicalize_theta <- function(mu, nu, tol = 1e-12) {
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = 3L)
  nu <- as.numeric(nu)
  if (length(nu) != 1L || !is.finite(nu) || abs(nu) >= 1) {
    stop("`nu` must be a finite scalar in (-1, 1).")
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
  # Keep the scalar-kappa small-circle model while allowing batched axial offsets.
  params <- small_circle_validate_parameters(mu = c(0, 0, 1), kappa = kappa, nu = 0)
  nu <- as.numeric(nu)
  if (length(nu) == 0L || any(!is.finite(nu)) || any(nu < 0 | nu >= 1)) {
    stop("`nu` must contain finite values in [0, 1).")
  }
  if (params$kappa <= 0) {
    return(rep(0, length(nu)))
  }

  root_kappa <- sqrt(params$kappa)
  erf_sum <- small_circle_erf(root_kappa * (1 - nu)) +
    small_circle_erf(root_kappa * (1 + nu))
  log(sqrt(pi) / (4 * root_kappa)) + log(erf_sum)
}


small_circle_axis_density <- function(z, kappa, nu, log = FALSE) {
  params <- small_circle_validate_parameters(mu = c(0, 0, 1), kappa = kappa, nu = nu)
  z <- as.numeric(z)
  out <- rep(if (log) -Inf else 0, length(z))
  valid <- is.finite(z) & z >= -1 & z <= 1
  if (!any(valid)) {
    return(out)
  }

  if (params$kappa <= 0) {
    log_density <- rep(log(0.5), sum(valid))
  } else {
    log_density <- -log(2) - small_circle_log_norm_constant(params$kappa, params$nu) -
      params$kappa * (z[valid] - params$nu)^2
  }

  out[valid] <- if (log) log_density else exp(log_density)
  out
}


small_circle_axis_cdf <- function(z, kappa, nu) {
  params <- small_circle_validate_parameters(mu = c(0, 0, 1), kappa = kappa, nu = nu)
  z <- as.numeric(z)
  out <- numeric(length(z))
  out[z <= -1] <- 0
  out[z >= 1] <- 1
  active <- which(is.finite(z) & z > -1 & z < 1)
  if (length(active) == 0L) {
    return(out)
  }

  if (params$kappa <= 0) {
    out[active] <- (z[active] + 1) / 2
    return(out)
  }

  root_kappa <- sqrt(params$kappa)
  denominator <- small_circle_erf(root_kappa * (1 - params$nu)) +
    small_circle_erf(root_kappa * (1 + params$nu))
  numerator <- small_circle_erf(root_kappa * (z[active] - params$nu)) +
    small_circle_erf(root_kappa * (1 + params$nu))
  out[active] <- numerator / denominator
  pmin(pmax(out, 0), 1)
}


small_circle_legendre_coefficients <- function(kappa,
                                               nu,
                                               l_max = 150L,
                                               quad_n = 1000L,
                                               tol = 1e-10) {
  params <- small_circle_validate_parameters(mu = c(0, 0, 1), kappa = kappa, nu = nu)
  l_max <- as.integer(l_max)
  quad_n <- as.integer(quad_n)
  tol <- as.numeric(tol)

  if (params$kappa <= 0) {
    coeffs <- c(1, rep(0, l_max))
    return(list(coefficients = coeffs, a0_error = 0, max_abs_nonzero = 0))
  }

  quad <- small_circle_gauss_legendre(quad_n)
  legendre_matrix <- small_circle_legendre_matrix(quad$nodes, l_max = l_max)
  h_values <- exp(-params$kappa * (quad$nodes - params$nu)^2 -
    small_circle_log_norm_constant(params$kappa, params$nu))
  raw_moments <- as.numeric(crossprod(legendre_matrix, quad$weights * h_values))
  ell <- 0:l_max
  coeffs <- ((2 * ell + 1) / 2) * raw_moments
  coeffs[[1L]] <- 1

  a0_error <- abs(((1 / 2) * raw_moments[[1L]]) - 1)
  if (a0_error > tol) {
    stop(sprintf("Small Circle Legendre coefficient check failed: |a0 - 1| = %.3e.", a0_error))
  }

  list(
    coefficients = coeffs,
    a0_error = a0_error,
    max_abs_nonzero = if (l_max >= 1L) max(abs(coeffs[-1L])) else 0
  )
}


small_circle_projection_cdf_legendre <- function(x,
                                                 r,
                                                 coefficients,
                                                 enforce_bounds = TRUE) {
  x <- pmin(pmax(as.numeric(x), -1), 1)
  r <- pmin(pmax(as.numeric(r), -1), 1)
  coefficients <- as.numeric(coefficients)
  l_max <- length(coefficients) - 1L

  if (length(r) != 1L || !is.finite(r)) {
    stop("`r` must be a finite scalar.")
  }

  out <- (x + 1) / 2
  if (l_max < 1L) {
    return(out)
  }

  p_r <- as.numeric(small_circle_legendre_matrix(r, l_max = l_max))
  p_x <- small_circle_legendre_matrix(x, l_max = l_max + 1L)
  basis_matrix <- matrix(0, nrow = length(x), ncol = l_max)
  for (ell in seq_len(l_max)) {
    basis_matrix[, ell] <- (p_x[, ell + 2L] - p_x[, ell]) / (2 * (2 * ell + 1))
  }

  out <- out + as.numeric(basis_matrix %*% (coefficients[-1L] * p_r[-1L]))
  if (isTRUE(enforce_bounds)) {
    out <- pmin(pmax(out, 0), 1)
  }
  out
}


small_circle_projection_cdf_legendre_matrix <- function(x_matrix,
                                                        r,
                                                        coefficients,
                                                        enforce_bounds = TRUE) {
  x_matrix <- as.matrix(x_matrix)
  r <- pmin(pmax(as.numeric(r), -1), 1)
  coefficients <- as.numeric(coefficients)
  l_max <- length(coefficients) - 1L

  if (length(r) != nrow(x_matrix) || any(!is.finite(r))) {
    stop("`r` must be a finite vector of length nrow(`x_matrix`).")
  }

  if (identical(distance_profile_backend_current(), "cpp")) {
    return(distance_profile_cpp_call(
      "cpp_dp_projection_cdf_legendre_matrix",
      x_matrix,
      r,
      coefficients,
      isTRUE(enforce_bounds)
    ))
  }

  x_matrix <- pmin(pmax(x_matrix, -1), 1)
  out <- (x_matrix + 1) / 2
  if (l_max < 1L) {
    return(out)
  }

  p_r <- small_circle_legendre_matrix(r, l_max = l_max)
  p_x <- small_circle_legendre_matrix(as.numeric(x_matrix), l_max = l_max + 1L)

  for (ell in seq_len(l_max)) {
    basis_ell <- matrix(
      (p_x[, ell + 2L] - p_x[, ell]) / (2 * (2 * ell + 1)),
      nrow = nrow(x_matrix),
      ncol = ncol(x_matrix)
    )
    out <- out + sweep(
      basis_ell,
      1L,
      coefficients[[ell + 1L]] * p_r[, ell + 1L],
      FUN = "*"
    )
  }

  if (isTRUE(enforce_bounds)) {
    out <- pmin(pmax(out, 0), 1)
  }
  out
}


small_circle_distance_profile_integral <- function(omega,
                                                   t_values,
                                                   mu,
                                                   kappa,
                                                   nu,
                                                   distance_type = c("geodesic", "chordal"),
                                                   quad_n = 1000L) {
  distance_type <- match.arg(distance_type)
  params <- small_circle_validate_parameters(mu = mu, kappa = kappa, nu = nu)
  omega <- jp_normalize_unit_vector(omega, arg_name = "`omega`", min_length = 3L)
  if (length(omega) != 3L) {
    stop("The Small Circle implementation currently supports only S^2.")
  }

  t_values <- as.numeric(t_values)
  out <- numeric(length(t_values))
  upper_bound <- if (identical(distance_type, "geodesic")) pi else 2
  out[t_values <= 0] <- 0
  out[t_values >= upper_bound] <- 1
  active <- which(is.finite(t_values) & t_values > 0 & t_values < upper_bound)
  if (length(active) == 0L) {
    return(out)
  }

  if (params$kappa <= 0) {
    out[active] <- if (identical(distance_type, "geodesic")) {
      (1 - cos(t_values[active])) / 2
    } else {
      (t_values[active]^2) / 4
    }
    return(out)
  }

  r_value <- sum(omega * params$mu)
  thresholds <- sphere_distance_to_dot_threshold(t_values[active], distance_type = distance_type)
  if (abs(r_value - 1) <= 1e-12) {
    out[active] <- 1 - small_circle_axis_cdf(thresholds, kappa = params$kappa, nu = params$nu)
    return(pmin(pmax(out, 0), 1))
  }
  if (abs(r_value + 1) <= 1e-12) {
    out[active] <- small_circle_axis_cdf(-thresholds, kappa = params$kappa, nu = params$nu)
    return(pmin(pmax(out, 0), 1))
  }

  quad <- small_circle_gauss_legendre(as.integer(quad_n))
  density_z <- small_circle_axis_density(quad$nodes, kappa = params$kappa, nu = params$nu)
  kernel <- small_circle_projection_kernel(
    c_thresholds = thresholds,
    z_nodes = quad$nodes,
    r = r_value
  )
  out[active] <- as.numeric(kernel %*% (quad$weights * density_z))
  pmin(pmax(out, 0), 1)
}


small_circle_profile_matrix_legendre <- function(t_grid,
                                                 omega_grid,
                                                 mu,
                                                 coeffs,
                                                 l_max = length(coeffs) - 1L,
                                                 distance_type = c("geodesic", "chordal")) {
  distance_type <- match.arg(distance_type)
  omega_grid <- jp_normalize_unit_matrix(omega_grid, arg_name = "`omega_grid`", min_ncol = 3L)
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = ncol(omega_grid))
  coeffs <- as.numeric(coeffs)
  l_max <- as.integer(l_max)
  if (l_max != length(coeffs) - 1L) {
    stop("`l_max` must match `length(coeffs) - 1`.")
  }

  t_grid <- as.numeric(t_grid)
  n_omega <- nrow(omega_grid)
  upper_bound <- if (identical(distance_type, "geodesic")) pi else 2
  out <- matrix(0, nrow = n_omega, ncol = length(t_grid))

  if (length(t_grid) == 0L) {
    return(out)
  }

  active <- which(is.finite(t_grid) & t_grid > 0 & t_grid < upper_bound)
  out[, t_grid >= upper_bound] <- 1
  if (length(active) == 0L) {
    return(out)
  }

  thresholds <- sphere_distance_to_dot_threshold(t_grid[active], distance_type = distance_type)
  threshold_matrix <- matrix(thresholds, nrow = n_omega, ncol = length(active), byrow = TRUE)
  out[, active] <- 1 - small_circle_projection_cdf_legendre_matrix(
    x_matrix = threshold_matrix,
    r = as.numeric(omega_grid %*% mu),
    coefficients = coeffs
  )
  out <- pmin(pmax(out, 0), 1)

  for (i in seq_len(n_omega)) {
    out[i, ] <- small_circle_monotone_clip(
      t_values = t_grid,
      values = out[i, ],
      upper_bound = upper_bound
    )
  }
  out
}


small_circle_sample_profile_matrix_legendre <- function(X,
                                                        mu,
                                                        coeffs,
                                                        l_max = length(coeffs) - 1L) {
  X <- jp_normalize_unit_matrix(X, arg_name = "`X`", min_ncol = 3L)
  mu <- jp_normalize_unit_vector(mu, arg_name = "`mu`", min_length = ncol(X))
  coeffs <- as.numeric(coeffs)
  l_max <- as.integer(l_max)
  if (l_max != length(coeffs) - 1L) {
    stop("`l_max` must match `length(coeffs) - 1`.")
  }

  dot_products <- pmin(pmax(X %*% t(X), -1), 1)
  out <- 1 - small_circle_projection_cdf_legendre_matrix(
    x_matrix = dot_products,
    r = as.numeric(X %*% mu),
    coefficients = coeffs
  )
  out <- pmin(pmax(out, 0), 1)

  for (i in seq_len(nrow(X))) {
    out[i, ] <- small_circle_monotone_clip(
      t_values = acos(dot_products[i, ]),
      values = out[i, ],
      upper_bound = pi
    )
  }
  out
}


distance_profile_small_circle <- function(omega,
                                          t_values,
                                          mu,
                                          kappa,
                                          nu,
                                          distance_type = c("geodesic", "chordal"),
                                          method = c("legendre", "integral"),
                                          l_max = 150L,
                                          quad_n = 1000L,
                                          tol = 1e-10,
                                          validate_against_integral = FALSE,
                                          validation_tol = 5e-6) {
  distance_type <- match.arg(distance_type)
  method <- match.arg(method)
  params <- small_circle_validate_parameters(mu = mu, kappa = kappa, nu = nu)
  t_values <- as.numeric(t_values)

  if (is.matrix(omega)) {
    omega <- jp_normalize_unit_matrix(omega, arg_name = "`omega`", min_ncol = 3L)
    if (ncol(omega) != 3L) {
      stop("`omega` must have three columns for Small Circle profiles on S^2.")
    }
    if (length(t_values) == 1L) {
      t_values <- rep(t_values, nrow(omega))
    }
    if (length(t_values) != nrow(omega)) {
      stop("When `omega` is a matrix, `t_values` must have length 1 or nrow(omega).")
    }

    return(vapply(seq_len(nrow(omega)), function(i) {
      distance_profile_small_circle(
        omega = omega[i, ],
        t_values = t_values[i],
        mu = params$mu,
        kappa = params$kappa,
        nu = params$nu,
        distance_type = distance_type,
        method = method,
        l_max = l_max,
        quad_n = quad_n,
        tol = tol,
        validate_against_integral = validate_against_integral,
        validation_tol = validation_tol
      )
    }, numeric(1)))
  }

  omega <- jp_normalize_unit_vector(omega, arg_name = "`omega`", min_length = 3L)
  upper_bound <- if (identical(distance_type, "geodesic")) pi else 2
  out <- numeric(length(t_values))
  out[t_values <= 0] <- 0
  out[t_values >= upper_bound] <- 1
  active <- which(is.finite(t_values) & t_values > 0 & t_values < upper_bound)
  if (length(active) == 0L) {
    return(out)
  }

  if (params$kappa <= 0) {
    out[active] <- if (identical(distance_type, "geodesic")) {
      (1 - cos(t_values[active])) / 2
    } else {
      (t_values[active]^2) / 4
    }
    return(out)
  }

  if (identical(method, "integral")) {
    return(small_circle_distance_profile_integral(
      omega = omega,
      t_values = t_values,
      mu = params$mu,
      kappa = params$kappa,
      nu = params$nu,
      distance_type = distance_type,
      quad_n = quad_n
    ))
  }

  thresholds <- sphere_distance_to_dot_threshold(t_values[active], distance_type = distance_type)
  coeffs <- small_circle_legendre_coefficients(
    kappa = params$kappa,
    nu = params$nu,
    l_max = l_max,
    quad_n = quad_n,
    tol = tol
  )$coefficients
  cdf_values <- small_circle_projection_cdf_legendre(
    x = thresholds,
    r = sum(omega * params$mu),
    coefficients = coeffs
  )
  out[active] <- 1 - cdf_values
  out <- small_circle_monotone_clip(t_values = t_values, values = out, upper_bound = upper_bound)

  if (isTRUE(validate_against_integral)) {
    integral_values <- small_circle_distance_profile_integral(
      omega = omega,
      t_values = t_values,
      mu = params$mu,
      kappa = params$kappa,
      nu = params$nu,
      distance_type = distance_type,
      quad_n = quad_n
    )
    discrepancy <- max(abs(out - integral_values))
    if (discrepancy > validation_tol) {
      stop(sprintf(
        "Small Circle Legendre profile validation failed: max discrepancy %.3e exceeds %.3e.",
        discrepancy,
        validation_tol
      ))
    }
  }

  out
}


distance_profile_small_circle_grid <- function(omega_grid,
                                               mu,
                                               kappa,
                                               nu,
                                               t_grid,
                                               distance_type = c("geodesic", "chordal"),
                                               method = c("legendre", "integral"),
                                               l_max = 150L,
                                               quad_n = 1000L,
                                               tol = 1e-10) {
  distance_type <- match.arg(distance_type)
  method <- match.arg(method)
  params <- small_circle_validate_parameters(mu = mu, kappa = kappa, nu = nu)
  omega_grid <- jp_normalize_unit_matrix(omega_grid, arg_name = "`omega_grid`", min_ncol = 3L)
  t_grid <- as.numeric(t_grid)

  if (params$kappa <= 0) {
    base_profile <- if (identical(distance_type, "geodesic")) {
      (1 - cos(t_grid)) / 2
    } else {
      (t_grid^2) / 4
    }
    return(matrix(base_profile, nrow = nrow(omega_grid), ncol = length(t_grid), byrow = TRUE))
  }

  if (identical(method, "integral")) {
    quad <- small_circle_gauss_legendre(as.integer(quad_n))
    weighted_density <- quad$weights * small_circle_axis_density(
      quad$nodes,
      kappa = params$kappa,
      nu = params$nu
    )
    out <- projection_profile_matrix_integral(
      omega_grid = omega_grid,
      t_grid = t_grid,
      mu = params$mu,
      z_nodes = quad$nodes,
      weighted_density = weighted_density,
      distance_type = distance_type
    )
    thresholds <- sphere_distance_to_dot_threshold(t_grid, distance_type = distance_type)
    r_values <- as.numeric(omega_grid %*% params$mu)
    pos_idx <- which(abs(r_values - 1) <= 1e-12)
    if (length(pos_idx) > 0L) {
      out[pos_idx, ] <- 1 - small_circle_axis_cdf(
        thresholds,
        kappa = params$kappa,
        nu = params$nu
      )
    }
    neg_idx <- which(abs(r_values + 1) <= 1e-12)
    if (length(neg_idx) > 0L) {
      out[neg_idx, ] <- small_circle_axis_cdf(
        -thresholds,
        kappa = params$kappa,
        nu = params$nu
      )
    }
    return(out)
  }

  coeffs <- small_circle_legendre_coefficients(
    kappa = params$kappa,
    nu = params$nu,
    l_max = l_max,
    quad_n = quad_n,
    tol = tol
  )$coefficients
  small_circle_profile_matrix_legendre(
    t_grid = t_grid,
    omega_grid = omega_grid,
    mu = params$mu,
    coeffs = coeffs,
    l_max = l_max,
    distance_type = distance_type
  )
}


distance_profile_small_circle_cvm_grid <- function(X,
                                                   mu,
                                                   kappa,
                                                   nu,
                                                   method = c("legendre", "integral"),
                                                   l_max = 150L,
                                                   quad_n = 1000L,
                                                   tol = 1e-10) {
  method <- match.arg(method)
  X <- jp_normalize_unit_matrix(X, arg_name = "`X`", min_ncol = 3L)
  params <- small_circle_validate_parameters(mu = mu, kappa = kappa, nu = nu)

  if (params$kappa <= 0) {
    dot_products <- pmin(pmax(X %*% t(X), -1), 1)
    return((1 - dot_products) / 2)
  }

  if (identical(method, "integral")) {
    quad <- small_circle_gauss_legendre(as.integer(quad_n))
    weighted_density <- quad$weights * small_circle_axis_density(
      quad$nodes,
      kappa = params$kappa,
      nu = params$nu
    )
    return(projection_sample_profile_matrix_integral(
      X = X,
      mu = params$mu,
      z_nodes = quad$nodes,
      weighted_density = weighted_density
    ))
  }

  coeffs <- small_circle_legendre_coefficients(
    kappa = params$kappa,
    nu = params$nu,
    l_max = l_max,
    quad_n = quad_n,
    tol = tol
  )$coefficients
  small_circle_sample_profile_matrix_legendre(
    X = X,
    mu = params$mu,
    coeffs = coeffs,
    l_max = l_max
  )
}


r_sph_small_circle <- function(n, mu, kappa, nu, check = TRUE) {
  n <- as.integer(n)
  if (length(n) != 1L || !is.finite(n) || n < 1L) {
    stop("`n` must be a strictly positive integer.")
  }

  params <- small_circle_validate_parameters(mu = mu, kappa = kappa, nu = nu)
  if (params$kappa <= 0) {
    x <- jp_uniform_sphere(n = n, ambient_dim = 3L)
    if (isTRUE(check)) {
      expect_norms <- sqrt(rowSums(x^2))
      if (max(abs(expect_norms - 1)) > 1e-8) {
        stop("Small Circle uniform sampler returned non-unit vectors.")
      }
    }
    return(x)
  }

  sigma <- 1 / sqrt(2 * params$kappa)
  lower_prob <- stats::pnorm((-1 - params$nu) / sigma)
  upper_prob <- stats::pnorm((1 - params$nu) / sigma)
  uniforms <- stats::runif(n)
  z <- params$nu + sigma * stats::qnorm(lower_prob + uniforms * (upper_prob - lower_prob))
  z <- pmin(pmax(z, -1), 1)

  phi <- stats::runif(n, min = 0, max = 2 * pi)
  basis <- jp_orthonormal_complement(params$mu)
  tangent <- tcrossprod(cos(phi), basis[, 1L]) + tcrossprod(sin(phi), basis[, 2L])
  radial <- sqrt(pmax(0, 1 - z^2))
  x <- tcrossprod(z, params$mu) + sweep(tangent, 1, radial, "*")

  if (isTRUE(check)) {
    norms <- sqrt(rowSums(x^2))
    if (any(!is.finite(norms)) || max(abs(norms - 1)) > 1e-8) {
      stop("Small Circle sampler returned non-unit vectors.")
    }
  }

  x
}


small_circle_weighted_loglik_s2 <- function(mu,
                                            kappa,
                                            nu,
                                            x,
                                            prob_weights = NULL) {
  params <- small_circle_validate_parameters(mu = mu, kappa = kappa, nu = nu)
  x <- jp_normalize_unit_matrix(x, arg_name = "`x`", min_ncol = 3L)
  prob_weights <- if (is.null(prob_weights)) {
    rep(1 / nrow(x), nrow(x))
  } else {
    jp_normalize_probability_weights(prob_weights, nrow(x))
  }

  projections <- as.numeric(x %*% params$mu)
  -small_circle_log_norm_constant(params$kappa, params$nu) -
    params$kappa * sum(prob_weights * (projections - params$nu)^2)
}


small_circle_start_theta_s2 <- function(x,
                                        weights = NULL,
                                        nu_min = 1e-6,
                                        nu_eps = 1e-6,
                                        kappa_min = 1e-8,
                                        kappa_max = 1e6) {
  x <- jp_normalize_unit_matrix(x, arg_name = "`x`", min_ncol = 3L)
  prob_weights <- if (is.null(weights)) {
    rep(1 / nrow(x), nrow(x))
  } else {
    jp_normalize_probability_weights(weights, nrow(x))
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


small_circle_mle_s2_weighted <- function(x,
                                         weights = NULL,
                                         control = list()) {
  x <- jp_normalize_unit_matrix(x, arg_name = "`x`", min_ncol = 3L)
  prob_weights <- if (is.null(weights)) {
    rep(1 / nrow(x), nrow(x))
  } else {
    jp_normalize_probability_weights(weights, nrow(x))
  }

  nu_eps <- as.numeric(control$small_circle_nu_eps %||% 1e-6)
  kappa_min <- as.numeric(control$small_circle_kappa_min %||% 1e-8)
  kappa_max <- as.numeric(control$small_circle_kappa_max %||% 1e6)
  nu_optim <- match.arg(
    as.character(control$small_circle_nu_optim %||% "logistic"),
    choices = c("logistic", "box")
  )
  theta_start <- control$small_circle_mle_start_theta %||% control$theta_start %||% control$jp_mle_start_theta %||% NULL

  if (is.null(theta_start)) {
    theta_start <- small_circle_start_theta_s2(
      x = x,
      weights = prob_weights,
      nu_min = nu_eps,
      nu_eps = nu_eps,
      kappa_min = kappa_min,
      kappa_max = kappa_max
    )
  } else {
    theta_start <- small_circle_validate_parameters(
      mu = theta_start$mu,
      kappa = theta_start$kappa,
      nu = theta_start$nu,
      allow_negative_nu = TRUE
    )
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
    value <- -small_circle_weighted_loglik_s2(
      mu = mu_value,
      kappa = kappa_value,
      nu = nu_value,
      x = x,
      prob_weights = prob_weights
    )
    if (!is.finite(value)) {
      return(.Machine$double.xmax / 100)
    }
    value
  }

  optim_control <- control$small_circle_optim_control %||% list(maxit = 500L, reltol = 1e-10)
  if (identical(nu_optim, "logistic")) {
    opt <- stats::optim(
      par = c(
        log(expm1(theta_start$kappa)),
        small_circle_inverse_logistic_bounded(theta_start$nu, upper = 1 - nu_eps),
        theta_start$mu
      ),
      fn = objective,
      method = control$small_circle_optim_method %||% "BFGS",
      control = optim_control
    )
    kappa_hat <- min(max(log1p(exp(opt$par[[1L]])), kappa_min), kappa_max)
    nu_hat <- small_circle_logistic_bounded(opt$par[[2L]], upper = 1 - nu_eps)
  } else {
    optim_method_box <- control$small_circle_optim_method %||% "L-BFGS-B"
    if (identical(optim_method_box, "L-BFGS-B") && !is.null(optim_control$reltol)) {
      reltol_value <- as.numeric(optim_control$reltol)
      if (length(reltol_value) == 1L && is.finite(reltol_value) && reltol_value > 0) {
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

  list(
    mu = canonical$mu,
    kappa = kappa_hat,
    nu = canonical$nu,
    loglik = -opt$value,
    opt = opt,
    weighted_mle = TRUE,
    start_theta = theta_start,
    nu_optim = nu_optim
  )
}
