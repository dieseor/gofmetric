# Margins of the open constraints of the spherical time mixture: nu(u) in
# (0, 1), kappa > 0, the beta-mixture weight in (0, 1) and positive shapes
stm_nu_eps <- 1e-6
stm_kappa_min <- 1e-8
stm_kappa_max <- 1e6
stm_weight_eps <- 0.01
stm_shape_lower <- 1e-6
stm_shape_upper <- 1e3

normalize_spherical_time_spec_data <- function(data, common_radius = FALSE,
                                               reference_scale = NULL,
                                               keep_scale = FALSE) {
  if (is.list(data) && !is.null(data$x) && !is.null(data$s)) {
    return(spherical_time_validate_data(data$x, data$s, common_radius,
                                        reference_scale, keep_scale))
  }

  mat <- as.matrix(data)
  if (!is.matrix(mat) || ncol(mat) != 4L || nrow(mat) == 0L ||
      any(!is.finite(mat))) {
    stop("Spherical time mixture data must be a non-empty finite matrix with ",
         "four columns (x1, x2, x3, s), or a list with fields x and s.")
  }

  spherical_time_validate_data(
    x = mat[, 1:3, drop = FALSE],
    s = mat[, 4L],
    common_radius = common_radius,
    reference_scale = reference_scale,
    keep_scale = keep_scale
  )
}
# Admitted data are a list with `x` and `s`; admitted centers are rows (x1, x2,
# x3, s).
spherical_time_spec_parts <- function(data) {
  if (is.list(data)) return(data)
  list(x = data[, 1:3, drop = FALSE], s = data[, 4L])
}
spherical_time_spec_obs_row <- function(data, idx) {
  c(data$x[idx, , drop = TRUE], data$s[idx])
}
spherical_time_spec_distance_matrix <- function(data, omega, control = list()) {

  left <- spherical_time_spec_parts(data)
  right <- spherical_time_spec_parts(omega)

  block_size <- 8L

  n_left <- nrow(left$x)
  n_right <- nrow(right$x)
  out <- matrix(0, nrow = n_left, ncol = n_right)

  for (block_start in seq.int(1L, n_right, by = block_size)) {
    block_end <- min(block_start + block_size - 1L, n_right)
    idx <- block_start:block_end

    dot_products <- left$x %*% t(right$x[idx, , drop = FALSE])
    dot_products <- pmin(pmax(dot_products, -1), 1)

    spatial <- acos(dot_products) / pi
    temporal <- abs(outer(left$s, right$s[idx], FUN = "-"))

    out[, idx] <- 0.5 * (spatial + temporal)
  }

  out
}
spherical_time_spec_profile_eval <- function(omega, t, theta, control = list()) {
  omega <- as.numeric(omega)
  center <- list(x = matrix(omega[1:3], nrow = 1L), s = omega[[4L]])
  fit <- theta

  t <- as.numeric(t)
  quadrature <- spherical_time_temporal_quadrature(
    fit$beta,
    n_nodes = as.integer(control$time_quad_n %||% 64L)
  )
  coefficients <- spherical_time_conditional_legendre_coefs(
    fit$gamma,
    quadrature$nodes,
    l_max = as.integer(control$profile_l_max %||% 100L),
    quad_n = as.integer(control$profile_quad_n %||% 400L)
  )

  as.numeric(spherical_time_profile_block(
    radii = matrix(t, nrow = 1L),
    rho = center$x[1L, 3L],
    center_s = center$s,
    time_nodes = quadrature$nodes,
    time_weights = quadrature$weights,
    coefficients = coefficients
  ))
}
spherical_time_spec_sample_profile_matrix_eval <- function(
  data,
  distance_matrix,
  theta,
  control = list()
) {
  prepared <- spherical_time_spec_sample_profile_sorted_prepare(
    data = data,
    sorted_distance_matrix = distance_matrix,
    theta = theta,
    control = control
  )

  block_size <- 8L

  n <- prepared$n
  out <- matrix(0, nrow = n, ncol = n)

  for (block_start in seq.int(1L, n, by = block_size)) {
    block_end <- min(block_start + block_size - 1L, n)
    row_indices <- block_start:block_end
    out[row_indices, ] <- spherical_time_profile_block(
      radii = distance_matrix[row_indices, , drop = FALSE],
      rho = prepared$rho[row_indices],
      center_s = prepared$center_s[row_indices],
      time_nodes = prepared$time_nodes,
      time_weights = prepared$time_weights,
      coefficients = prepared$coefficients
    )
  }

  out
}
spherical_time_spec_sample_profile_sorted_prepare <- function(
  data,
  sorted_distance_matrix,
  theta,
  control = list()
) {

  normalized <- data
  fit <- theta
  n <- nrow(normalized$x)

  quadrature <- spherical_time_temporal_quadrature(
    fit$beta,
    n_nodes = as.integer(control$time_quad_n %||% 64L)
  )
  coefficients <- spherical_time_conditional_legendre_coefs(
    fit$gamma,
    quadrature$nodes,
    l_max = as.integer(control$profile_l_max %||% 100L),
    quad_n = as.integer(control$profile_quad_n %||% 400L)
  )

  list(
    n = n,
    rho = as.numeric(normalized$x[, 3L]),
    center_s = as.numeric(normalized$s),
    time_nodes = quadrature$nodes,
    time_weights = quadrature$weights,
    coefficients = coefficients
  )
}
spherical_time_spec_sample_profile_sorted_block_eval <- function(
  data,
  sorted_distance_matrix,
  theta,
  row_indices,
  prepared = NULL,
  control = list()
) {

  sorted_distance_matrix <- as.matrix(sorted_distance_matrix)
  n <- nrow(sorted_distance_matrix)

  values <- spherical_time_profile_block_sorted(
    radii = sorted_distance_matrix[row_indices, , drop = FALSE],
    rho = prepared$rho[row_indices],
    center_s = prepared$center_s[row_indices],
    time_nodes = prepared$time_nodes,
    time_weights = prepared$time_weights,
    coefficients = prepared$coefficients
  )

  matrix(
    as.numeric(values),
    nrow = length(row_indices),
    ncol = n
  )
}
prep_spherical_time_fast <- function(
  spec,
  data,
  theta_hat,
  ks_prep = NULL,
  cvm_prep = NULL,
  control = list()
) {
  # Scores in the optimizer coordinates of both fits
  prep_fast_score_model(
    spec = spec,
    data = data,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control,
    par0 = spherical_time_pack_par(theta_hat),
    score_matrix_fn = spherical_time_score_matrix,
    sample_fn = function(n_aux, par) {
      normalize_spherical_time_spec_data(sample_spherical_time_mixture(n_aux, par))
    }
  )
}
make_spherical_time_mixture_spec <- function() {
  new_model_spec(
    name = "spherical_time_mixture_shared",
    # Composite null and fast bootstrap only: the fit is the unweighted MLE
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_spherical_time_mixture(data$x, data$s, control)
    },
    distance_matrix = spherical_time_spec_distance_matrix,
    profile_eval = spherical_time_spec_profile_eval,
    normalize_data = function(data, control = list(), keep_scale = FALSE) {
      normalize_spherical_time_spec_data(data, common_radius = TRUE,
                                         keep_scale = keep_scale)
    },
    n_obs = function(data, control = list()) nrow(data$x),
    observation_at = function(data, idx, control = list()) spherical_time_spec_obs_row(
      data, idx),
    extras = list(
      normalize_centers = function(omega, control, reference_scale) {
        centers <- normalize_spherical_time_spec_data(
          omega, reference_scale = reference_scale)
        cbind(centers$x, centers$s)
      },
      sample_profile_matrix_eval = spherical_time_spec_sample_profile_matrix_eval,
      sample_profile_sorted_prepare =
        spherical_time_spec_sample_profile_sorted_prepare,
      sample_profile_sorted_block_eval =
        spherical_time_spec_sample_profile_sorted_block_eval,
      fast_multiplier_prepare = function(data, theta_hat, ks_prep = NULL,
                                         cvm_prep = NULL, control = list()) {
        prep_spherical_time_fast(
          spec = make_spherical_time_mixture_spec(),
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

# Fitting, sampling and profiles for the spherical time mixture. In the
# notation of the paper, the time U has the two-beta mixture density with
# beta = (w, alpha1, beta1, alpha2, beta2) and, given U = u,
#   X ~ 1/2 SC(e3, kappa, nu(u)) + 1/2 SC(e3, kappa, -nu(u)),  nu(u) = a + b u,
# with gamma = (a, b, kappa), b < 0 and nu(u) in (0, 1) on [0, 1]. The code
# writes the second component as SC(-e3, kappa, nu(u)), which is the same law:
# both densities are proportional to exp(-kappa (x3 + nu)^2).

fit_spherical_time_mixture <- function(x, s, control = list()) {
  beta <- fit_spherical_time_temporal_beta_mixture2(s)
  gamma <- fit_spherical_time_spatial_mixture(x, s, control = control)
  temporal_loglik <- sum(spherical_time_temporal_log_density(s, beta))
  conditional_loglik <- spherical_time_spatial_loglik(x, s, gamma)
  n_parameters <- 8L
  list(
    beta = beta,
    gamma = gamma,
    temporal_loglik = temporal_loglik,
    conditional_loglik = conditional_loglik,
    loglik = temporal_loglik + conditional_loglik,
    n_parameters = n_parameters,
    aic = 2 * n_parameters - 2 * (temporal_loglik + conditional_loglik),
    bic = n_parameters * log(nrow(x)) -
      2 * (temporal_loglik + conditional_loglik)
  )
}
spherical_time_validate_data <- function(x, s, common_radius = FALSE,
                              reference_scale = NULL, keep_scale = FALSE) {
  x <- jp_normalize_unit_matrix(x, common_radius = common_radius,
                                reference_scale = reference_scale,
                                keep_scale = keep_scale)
  if (ncol(x) != 3L) {
    stop("The spherical time mixture model supports only S^2 data.")
  }
  if (!is.numeric(s) || length(s) != nrow(x) ||
      any(!is.finite(s)) || any(s <= 0 | s >= 1)) {
    stop("s must contain one finite value in (0, 1) for each row of x.")
  }
  s <- as.numeric(s)
  data <- list(x = x, s = s)
  if (keep_scale) {
    attr(data, "input_scale") <- attr(x, "input_scale", exact = TRUE)
    attr(data$x, "input_scale") <- NULL
  }
  data
}
spherical_time_pack_par <- function(fit) {
  c(spherical_time_temporal_pack_beta(fit$beta),
    spherical_time_spatial_pack_gamma(fit$gamma))
}
spherical_time_score_matrix <- function(data, par) {
  cbind(
    spherical_time_temporal_score_matrix(data$s, par[1:5]),
    spherical_time_spatial_score_matrix(data$x, data$s, par[6:8])
  )
}
sample_spherical_time_mixture <- function(n, par) {
  n <- as.integer(n)
  s <- sample_spherical_time_temporal_beta_mixture2(
    n, spherical_time_temporal_unpack_beta(par[1:5]))
  gamma <- spherical_time_spatial_unpack_par(par[6:8])
  nu <- spherical_time_spatial_nu(s, gamma)
  north <- stats::runif(n) <= 0.5
  x <- matrix(0, nrow = n, ncol = 3L)
  for (i in seq_len(n)) {
    x[i, ] <- r_sph_small_circle(n = 1L, mu = if (north[[i]]) c(0, 0, 1) else c(0, 0, -1),
                       kappa = gamma$kappa, nu = nu[[i]])
  }
  list(x = x, s = s)
}
spherical_time_temporal_quadrature <- function(beta, n_nodes = 64L) {
  n_nodes <- as.integer(n_nodes)
  beta <- spherical_time_temporal_canonicalize_beta(beta)
  # Gauss-Jacobi rule of a Beta(shape1, shape2) component, mapped to (0, 1)
  component_rule <- function(shape1, shape2, weight) {
    rule <- beta_mixture2_gauss_jacobi(n_nodes, alpha = shape2 - 1,
                                       beta = shape1 - 1)
    list(
      nodes = (rule$nodes + 1) / 2,
      weights = weight * rule$weights / rule$total_mass
    )
  }
  first <- component_rule(beta$alpha1, beta$beta1, beta$w)
  second <- component_rule(beta$alpha2, beta$beta2, 1 - beta$w)
  order_index <- order(c(first$nodes, second$nodes))
  list(
    nodes = c(first$nodes, second$nodes)[order_index],
    weights = c(first$weights, second$weights)[order_index],
    n_nodes_per_component = n_nodes,
    mass_error = abs(sum(c(first$weights, second$weights)) - 1)
  )
}
spherical_time_conditional_legendre_coefs <- function(gamma, time_nodes, l_max = 100L,
                                          quad_n = 400L) {
  time_nodes <- as.numeric(time_nodes)
  quadrature <- small_circle_gauss_legendre(as.integer(quad_n))
  z_nodes <- quadrature$nodes
  legendre <- cpp_dp_legendre_matrix(pmin(pmax(as.numeric(z_nodes), -1), 1),
                                     as.integer(l_max))
  nu <- spherical_time_spatial_nu(time_nodes, gamma)
  log_norm <- log(2) + small_circle_log_norm_constant(gamma$kappa, nu)
  north_log_density <- sweep(
    -gamma$kappa * outer(z_nodes, nu, FUN = "-")^2, 2L, log_norm, FUN = "-"
  )
  south_log_density <- sweep(
    -gamma$kappa * outer(-z_nodes, nu, FUN = "-")^2, 2L, log_norm, FUN = "-"
  )
  rotational_density <- exp(north_log_density) + exp(south_log_density)
  ell <- 0:as.integer(l_max)
  moments <- crossprod(
    legendre, sweep(rotational_density, 1L, quadrature$weights, FUN = "*"))
  coefficients <- t(sweep(moments, 1L, (2 * ell + 1) / 2, FUN = "*"))
  coefficients[, 1L] <- 1
  coefficients
}
spherical_time_profile_block <- function(radii, rho, center_s, time_nodes,
                                         time_weights, coefficients) {
  cpp_spherical_time_profile_block(as.matrix(radii), as.numeric(rho),
                                   as.numeric(center_s), as.numeric(time_nodes),
                                   as.numeric(time_weights),
                                   as.matrix(coefficients))
}
spherical_time_profile_block_sorted <- function(radii, rho, center_s, time_nodes,
                                                time_weights, coefficients) {
  cpp_spherical_time_profile_block_sorted(as.matrix(radii), as.numeric(rho),
                                          as.numeric(center_s),
                                          as.numeric(time_nodes),
                                          as.numeric(time_weights),
                                          as.matrix(coefficients))
}
fit_spherical_time_temporal_beta_mixture2 <- function(s) {
  s <- as.numeric(s)
  if (length(s) < 4L || any(!is.finite(s)) || any(s <= 0 | s >= 1)) {
    stop("s must contain at least four values in (0, 1).")
  }
  starts <- spherical_time_temporal_start_betas(s)
  nelder_mead_control <- list(maxit = 4000L, reltol = 1e-10)
  lbfgsb_control <- list(maxit = 1500L, factr = 1e7, pgtol = 1e-8)
  lower <- c(stats::qlogis(stm_weight_eps), rep(log(stm_shape_lower), 4L))
  upper <- c(stats::qlogis(1 - stm_weight_eps), rep(log(stm_shape_upper), 4L))
  objective <- function(par) {
    beta <- spherical_time_temporal_unpack_beta(par)
    value <- -sum(spherical_time_temporal_log_density(s, beta))
    if (is.finite(value)) value else .Machine$double.xmax / 100
  }
  fits <- unlist(lapply(starts, function(start) {
    par0 <- pmin(pmax(spherical_time_temporal_pack_beta(start), lower), upper)
    exploratory <- try(stats::optim(
      par0, objective, method = "Nelder-Mead", control = nelder_mead_control
    ), silent = TRUE)
    candidates <- list(par0)
    if (!inherits(exploratory, "try-error") && is.finite(exploratory$value)) {
      candidates[[length(candidates) + 1L]] <- pmin(
        pmax(exploratory$par, lower), upper)
    }
    lapply(candidates, function(candidate) {
      try(stats::optim(
        candidate,
        objective,
        method = "L-BFGS-B",
        lower = lower,
        upper = upper,
        control = lbfgsb_control
      ), silent = TRUE)
    })
  }), recursive = FALSE)
  selection <- select_optim_candidate(fits)
  if (is.null(selection)) {
    stop("All temporal two-beta-mixture optimizations failed.", call. = FALSE)
  }
  best <- selection$fit
  warn_bootstrap_optim(best, "Observed spherical mixture temporal fit")
  beta <- spherical_time_temporal_unpack_beta(best$par)

  # The fast correction needs an interior MLE
  tol <- 1e-5
  shapes <- unlist(beta[c("alpha1", "beta1", "alpha2", "beta2")], use.names = FALSE)
  if (beta$w - stm_weight_eps <= tol || 1 - stm_weight_eps - beta$w <= tol ||
      any(shapes - stm_shape_lower <= tol) || any(stm_shape_upper - shapes <= tol)) {
    stop(
      paste(
        "Temporal beta-mixture MLE is on an admissible boundary;",
        "fast multiplier preparation is invalid for the joint model."
      ),
      call. = FALSE
    )
  }
  c(beta, list(
    loglik = -best$value,
    opt = best,
    n_starts = length(starts),
    n_successful_starts = selection$n_valid,
    n_converged_starts = selection$n_converged,
    selected_converged = selection$selected_converged
  ))
}
fit_spherical_time_spatial_mixture <- function(x, u, control = list()) {
  u <- as.numeric(u)

  optim_control <- control[["optim"]] %||% list(maxit = 500L, reltol = 1e-10)
  base_start <- if (is.null(control$theta_start)) {
    spherical_time_spatial_initial_gamma(x = x, u = u)
  } else {
    spherical_time_spatial_validate_gamma(control$theta_start)
  }

  start_gammas <- list(
    base_start,
    modifyList(base_start, list(kappa = 10)),
    modifyList(base_start, list(kappa = 30)),
    modifyList(base_start, list(kappa = 60))
  )

  objective <- function(par) {
    gamma <- spherical_time_spatial_unpack_par(par)
    value <- -spherical_time_spatial_loglik(x = x, u = u, gamma = gamma)
    if (is.finite(value)) value else .Machine$double.xmax / 100
  }

  fits <- lapply(start_gammas, function(start_gamma) {
    try(stats::optim(
      par = spherical_time_spatial_pack_gamma(start_gamma),
      fn = objective,
      method = "BFGS",
      control = optim_control
    ), silent = TRUE)
  })
  selection <- select_optim_candidate(fits)
  if (is.null(selection)) stop("All time-varying mixture optimizations failed.")
  best <- selection$fit
  gamma <- spherical_time_spatial_unpack_par(best$par)
  warn_bootstrap_optim(best, "Observed spherical mixture spatial fit")
  c(gamma, list(
    loglik = -best$value,
    opt = best,
    n_starts = length(start_gammas),
    n_successful_starts = selection$n_valid,
    gamma_start = base_start
  ))
}
spherical_time_temporal_log_density <- function(s, beta) {
  s <- as.numeric(s)
  beta <- spherical_time_temporal_canonicalize_beta(beta)
  log1 <- stats::dbeta(s, beta$alpha1, beta$beta1, log = TRUE)
  log2 <- stats::dbeta(s, beta$alpha2, beta$beta2, log = TRUE)
  rotational_logsumexp2(log(beta$w) + log1, log1p(-beta$w) + log2)
}
spherical_time_spatial_loglik <- function(x, u, gamma) {
  sum(spherical_time_spatial_log_density(x = x, u = u, gamma = gamma))
}
spherical_time_temporal_pack_beta <- function(beta) {
  beta <- spherical_time_temporal_canonicalize_beta(beta)
  c(stats::qlogis(beta$w), log(beta$alpha1), log(beta$beta1),
    log(beta$alpha2), log(beta$beta2))
}
# Optimizer coordinates of gamma: logit of nu(0) in (nu_eps, 1 - nu_eps), logit
# of nu(1) in (nu_eps, nu(0)), and the inverse softplus of kappa
spherical_time_spatial_pack_gamma <- function(gamma) {
  start_prob <- (gamma$a - stm_nu_eps) / (1 - 2 * stm_nu_eps)
  end_prob <- (gamma$a + gamma$b - stm_nu_eps) / (gamma$a - stm_nu_eps)
  c(stats::qlogis(start_prob), stats::qlogis(end_prob),
    spherical_time_spatial_inverse_softplus(gamma$kappa))
}
spherical_time_temporal_score_matrix <- function(s, par) {
  s <- as.numeric(s)
  beta <- spherical_time_temporal_unpack_beta(par)
  log1 <- stats::dbeta(s, beta$alpha1, beta$beta1, log = TRUE)
  log2 <- stats::dbeta(s, beta$alpha2, beta$beta2, log = TRUE)
  log_mix <- rotational_logsumexp2(log(beta$w) + log1,
                                   log1p(-beta$w) + log2)
  responsibility1 <- exp(log(beta$w) + log1 - log_mix)
  responsibility2 <- 1 - responsibility1
  cbind(
    responsibility1 - beta$w,
    beta$alpha1 * responsibility1 *
      (log(s) - digamma(beta$alpha1) + digamma(beta$alpha1 + beta$beta1)),
    beta$beta1 * responsibility1 *
      (log1p(-s) - digamma(beta$beta1) + digamma(beta$alpha1 + beta$beta1)),
    beta$alpha2 * responsibility2 *
      (log(s) - digamma(beta$alpha2) + digamma(beta$alpha2 + beta$beta2)),
    beta$beta2 * responsibility2 *
      (log1p(-s) - digamma(beta$beta2) + digamma(beta$alpha2 + beta$beta2))
  )
}
spherical_time_spatial_score_matrix <- function(x, u, par) {
  path <- spherical_time_spatial_path_state(par[[1L]], par[[2L]], u)
  kappa <- spherical_time_spatial_unpack_par(par)$kappa
  nu <- path$nu
  z <- pmin(pmax(x[, 3L], -1), 1)

  log_north <- spherical_time_spatial_component_log_axis_density(z, kappa, nu)
  log_south <- spherical_time_spatial_component_log_axis_density(-z, kappa, nu)
  log_mix <- rotational_logsumexp2(log(0.5) + log_north, log(0.5) + log_south)
  responsibility_north <- exp(log(0.5) + log_north - log_mix)
  responsibility_south <- 1 - responsibility_north

  score_north <- small_circle_component_scores(s = z, kappa = kappa, nu = nu)
  score_south <- small_circle_component_scores(s = -z, kappa = kappa, nu = nu)
  score_nu <- responsibility_north * score_north[, 2L] +
    responsibility_south * score_south[, 2L]
  score_kappa <- (responsibility_north * score_north[, 1L] +
    responsibility_south * score_south[, 1L]) * stats::plogis(par[[3L]])
  cbind(score_nu * path$d_start_raw, score_nu * path$d_end_raw, score_kappa)
}
sample_spherical_time_temporal_beta_mixture2 <- function(n, beta) {
  n <- as.integer(n)
  beta <- spherical_time_temporal_canonicalize_beta(beta)
  component1 <- stats::runif(n) <= beta$w
  out <- numeric(n)
  out[component1] <- stats::rbeta(sum(component1), beta$alpha1, beta$beta1)
  out[!component1] <- stats::rbeta(sum(!component1), beta$alpha2, beta$beta2)
  rotational_clamp_unit_interval(out, eps = .Machine$double.eps)
}
spherical_time_spatial_nu <- function(u, gamma) {
  gamma$a + gamma$b * as.numeric(u)
}
# Label the components so that the first has the smaller mean
spherical_time_temporal_canonicalize_beta <- function(beta) {
  beta <- lapply(beta[c("w", "alpha1", "beta1", "alpha2", "beta2")], as.numeric)
  mean1 <- beta$alpha1 / (beta$alpha1 + beta$beta1)
  mean2 <- beta$alpha2 / (beta$alpha2 + beta$beta2)
  if (mean1 <= mean2) {
    return(c(beta, list(mean1 = mean1, mean2 = mean2, component_swapped = FALSE)))
  }
  list(
    w = 1 - beta$w,
    alpha1 = beta$alpha2,
    beta1 = beta$beta2,
    alpha2 = beta$alpha1,
    beta2 = beta$beta1,
    mean1 = mean2,
    mean2 = mean1,
    component_swapped = TRUE
  )
}
# control$theta_start of the spatial fit
spherical_time_spatial_validate_gamma <- function(gamma) {
  if (!is.list(gamma) || !all(c("a", "b", "kappa") %in% names(gamma))) {
    stop("theta_start must be a list with a, b and kappa.")
  }
  values <- vapply(gamma[c("a", "b", "kappa")], as.numeric, numeric(1L))
  if (any(!is.finite(values))) {
    stop("All time-varying mixture parameters must be finite scalars.")
  }
  nu_end <- values[["a"]] + values[["b"]]
  if (values[["b"]] >= 0) {
    stop("The latitude regression must be strictly decreasing: b < 0.")
  }
  if (any(c(values[["a"]], nu_end) <= stm_nu_eps) ||
      any(c(values[["a"]], nu_end) >= 1 - stm_nu_eps)) {
    stop("The latitude path a + b u must remain in (1e-6, 1 - 1e-6) on [0, 1].")
  }
  if (values[["kappa"]] < stm_kappa_min || values[["kappa"]] > stm_kappa_max) {
    stop("kappa must lie in [1e-8, 1e6].")
  }
  as.list(values)
}
spherical_time_temporal_start_betas <- function(s) {
  s <- as.numeric(s)
  split_probs <- c(0.2, 0.35, 0.5, 0.65, 0.8)
  candidates <- list()
  for (split_prob in split_probs) {
    cutoff <- stats::quantile(s, probs = split_prob, names = FALSE)
    group1 <- s <= cutoff
    if (all(group1) || !any(group1)) next
    comp1 <- spherical_time_temporal_moment_match(s[group1])
    comp2 <- spherical_time_temporal_moment_match(s[!group1])
    candidates[[length(candidates) + 1L]] <- spherical_time_temporal_canonicalize_beta(list(
      w = mean(group1), alpha1 = comp1$alpha, beta1 = comp1$beta,
      alpha2 = comp2$alpha, beta2 = comp2$beta
    ))
  }
  if (length(candidates) == 0L) {
    component <- spherical_time_temporal_moment_match(s)
    candidates[[1L]] <- spherical_time_temporal_canonicalize_beta(list(
      w = 0.5, alpha1 = component$alpha, beta1 = component$beta,
      alpha2 = component$alpha, beta2 = component$beta
    ))
  }
  candidates
}
spherical_time_temporal_unpack_beta <- function(par) {
  spherical_time_temporal_canonicalize_beta(list(
    w = rotational_bounded_weight(par[[1L]], weight_eps = stm_weight_eps),
    alpha1 = rotational_positive_parameter(par[[2L]], lower = stm_shape_lower,
                                           upper = stm_shape_upper),
    beta1 = rotational_positive_parameter(par[[3L]], lower = stm_shape_lower,
                                          upper = stm_shape_upper),
    alpha2 = rotational_positive_parameter(par[[4L]], lower = stm_shape_lower,
                                           upper = stm_shape_upper),
    beta2 = rotational_positive_parameter(par[[5L]], lower = stm_shape_lower,
                                          upper = stm_shape_upper)
  ))
}
# Starting gamma: medians of |x3| early and late in time on each hemisphere,
# averaged over the hemispheres
spherical_time_spatial_initial_gamma <- function(x, u) {
  z <- pmin(pmax(as.numeric(x[, 3L]), -1), 1)
  early <- u <= stats::quantile(u, probs = 1 / 3, names = FALSE)
  late <- u >= stats::quantile(u, probs = 2 / 3, names = FALSE)
  path_start <- function(values, index_early, index_late) {
    fallback <- stats::median(values, na.rm = TRUE)
    start <- stats::median(values[index_early], na.rm = TRUE)
    end <- stats::median(values[index_late], na.rm = TRUE)
    if (!is.finite(start)) start <- fallback
    if (!is.finite(end)) end <- fallback * 0.8
    start <- min(max(start, 0.08), 0.85)
    end <- min(max(end, stm_nu_eps * 2), start - 0.01)
    if (end <= stm_nu_eps) end <- max(stm_nu_eps * 2, start * 0.8)
    c(a = start, b = end - start)
  }

  north <- path_start(z[z >= 0], early[z >= 0], late[z >= 0])
  south <- path_start(-z[z < 0], early[z < 0], late[z < 0])
  fitted_mean <- ifelse(z >= 0, north[["a"]] + north[["b"]] * u,
                        -(south[["a"]] + south[["b"]] * u))
  variance <- stats::var(z - fitted_mean)
  kappa <- min(max(1 / (2 * max(variance, 0.01)), 1), 200)

  list(a = mean(c(north[["a"]], south[["a"]])),
       b = mean(c(north[["b"]], south[["b"]])),
       kappa = kappa)
}
spherical_time_spatial_unpack_par <- function(par) {
  # BFGS can evaluate very large finite values, for which plogis rounds to 0
  # or 1.
  prob_eps <- sqrt(.Machine$double.eps)
  start_prob <- pmin(pmax(stats::plogis(par[[1L]]), prob_eps), 1 - prob_eps)
  end_prob <- pmin(pmax(stats::plogis(par[[2L]]), prob_eps), 1 - prob_eps)
  start <- stm_nu_eps + (1 - stm_nu_eps - stm_nu_eps) * start_prob
  end <- stm_nu_eps + (start - stm_nu_eps) * end_prob
  list(
    a = start,
    b = end - start,
    kappa = min(max(spherical_time_spatial_softplus(par[[3L]]), stm_kappa_min),
                stm_kappa_max)
  )
}
# nu(u) and its derivatives with respect to the first two optimizer
# coordinates. The map is that of spherical_time_spatial_unpack_par, with the
# range 1 - 2 nu_eps rounded differently in the last bit.
spherical_time_spatial_path_state <- function(start_raw, end_raw, u) {
  prob_eps <- sqrt(.Machine$double.eps)
  p_start <- pmin(pmax(stats::plogis(start_raw), prob_eps), 1 - prob_eps)
  p_end <- pmin(pmax(stats::plogis(end_raw), prob_eps), 1 - prob_eps)
  range_nu <- 1 - 2 * stm_nu_eps
  start <- stm_nu_eps + range_nu * p_start
  end <- stm_nu_eps + (start - stm_nu_eps) * p_end
  d_start <- range_nu * p_start * (1 - p_start)
  d_end_start <- p_end * d_start
  d_end_end <- (start - stm_nu_eps) * p_end * (1 - p_end)

  list(
    nu = (1 - u) * start + u * end,
    d_start_raw = (1 - u) * d_start + u * d_end_start,
    d_end_raw = u * d_end_end
  )
}
spherical_time_spatial_log_density <- function(x, u, gamma) {
  nu <- spherical_time_spatial_nu(u, gamma)
  z <- pmin(pmax(x[, 3L], -1), 1)

  log_north <- spherical_time_spatial_component_log_axis_density(z, gamma$kappa, nu)
  log_south <- spherical_time_spatial_component_log_axis_density(-z, gamma$kappa, nu)
  -log(2 * pi) + rotational_logsumexp2(log(0.5) + log_north,
                                       log(0.5) + log_south)
}
spherical_time_spatial_inverse_softplus <- function(x) {
  x <- as.numeric(x)
  ifelse(x > 30, x, log(expm1(x)))
}
spherical_time_spatial_component_log_axis_density <- function(z, kappa, nu) {
  z <- as.numeric(z)
  nu <- as.numeric(nu)
  log_norm <- small_circle_log_norm_constant(kappa = kappa, nu = nu)
  -log(2) - log_norm - kappa * (z - nu)^2
}
spherical_time_temporal_moment_match <- function(s) {
  s <- rotational_clamp_unit_interval(s, eps = 1e-10)
  mean_s <- min(max(mean(s), 1e-5), 1 - 1e-5)
  variance_s <- stats::var(s)
  max_variance <- mean_s * (1 - mean_s) * (1 - 1e-6)
  variance_s <- min(max(variance_s, 1e-6), max_variance)
  precision <- min(
    max(mean_s * (1 - mean_s) / variance_s - 1, 2 * stm_shape_lower),
    stm_shape_upper / max(mean_s, 1 - mean_s))
  list(
    alpha = min(
      max(mean_s * precision, stm_shape_lower), stm_shape_upper),
    beta = min(max((1 - mean_s) * precision, stm_shape_lower),
               stm_shape_upper)
  )
}
spherical_time_spatial_softplus <- function(x) {
  x <- as.numeric(x)
  pmax(x, 0) + log1p(exp(-abs(x)))
}
