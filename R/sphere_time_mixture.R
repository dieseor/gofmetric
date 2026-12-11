# Lower margin of the beta shapes of the time law; the other margins of the
# spherical time mixture are the s2_* constants
stm_shape_lower <- 1e-6

normalize_spherical_time_spec_data <- function(data, common_radius = FALSE) {
  if (!is.list(data) || is.null(data$x) || is.null(data$s)) {
    mat <- as.matrix(data)
    if (!is.matrix(mat) || ncol(mat) != 4L || nrow(mat) == 0L ||
        any(!is.finite(mat))) {
      stop("Spherical time mixture data must be a non-empty finite matrix ",
           "with four columns (x1, x2, x3, s), or a list with fields x and s.")
    }
    data <- list(x = mat[, 1:3, drop = FALSE], s = mat[, 4L])
  }

  x <- normalize_s2_data(data$x, common_radius = common_radius)
  s <- data$s
  if (!is.numeric(s) || length(s) != nrow(x) ||
      any(!is.finite(s)) || any(s <= 0 | s >= 1)) {
    stop("s must contain one finite value in (0, 1) for each row of x.")
  }
  list(x = x, s = as.numeric(s))
}
# Admitted data are a list with `x` and `s`; admitted centers are rows (x1, x2,
# x3, s).
spherical_time_spec_parts <- function(data) {
  if (is.list(data)) return(data)
  list(x = data[, 1:3, drop = FALSE], s = data[, 4L])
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
# Evaluator of the profiles at the sample points `rows` with their sorted
# radii, the rows of `radii`
spherical_time_spec_sample_profile_sorted_block <- function(data, theta,
                                                            control) {
  quadrature <- spherical_time_temporal_quadrature(
    theta$beta,
    n_nodes = as.integer(control$time_quad_n %||% 64L)
  )
  coefficients <- spherical_time_conditional_legendre_coefs(
    theta$gamma,
    quadrature$nodes,
    l_max = as.integer(control$profile_l_max %||% 100L),
    quad_n = as.integer(control$profile_quad_n %||% 400L)
  )
  function(radii, rows) {
    cpp_spherical_time_profile_block_sorted(
      radii[rows, , drop = FALSE],
      as.numeric(data$x[rows, 3L]),
      as.numeric(data$s[rows]),
      quadrature$nodes,
      quadrature$weights,
      coefficients
    )
  }
}
prep_spherical_time_fast <- function(data, theta_hat, control) {
  # Scores in the optimizer coordinates of both fits
  par0 <- spherical_time_pack_par(theta_hat)
  prep_fast_score_model(
    data, control,
    score_matrix_fn = function(sample) {
      cbind(spherical_time_temporal_score_matrix(sample$s, par0[1:5]),
            spherical_time_spatial_score_matrix(sample$x, sample$s, par0[6:8]))
    },
    sample_fn = function(n_aux) {
      normalize_spherical_time_spec_data(sample_spherical_time_mixture(n_aux,
                                                                       par0))
    }
  )
}
make_spherical_time_mixture_spec <- function() {
  new_model_spec(
    name = "spherical_time_mixture_shared",
    # Composite null and fast bootstrap only: the fit is the unweighted MLE
    fit_theta = function(data, weights = NULL, null, control = list()) {
      list(beta = fit_spherical_time_temporal_beta_mixture2(data$s),
           gamma = fit_spherical_time_spatial_mixture(data$x, data$s,
                                                      control = control))
    },
    distance_matrix = spherical_time_spec_distance_matrix,
    # Fast bootstrap only: the sorted-block hook gives every observed profile
    profile_eval = NULL,
    normalize_data = function(data, control = list()) {
      normalize_spherical_time_spec_data(data, common_radius = TRUE)
    },
    sample_profile_sorted_block =
      spherical_time_spec_sample_profile_sorted_block,
    fast_multiplier_prepare = prep_spherical_time_fast
  )
}

# Fitting, sampling and profiles for the spherical time mixture. In the
# notation of the paper, the time U has the two-beta mixture density with
# beta = (w, alpha1, beta1, alpha2, beta2) and, given U = u,
#   X ~ 1/2 SC(e3, kappa, nu(u)) + 1/2 SC(e3, kappa, -nu(u)),  nu(u) = a + b u,
# with gamma = (a, b, kappa), b < 0 and nu(u) in (0, 1) on [0, 1]. The code
# writes the second component as SC(-e3, kappa, nu(u)), which is the same law:
# both densities are proportional to exp(-kappa (x3 + nu)^2).

spherical_time_pack_par <- function(fit) {
  c(spherical_time_temporal_pack_beta(fit$beta),
    spherical_time_spatial_pack_gamma(fit$gamma))
}
# Each observation draws its hemisphere, then the uniform of its axial
# coordinate and its longitude
sample_spherical_time_mixture <- function(n, par) {
  n <- as.integer(n)
  s <- sample_spherical_time_temporal_beta_mixture2(
    n, spherical_time_temporal_unpack_beta(par[1:5]))
  gamma <- spherical_time_spatial_unpack_par(par[6:8])
  north <- runif(n) <= 0.5
  u <- matrix(runif(2L * n), nrow = 2L)
  z <- small_circle_axial_quantile(u[1L, ], gamma$kappa,
                                   spherical_time_spatial_nu(s, gamma))
  x <- matrix(0, nrow = n, ncol = 3L)
  x[north, ] <- rotational_s2_points(z[north], 2 * pi * u[2L, north],
                                     c(0, 0, 1))
  x[!north, ] <- rotational_s2_points(z[!north], 2 * pi * u[2L, !north],
                                      c(0, 0, -1))
  list(x = x, s = s)
}
spherical_time_temporal_quadrature <- function(beta, n_nodes) {
  n_nodes <- as.integer(n_nodes)
  beta <- spherical_time_temporal_canonicalize_beta(beta)
  # Gauss-Jacobi rule of a Beta(shape1, shape2) component, mapped to (0, 1)
  component_rule <- function(shape1, shape2, weight) {
    rule <- beta_mixture2_gauss_jacobi(n_nodes, alpha = shape2 - 1,
                                       beta = shape1 - 1)
    list(
      nodes = (rule$nodes + 1) / 2,
      weights = weight * rule$weights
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
# Legendre coefficients of the conditional densities of x3 at the times
# time_nodes, one row per time
spherical_time_conditional_legendre_coefs <- function(gamma, time_nodes, l_max,
                                                      quad_n) {
  nu <- spherical_time_spatial_nu(time_nodes, gamma)
  log_norm <- log(2) + small_circle_log_norm_constant(gamma$kappa, nu)
  coefficients <- t(legendre_coefficients(function(z) {
    north_log_density <- sweep(
      -gamma$kappa * outer(z, nu, FUN = "-")^2, 2L, log_norm, FUN = "-"
    )
    south_log_density <- sweep(
      -gamma$kappa * outer(-z, nu, FUN = "-")^2, 2L, log_norm, FUN = "-"
    )
    exp(north_log_density) + exp(south_log_density)
  }, as.integer(l_max), as.integer(quad_n)))
  coefficients[, 1L] <- 1
  coefficients
}
fit_spherical_time_temporal_beta_mixture2 <- function(s) {
  s <- as.numeric(s)
  if (length(s) < 4L || any(!is.finite(s)) || any(s <= 0 | s >= 1)) {
    stop("s must contain at least four values in (0, 1).")
  }
  starts <- spherical_time_temporal_start_betas(s)
  lower <- c(qlogis(s2_weight_eps), rep(log(stm_shape_lower), 4L))
  upper <- c(qlogis(1 - s2_weight_eps), rep(log(s2_shape_upper), 4L))
  objective <- penalized(function(par) {
    -sum(spherical_time_temporal_log_density(
      s, spherical_time_temporal_unpack_beta(par)))
  })
  # L-BFGS-B from each start and from its Nelder-Mead exploration
  candidates <- unlist(lapply(starts, function(start) {
    par0 <- pmin(pmax(spherical_time_temporal_pack_beta(start), lower), upper)
    explored <- try(optim(par0, objective, method = "Nelder-Mead",
                          control = list(maxit = 4000L, reltol = 1e-10)),
                    silent = TRUE)
    c(list(par0), if (!inherits(explored, "try-error")) {
      list(pmin(pmax(explored$par, lower), upper))
    })
  }), recursive = FALSE)
  selection <- optim_multistart(
    candidates, objective, method = "L-BFGS-B", lower = lower, upper = upper,
    control = list(maxit = 1500L, factr = 1e7, pgtol = 1e-8)
  )
  if (is.null(selection)) {
    stop("All temporal two-beta-mixture optimizations failed.", call. = FALSE)
  }
  best <- selection$fit
  warn_bootstrap_optim(best, "Observed spherical mixture temporal fit")
  beta <- spherical_time_temporal_unpack_beta(best$par)

  # The fast correction needs an interior MLE
  values <- unlist(beta[c("w", "alpha1", "beta1", "alpha2", "beta2")],
                   use.names = FALSE)
  if (any(values - c(s2_weight_eps, rep(stm_shape_lower, 4L)) <= 1e-5 |
          c(1 - s2_weight_eps, rep(s2_shape_upper, 4L)) - values <= 1e-5)) {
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

  base_start <- if (is.null(control$theta_start)) {
    spherical_time_spatial_initial_gamma(x = x, u = u)
  } else {
    spherical_time_spatial_validate_gamma(control$theta_start)
  }
  start_gammas <- c(list(base_start), lapply(c(10, 30, 60), function(kappa) {
    modifyList(base_start, list(kappa = kappa))
  }))

  objective <- penalized(function(par) {
    -sum(spherical_time_spatial_log_density(
      x, u, spherical_time_spatial_unpack_par(par)))
  })
  selection <- optim_multistart(
    lapply(start_gammas, spherical_time_spatial_pack_gamma), objective,
    method = "BFGS",
    control = control[["optim"]] %||% list(maxit = 500L, reltol = 1e-10)
  )
  if (is.null(selection)) stop("All time-varying mixture optimizations failed.")
  best <- selection$fit
  warn_bootstrap_optim(best, "Observed spherical mixture spatial fit")
  c(spherical_time_spatial_unpack_par(best$par), list(
    loglik = -best$value,
    opt = best,
    n_starts = length(start_gammas),
    n_successful_starts = selection$n_valid,
    gamma_start = base_start
  ))
}
# Log terms of the two beta components of the time law at s, with their
# weights
spherical_time_temporal_log_components <- function(s, beta) {
  list(log(beta$w) + dbeta(s, beta$alpha1, beta$beta1, log = TRUE),
       log1p(-beta$w) + dbeta(s, beta$alpha2, beta$beta2, log = TRUE))
}
spherical_time_temporal_log_density <- function(s, beta) {
  log_terms <- spherical_time_temporal_log_components(
    as.numeric(s), spherical_time_temporal_canonicalize_beta(beta))
  rotational_logsumexp2(log_terms[[1L]], log_terms[[2L]])
}
spherical_time_temporal_pack_beta <- function(beta) {
  beta <- spherical_time_temporal_canonicalize_beta(beta)
  rotational_pack_weight_shapes(beta$w, c(beta$alpha1, beta$beta1,
                                          beta$alpha2, beta$beta2))
}
# Optimizer coordinates of gamma: logit of nu(0) in (nu_eps, 1 - nu_eps), logit
# of nu(1) in (nu_eps, nu(0)), and the inverse softplus of kappa
spherical_time_spatial_pack_gamma <- function(gamma) {
  start_prob <- (gamma$a - s2_nu_eps) / (1 - 2 * s2_nu_eps)
  end_prob <- (gamma$a + gamma$b - s2_nu_eps) / (gamma$a - s2_nu_eps)
  c(qlogis(start_prob), qlogis(end_prob),
    inverse_softplus(gamma$kappa))
}
spherical_time_temporal_score_matrix <- function(s, par) {
  s <- as.numeric(s)
  beta <- spherical_time_temporal_unpack_beta(par)
  log_terms <- spherical_time_temporal_log_components(s, beta)
  responsibility1 <- rotational_responsibility(log_terms[[1L]],
                                               log_terms[[2L]])
  cbind(responsibility1 - beta$w,
        beta_shape_scores(s, responsibility1, beta$alpha1, beta$beta1),
        beta_shape_scores(s, 1 - responsibility1, beta$alpha2, beta$beta2))
}
spherical_time_spatial_score_matrix <- function(x, u, par) {
  gamma <- spherical_time_spatial_unpack_par(par)
  log_terms <- spherical_time_spatial_log_components(x, u, gamma)
  north <- rotational_responsibility(log_terms$north, log_terms$south)
  # Scores in (kappa, nu)
  scores <-
    north * small_circle_component_scores(log_terms$z, gamma$kappa,
                                          log_terms$nu) +
    (1 - north) * small_circle_component_scores(-log_terms$z, gamma$kappa,
                                                log_terms$nu)
  # Derivatives of nu(u) = (1 - u) nu(0) + u nu(1) in the logits par[1:2] of
  # spherical_time_spatial_unpack_par
  prob <- rotational_bounded_weight(par[1:2], sqrt(.Machine$double.eps))
  d_start <- (1 - 2 * s2_nu_eps) * prob[[1L]] * (1 - prob[[1L]])
  cbind(scores[, 2L] * ((1 - u) * d_start + u * (prob[[2L]] * d_start)),
        scores[, 2L] * (u * ((gamma$a - s2_nu_eps) * prob[[2L]] *
                               (1 - prob[[2L]]))),
        scores[, 1L] * plogis(par[[3L]]))
}
sample_spherical_time_temporal_beta_mixture2 <- function(n, beta) {
  n <- as.integer(n)
  beta <- spherical_time_temporal_canonicalize_beta(beta)
  component1 <- runif(n) <= beta$w
  out <- numeric(n)
  out[component1] <- rbeta(sum(component1), beta$alpha1, beta$beta1)
  out[!component1] <- rbeta(sum(!component1), beta$alpha2, beta$beta2)
  rotational_clamp_unit_interval(out, eps = .Machine$double.eps)
}
spherical_time_spatial_nu <- function(u, gamma) {
  gamma$a + gamma$b * as.numeric(u)
}
# Label the components so that the first has the smaller mean
spherical_time_temporal_canonicalize_beta <- function(beta) {
  beta <- lapply(beta[c("w", "alpha1", "beta1", "alpha2", "beta2")], as.numeric)
  means <- c(beta$alpha1 / (beta$alpha1 + beta$beta1),
             beta$alpha2 / (beta$alpha2 + beta$beta2))
  swapped <- means[[1L]] > means[[2L]]
  if (swapped) {
    beta <- list(w = 1 - beta$w, alpha1 = beta$alpha2, beta1 = beta$beta2,
                 alpha2 = beta$alpha1, beta2 = beta$beta1)
  }
  c(beta, list(mean1 = min(means), mean2 = max(means),
               component_swapped = swapped))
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
  if (any(c(values[["a"]], nu_end) <= s2_nu_eps) ||
      any(c(values[["a"]], nu_end) >= 1 - s2_nu_eps)) {
    stop("The latitude path a + b u must remain in (1e-6, 1 - 1e-6) on [0, 1].")
  }
  if (values[["kappa"]] < s2_kappa_min || values[["kappa"]] > s2_kappa_max) {
    stop("kappa must lie in [1e-8, 1e6].")
  }
  as.list(values)
}
# Starts at splits of the times at several quantiles, each group fitted by
# moments
spherical_time_temporal_start_betas <- function(s) {
  moment_match <- function(s) {
    s <- rotational_clamp_unit_interval(s, eps = 1e-10)
    m <- min(max(mean(s), 1e-5), 1 - 1e-5)
    beta_moment_match(m, var(s), stm_shape_lower, s2_shape_upper,
                      s2_shape_upper / max(m, 1 - m))
  }
  candidates <- list()
  for (split_prob in c(0.2, 0.35, 0.5, 0.65, 0.8)) {
    group1 <- s <= quantile(s, probs = split_prob, names = FALSE)
    if (all(group1) || !any(group1)) next
    comp1 <- moment_match(s[group1])
    comp2 <- moment_match(s[!group1])
    candidates[[length(candidates) + 1L]] <- spherical_time_temporal_canonicalize_beta(list(
      w = mean(group1), alpha1 = comp1$alpha, beta1 = comp1$beta,
      alpha2 = comp2$alpha, beta2 = comp2$beta
    ))
  }
  if (length(candidates) == 0L) {
    component <- moment_match(s)
    candidates[[1L]] <- spherical_time_temporal_canonicalize_beta(list(
      w = 0.5, alpha1 = component$alpha, beta1 = component$beta,
      alpha2 = component$alpha, beta2 = component$beta
    ))
  }
  candidates
}
spherical_time_temporal_unpack_beta <- function(par) {
  values <- rotational_unpack_weight_shapes(par, stm_shape_lower)
  spherical_time_temporal_canonicalize_beta(setNames(
    as.list(values), c("w", "alpha1", "beta1", "alpha2", "beta2")))
}
# Starting gamma: medians of |x3| early and late in time on each hemisphere,
# averaged over the hemispheres
spherical_time_spatial_initial_gamma <- function(x, u) {
  z <- pmin(pmax(as.numeric(x[, 3L]), -1), 1)
  early <- u <= quantile(u, probs = 1 / 3, names = FALSE)
  late <- u >= quantile(u, probs = 2 / 3, names = FALSE)
  path_start <- function(values, index_early, index_late) {
    start <- median(values[index_early])
    end <- median(values[index_late])
    if (!is.finite(start)) start <- median(values)
    if (!is.finite(end)) end <- median(values) * 0.8
    start <- min(max(start, 0.08), 0.85)
    c(a = start, b = min(max(end, s2_nu_eps * 2), start - 0.01) - start)
  }

  north <- path_start(z[z >= 0], early[z >= 0], late[z >= 0])
  south <- path_start(-z[z < 0], early[z < 0], late[z < 0])
  fitted_mean <- ifelse(z >= 0, north[["a"]] + north[["b"]] * u,
                        -(south[["a"]] + south[["b"]] * u))
  variance <- var(z - fitted_mean)
  kappa <- min(max(1 / (2 * max(variance, 0.01)), 1), 200)

  list(a = mean(c(north[["a"]], south[["a"]])),
       b = mean(c(north[["b"]], south[["b"]])),
       kappa = kappa)
}
spherical_time_spatial_unpack_par <- function(par) {
  # BFGS can evaluate very large finite values, for which plogis rounds to 0
  # or 1.
  prob <- rotational_bounded_weight(par[1:2], sqrt(.Machine$double.eps))
  start <- s2_nu_eps + (1 - s2_nu_eps - s2_nu_eps) * prob[[1L]]
  end <- s2_nu_eps + (start - s2_nu_eps) * prob[[2L]]
  list(
    a = start,
    b = end - start,
    kappa = min(max(softplus(par[[3L]]), s2_kappa_min), s2_kappa_max)
  )
}
# Log terms of the north and south components of the axial coordinate z of x
# given the times u, with their weights 1/2
spherical_time_spatial_log_components <- function(x, u, gamma) {
  nu <- spherical_time_spatial_nu(u, gamma)
  z <- pmin(pmax(x[, 3L], -1), 1)
  list(z = z, nu = nu,
       north = log(0.5) + small_circle_log_axial_density(z, gamma$kappa, nu),
       south = log(0.5) + small_circle_log_axial_density(-z, gamma$kappa, nu))
}
spherical_time_spatial_log_density <- function(x, u, gamma) {
  log_terms <- spherical_time_spatial_log_components(x, u, gamma)
  -log(2 * pi) + rotational_logsumexp2(log_terms$north, log_terms$south)
}
