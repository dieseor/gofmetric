
# Cardioid routines by Eduardo García-Portugués, adapted with permission.
# Retained only where used by the distance-profile GOF implementation.

d_sph_car <- function(x, mu, rho, k, log = FALSE) {

  # Checks
  p <- length(mu)
  stopifnot(length(mu) == ncol(rbind(x)))
  stopifnot(-1 <= rho && rho <= 1)
  stopifnot(k >= 1)

  C1 <- drop(Gegen_polyn(theta = 0, k = k, p = p))
  log_dens <-
    log1p(rho * Gegen_polyn(theta = acos(x %*% mu), k = k, p = p) / C1) -
    rotasym::w_p(p = p, log = TRUE)
  if (log) {

    return(log_dens)

  } else {

    return(exp(log_dens))

  }

}


r_sph_car <- function(n, mu, rho, k, odd_trick = TRUE, cubic = TRUE) {

  p <- length(mu)
  if (odd_trick && k %% 2 == 1) {

    r_U <- function(n) rotasym::r_unif_sphere(n = n, p = p - 1)
    r_V <- function(n) {

      # Draw from the symmetric base density
      x <- r_proj_unif(n = n, p = p)
      r <- abs(x)

      # Sign-selection probability
      q  <- drop(Gegen_polyn(theta = acos(r), k = k, p = p)) /
        drop(Gegen_polyn(theta = 0, k = k, p = p))
      p_plus <- (1 + rho * q) / 2
      p_plus <- pmin(pmax(p_plus, 0), 1)
      s <- ifelse(runif(n) <= p_plus, 1, -1)
      return(s * r)

    }
    samp <- rotasym::r_tang_norm(n = n, theta = mu, r_U = r_U, r_V = r_V)

  } else if (cubic && p == 3 && k == 2 && rho > 0) {

    r_U <- function(n) rotasym::r_unif_sphere(n = n, p = p - 1)
    r_V <- function(n) {

      u <- runif(n)
      q3 <- 2 * (1 - 2 * u) / rho
      p3 <- (2 - rho) / rho
      delta <- (q3 / 2)^2 + (p3 / 3)^3
      sqrt_1 <- -q3 / 2 + sqrt(delta)
      sqrt_2 <- -q3 / 2 - sqrt(delta)
      return(sign(sqrt_1) * abs(sqrt_1)^(1 / 3) +
               sign(sqrt_2) * abs(sqrt_2)^(1 / 3))

    }
    samp <- rotasym::r_tang_norm(n = n, theta = mu, r_U = r_U, r_V = r_V)

  } else {

    M <- 1 + abs(rho)
    X <- rotasym::r_unif_sphere(n = ceiling(1.25 * M * n + 10), p = p)
    U <- runif(ceiling(1.25 * M * n + 10))
    C1 <- drop(Gegen_polyn(theta = 0, k = k, p = p))
    dens <-
      (1 + rho * drop(Gegen_polyn(theta = acos(X %*% mu), k = k, p = p)) / C1)
    accept <- U <= dens / M
    samp <- X[accept, , drop = FALSE]
    samp <- samp[seq_len(min(n, nrow(samp))), , drop = FALSE]
    if (nrow(samp) < n) {

      message(paste("Rejection sampling: only",
                    nrow(samp), "samples generated out of", n,
                    "required. Generating extra samples."))
      samp_extra <- r_sph_car(n = n - nrow(samp), mu = mu, rho = rho,
                              k = k, odd_trick = odd_trick, cubic = cubic)
      samp <- rbind(samp, samp_extra)

    }

  }
  return(samp)

}


p_proj_car_gamma <- function(x, rho, k, p, mu, gamma) {

  # Checks
  stopifnot(-1 <= rho && rho <= 1)
  stopifnot(k >= 1)
  stopifnot(p >= 2)
  stopifnot(length(mu) == length(gamma))

  gamma_mu <- max(min(sum(gamma * mu), 1), -1)
  C1 <- drop(Gegen_polyn(theta = 0, k = k, p = p))
  cdf_1 <- drop(p_proj_unif(x = x, p = p))
  lambda_k <- rho * rotasym::w_p(p = p - 1) / rotasym::w_p(p = p) *
    drop(Gegen_polyn(theta = acos(gamma_mu), k = k, p = p)) / C1^2
  if (p == 2) {

    G_k <- sin(k * acos(x)) / k

  } else {

    G_k <- (p - 2) / (k * (k + p - 2)) *
      drop(Gegen_polyn(theta = acos(x), k = k - 1, p = p + 2)) *
      (1 - x^2)^((p - 1) / 2)

  }
  pmax(pmin(cdf_1 - lambda_k * G_k, 1), 0)

}


# These internal interfaces follow sphunif's cardioid helpers. Unlike
# sphunif::Gegen_polyn(), which uses GSL, the polynomial uses an independent
# standard three-term Gegenbauer recurrence in src/gegenbauer.cpp.
Gegen_polyn <- function(theta, k, p) {
  stopifnot(length(p) == 1L, is.finite(p), p >= 2,
            length(k) > 0L, all(is.finite(k)), all(k >= 0),
            all(k == as.integer(k)), length(theta) > 0L,
            all(is.finite(theta)), all(0 <= theta & theta <= pi))
  p <- as.integer(p)
  result <- cpp_gegen_polyn(as.numeric(theta), as.integer(k), p)
  if (!is.null(dim(theta))) {
    if (p == 2L) {
      theta_names <- dimnames(theta)
      if (is.null(theta_names)) theta_names <- rep(list(NULL), length(dim(theta)))
      output_names <- c(list(names(k)), theta_names)
      if (all(vapply(output_names, is.null, logical(1)))) output_names <- NULL
      return(array(result, dim = c(length(k), dim(theta)),
                   dimnames = output_names))
    }
    if (length(k) == 1L && is.matrix(theta)) {
      return(matrix(result, nrow(theta), ncol(theta), dimnames = dimnames(theta)))
    }
  }
  if (p == 2L && (!is.null(names(k)) || !is.null(names(theta)))) {
    dimnames(result) <- list(names(k), names(theta))
  }
  result
}


# The projection of uniform measure on S^(p-1) is 2 Beta(a, a) - 1,
# a = (p - 1) / 2. Keep sphunif's column-matrix CDF and vector draws.
p_proj_unif <- function(x, p) {
  if (length(p) != 1L || !is.finite(p) || p < 2) stop("p must be >= 2.")
  p <- as.integer(p)
  a <- (p - 1) / 2
  cdf <- stats::pbeta((as.numeric(x) + 1) / 2, a, a)
  if (p <= 5L) cdf[is.na(cdf)] <- 0 # sphunif's low-dimensional edge case
  matrix(cdf, ncol = 1L)
}


r_proj_unif <- function(n, p) {
  if (length(p) != 1L || !is.finite(p) || p < 2) stop("p must be >= 2.")
  # Affine transform of the symmetric beta law; seeded draws need not match
  # the previous magnitude-and-sign sampler.
  2 * stats::rbeta(n, (p - 1) / 2, (p - 1) / 2) - 1
}


cardioid_rho_bounds <- function(k) {
  k_numeric <- as.numeric(k)
  if (length(k_numeric) != 1L || !is.finite(k_numeric) ||
      k_numeric < 1 || k_numeric != floor(k_numeric)) {
    stop("`k` must be a positive integer.")
  }

  c(lower = if (as.integer(k_numeric) %% 2L == 0L) -1 else 0, upper = 1)
}


fast_multiplier_cardioid_legendre <- function(z, k) {
  z <- as.numeric(z)
  switch(
    as.character(as.integer(k)),
    `1` = z,
    `2` = (3 * z^2 - 1) / 2,
    `3` = (5 * z^3 - 3 * z) / 2,
    `4` = (35 * z^4 - 30 * z^2 + 3) / 8,
    stop("Fast cardioid support currently covers only k = 1, 2, 3, 4.")
  )
}


fast_multiplier_cardioid_legendre_prime <- function(z, k) {
  z <- as.numeric(z)
  switch(
    as.character(as.integer(k)),
    `1` = rep.int(1, length(z)),
    `2` = 3 * z,
    `3` = (15 * z^2 - 3) / 2,
    `4` = (35 * z^3 - 15 * z) / 2,
    stop("Fast cardioid support currently covers only k = 1, 2, 3, 4.")
  )
}


clip_cardioid_dot_products <- function(dot_products) {
  pmax(pmin(dot_products, 1), -1)
}


normalize_cardioid_data <- function(data, control = list()) {
  if (is.vector(data)) {
    data <- matrix(as.numeric(data), nrow = 1L)
  } else {
    data <- as.matrix(data)
  }

  if (nrow(data) == 0L || ncol(data) < 2L) {
    stop("Cardioid data must be a non-empty matrix with at least two columns.")
  }
  if (any(!is.finite(data))) {
    stop("Cardioid data must be finite.")
  }

  norms <- sqrt(rowSums(data^2))
  if (any(norms <= 0)) {
    stop("Cardioid data rows must have strictly positive norm.")
  }

  data / norms
}


normalize_cardioid_theta <- function(theta,
                                     k = NULL,
                                     ambient_dim = NULL) {
  if (!is.list(theta)) {
    stop("Cardioid theta must be a list containing `mu` and `rho`.")
  }

  if (!is.null(k) && !is.null(theta$k) && !isTRUE(theta$k == k)) {
    stop("`theta$k` is inconsistent with the cardioid argument `k`.", call. = FALSE)
  }
  theta_k <- k %||% theta$k

  if (is.null(theta_k)) {
    stop("Cardioid theta requires `k`.")
  }
  rho_bounds <- cardioid_rho_bounds(theta_k)

  rho <- as.numeric(theta$rho)
  mu <- as.numeric(theta$mu)
  if (length(rho) != 1L || !is.finite(rho) ||
      rho < rho_bounds[["lower"]] || rho > rho_bounds[["upper"]]) {
    stop(sprintf(
      "Cardioid theta requires `rho` in [%g, %g] for k = %d.",
      rho_bounds[["lower"]], rho_bounds[["upper"]], as.integer(theta_k)
    ))
  }
  if (length(mu) < 2L || any(!is.finite(mu))) {
    stop("Cardioid theta requires a finite vector `mu` of length at least 2.")
  }
  mu_norm <- sqrt(sum(mu^2))
  if (mu_norm <= 0) {
    stop("Cardioid theta requires `mu` with strictly positive norm.")
  }
  mu <- mu / mu_norm

  if (!is.null(ambient_dim) && length(mu) != ambient_dim) {
    stop("Cardioid theta has incompatible ambient dimension.")
  }

  list(
    mu = mu,
    rho = rho,
    k = theta_k,
    p = length(mu)
  )
}


weighted_cardioid_resultant <- function(X, weights = NULL) {
  if (is.null(weights)) {
    return(colMeans(X))
  }

  prob_weights <- normalize_probability_weights(weights, n_expected = nrow(X))
  colSums(X * prob_weights)
}


weighted_cardioid_k2_moment_start <- function(X, scaled_weights) {
  p <- ncol(X)
  probability_weights <- scaled_weights / sum(scaled_weights)
  second_moment <- crossprod(X, X * probability_weights)
  eig <- eigen(second_moment, symmetric = TRUE)
  first_contrast <- abs(eig$values[[1L]] - mean(eig$values[-1L]))
  last_index <- length(eig$values)
  last_contrast <- abs(eig$values[[last_index]] - mean(eig$values[-last_index]))
  selected_index <- if (first_contrast >= last_contrast) 1L else last_index

  list(
    mu = eig$vectors[, selected_index],
    rho = (p + 2) / 2 * (p * eig$values[[selected_index]] - 1)
  )
}


normalize_cardioid_mle_weights <- function(weights, n_expected) {
  if (is.null(weights)) {
    return(rep.int(1, n_expected))
  }

  weights <- as.numeric(weights)
  if (length(weights) != n_expected) {
    stop("`weights` has incompatible length.")
  }
  if (any(!is.finite(weights))) {
    stop("`weights` must be finite.")
  }
  if (any(weights < 0)) {
    stop("`weights` must be nonnegative.")
  }

  weight_mean <- mean(weights)
  if (weight_mean <= 0) {
    stop("`weights` must have strictly positive mean.")
  }

  weights / weight_mean
}


cardioid_distance_threshold <- function(t_values, distance_type = c("geodesic", "chordal")) {
  distance_type <- match.arg(distance_type)
  t_values <- as.numeric(t_values)

  if (identical(distance_type, "geodesic")) {
    return(cos(t_values))
  }

  1 - (t_values^2) / 2
}


theoretical_distance_profile_cardioid <- function(omega,
                                                  mu,
                                                  rho,
                                                  k,
                                                  t_values,
                                                  distance_type = c("geodesic", "chordal")) {
  distance_type <- match.arg(distance_type)
  omega <- normalize_cardioid_data(omega)
  theta <- normalize_cardioid_theta(
    list(mu = mu, rho = rho, k = k),
    ambient_dim = ncol(omega)
  )

  omega_vec <- as.numeric(omega[1L, , drop = TRUE])
  t_values <- as.numeric(t_values)
  output <- numeric(length(t_values))

  if (identical(distance_type, "geodesic")) {
    output[t_values <= 0] <- 0
    output[t_values >= pi] <- 1
    active <- which(t_values > 0 & t_values < pi)
  } else {
    output[t_values <= 0] <- 0
    output[t_values >= 2] <- 1
    active <- which(t_values > 0 & t_values < 2)
  }

  if (length(active) == 0L) {
    return(output)
  }

  thresholds <- cardioid_distance_threshold(t_values[active], distance_type = distance_type)
  thresholds <- clip_cardioid_dot_products(thresholds)

  output[active] <- 1 - p_proj_car_gamma(
    x = thresholds,
    rho = theta$rho,
    k = theta$k,
    p = theta$p,
    mu = theta$mu,
    gamma = omega_vec
  )

  output
}


mle_sph_car_weighted <- function(X,
                                 k,
                                 weights = NULL,
                                 mu0 = NULL,
                                 rho0 = NULL,
                                 theta_start = NULL,
                                 control = list()) {
  X <- normalize_cardioid_data(X, control)
  p <- ncol(X)
  n <- nrow(X)
  rho_bounds <- cardioid_rho_bounds(k)
  scaled_weights <- normalize_cardioid_mle_weights(weights, n_expected = n)

  if (!is.null(theta_start)) {
    theta_start <- normalize_cardioid_theta(theta_start, k = k, ambient_dim = p)
    if (is.null(mu0)) {
      mu0 <- theta_start$mu
    }
    if (is.null(rho0)) {
      rho0 <- theta_start$rho
    }
  }

  if (is.null(mu0) && is.null(rho0) && as.integer(k) == 2L) {
    moment_start <- weighted_cardioid_k2_moment_start(X, scaled_weights)
    mu0 <- moment_start$mu
    rho0 <- moment_start$rho
  }

  resultant <- weighted_cardioid_resultant(X, weights = weights)
  resultant_norm <- sqrt(sum(resultant^2))
  if (is.null(mu0)) {
    if (resultant_norm <= 1e-12) {
      mu0 <- rep(0, p)
      mu0[[1L]] <- 1
    } else {
      mu0 <- resultant / resultant_norm
    }
  } else {
    mu0 <- as.numeric(mu0)
    if (length(mu0) != p || any(!is.finite(mu0))) {
      stop("`mu0` has incompatible dimension or contains non-finite values.")
    }
    mu0_norm <- sqrt(sum(mu0^2))
    if (mu0_norm <= 0) {
      stop("`mu0` must have strictly positive norm.")
    }
    mu0 <- mu0 / mu0_norm
  }

  if (is.null(rho0)) {
    rho0 <- if (resultant_norm <= 1e-12) {
      0
    } else {
      min(max(resultant_norm, rho_bounds[["lower"]]), rho_bounds[["upper"]])
    }
  } else {
    rho0 <- as.numeric(rho0)
    if (length(rho0) != 1L || !is.finite(rho0)) {
      stop("`rho0` must be a finite scalar.")
    }
    rho0 <- min(max(rho0, rho_bounds[["lower"]]), rho_bounds[["upper"]])
  }

  objective <- function(par) {
    rho <- min(max(par[[1L]], rho_bounds[["lower"]]), rho_bounds[["upper"]])
    mu_raw <- par[-1L]
    mu_norm <- sqrt(sum(mu_raw^2))
    if (!is.finite(mu_norm) || mu_norm <= 0) {
      return(.Machine$double.xmax / 100)
    }

    mu <- mu_raw / mu_norm
    logdens <- d_sph_car(x = X, mu = mu, rho = rho, k = k, log = TRUE)
    if (any(!is.finite(logdens))) {
      return(.Machine$double.xmax / 100)
    }

    -sum(scaled_weights * logdens)
  }

  optim_control <- control$cardioid_optim_control %||% list()
  opt <- stats::optim(
    par = c(rho0, mu0),
    fn = objective,
    method = "L-BFGS-B",
    lower = c(rho_bounds[["lower"]], rep(-Inf, p)),
    upper = c(rho_bounds[["upper"]], rep(Inf, p)),
    control = optim_control
  )
  mu_hat <- opt$par[-1L]
  mu_hat <- mu_hat / sqrt(sum(mu_hat^2))
  rho_hat <- min(max(opt$par[[1L]], rho_bounds[["lower"]]), rho_bounds[["upper"]])

  list(
    mu = mu_hat,
    rho = rho_hat,
    k = as.integer(k),
    p = p,
    ll = -opt$value,
    opt = opt
  )
}


fit_cardioid_theta <- function(data,
                               k,
                               weights = NULL,
                               null,
                               unknown_param = "both",
                               control = list()) {
  X <- normalize_cardioid_data(data, control)

  if (!is.list(null) || is.null(null$type)) {
    stop("`null` must be a list containing at least the field `type`.")
  }

  if (identical(null$type, "simple")) {
    theta_simple <- normalize_cardioid_theta(null$theta, k = k, ambient_dim = ncol(X))
    return(c(theta_simple, list(weighted_mle = FALSE)))
  }

  if (!identical(null$type, "composite")) {
    stop("`null$type` must be either `simple` or `composite`.")
  }

  if (!identical(unknown_param, "both")) {
    stop("The cardioid adapter currently supports only `unknown_param = 'both'`.")
  }
  if (!is.null(null$fixed) && length(null$fixed) > 0L) {
    stop("The cardioid adapter does not currently support fixed sub-parameters.")
  }

  theta_start <- control$theta_start %||% null$theta_start %||% NULL
  fit <- mle_sph_car_weighted(
    X = X,
    k = k,
    weights = weights,
    theta_start = theta_start,
    control = control
  )

  c(fit, list(weighted_mle = TRUE))
}


prepare_cardioid_fast_multiplier <- function(spec,
                                             data,
                                             theta_hat,
                                             ks_prep = NULL,
                                             cvm_prep = NULL,
                                             control = list(),
                                             k) {
  x <- normalize_cardioid_data(data, control)
  theta_hat <- normalize_cardioid_theta(theta_hat, k = k, ambient_dim = ncol(x))
  rho_boundary_eps <- as.numeric(control$cardioid_fast_boundary_eps %||% 1e-8)
  if (abs(theta_hat$rho) <= rho_boundary_eps) {
    return(list(
      fallback_to_reestimated = TRUE,
      fallback_reason = "cardioid_rho_zero_nonidentification",
      derivative_method = NA_character_,
      derivative_mc_size = NA_integer_,
      derivative_mc_seed = NA_integer_
    ))
  }
  chart <- fast_multiplier_sphere_chart(theta_hat$mu)
  par0 <- c(0, 0, theta_hat$rho)
  rho_bounds <- cardioid_rho_bounds(k)
  rho_lower_interior <- rho_bounds[["lower"]] +
    if (rho_bounds[["lower"]] < 0) 1e-10 else 0
  rho_upper_interior <- rho_bounds[["upper"]] - 1e-10

  state_from_par <- function(par) {
    mapped <- fast_multiplier_sphere_chart_map(chart, par[1:2])
    normalize_cardioid_theta(
      list(
        mu = mapped$mu,
        rho = min(max(par[[3L]], rho_lower_interior), rho_upper_interior),
        k = k
      ),
      k = k,
      ambient_dim = ncol(x)
    )
  }

  score_matrix_fn <- function(sample, par) {
    theta_state <- state_from_par(par)
    sample <- normalize_cardioid_data(sample, control)
    jac_mu <- fast_multiplier_sphere_chart_jacobian(chart, par[1:2])
    z <- clip_cardioid_dot_products(as.numeric(sample %*% theta_state$mu))
    qk <- fast_multiplier_cardioid_legendre(z, k = k)
    qk_prime <- fast_multiplier_cardioid_legendre_prime(z, k = k)
    denom <- 1 + theta_state$rho * qk
    coeff_mu <- theta_state$rho * qk_prime / denom
    score_mu <- t(vapply(seq_len(nrow(sample)), function(i) {
      drop(t(jac_mu) %*% (coeff_mu[[i]] * sample[i, ]))
    }, numeric(2L)))
    cbind(score_mu, qk / denom)
  }

  sample_fn <- function(n_aux, par) {
    theta_state <- state_from_par(par)
    r_sph_car(
      n = n_aux,
      mu = theta_state$mu,
      rho = theta_state$rho,
      k = theta_state$k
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


make_cardioid_spec <- function(k,
                               distance_type = c("geodesic", "chordal"),
                               unknown_param = "both") {
  distance_type <- match.arg(distance_type)
  if (length(k) != 1L || !is.finite(k) || k < 1L || k != floor(k)) {
    stop("`k` must be a positive integer.")
  }
  k <- as.integer(k)

  new_model_spec(
    name = sprintf("cardioid_k%d_%s", k, distance_type),
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_cardioid_theta(
        data = data,
        k = k,
        weights = weights,
        null = null,
        unknown_param = unknown_param,
        control = control
      )
    },
    distance_matrix = function(data, omega, control = list()) {
      x <- normalize_cardioid_data(data, control)
      omega_matrix <- normalize_cardioid_data(omega, control)

      if (ncol(x) != ncol(omega_matrix)) {
        stop("`data` and `omega` have incompatible ambient dimensions.")
      }

      dot_products <- clip_cardioid_dot_products(x %*% t(omega_matrix))
      if (identical(distance_type, "chordal")) {
        sqrt(2 * (1 - dot_products))
      } else {
        acos(dot_products)
      }
    },
    profile_eval = function(omega, t, theta, control = list()) {
      theta <- normalize_cardioid_theta(theta, k = k)
      theoretical_distance_profile_cardioid(
        omega = omega,
        mu = theta$mu,
        rho = theta$rho,
        k = theta$k,
        t_values = as.numeric(t),
        distance_type = distance_type
      )
    },
    normalize_data = normalize_cardioid_data,
    n_obs = function(data, control = list()) {
      nrow(normalize_cardioid_data(data, control))
    },
    observation_at = function(data, idx, control = list()) {
      normalize_cardioid_data(data, control)[idx, , drop = TRUE]
    },
    extras = list(
      distance_type = distance_type,
      unknown_param = unknown_param,
      k = k,
      weighted_mle = TRUE,
      fast_multiplier_prepare = function(data,
                                         theta_hat,
                                         ks_prep = NULL,
                                         cvm_prep = NULL,
                                         control = list()) {
        prepare_cardioid_fast_multiplier(
          spec = make_cardioid_spec(
            k = k,
            distance_type = distance_type,
            unknown_param = unknown_param
          ),
          data = data,
          theta_hat = theta_hat,
          ks_prep = ks_prep,
          cvm_prep = cvm_prep,
          control = control,
          k = k
        )
      }
    )
  )
}
