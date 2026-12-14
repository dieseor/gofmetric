# Lower end of the range of rho: -1 for even k and 0 for odd k
cardioid_rho_lower <- function(k) if (k %% 2L == 0L) -1 else 0
# Check a user-supplied cardioid parameter and return it as list(mu, rho, k)
normalize_cardioid_theta <- function(theta, k) {
  if (!is.list(theta)) {
    stop("Cardioid theta must be a list containing mu and rho.")
  }

  if (!is.null(theta[["k"]]) && !isTRUE(theta[["k"]] == k)) {
    stop("theta$k is inconsistent with the cardioid argument k.",
         call. = FALSE)
  }
  rho_lower <- cardioid_rho_lower(k)
  rho <- as.numeric(theta[["rho"]])
  if (length(rho) != 1L || !is.finite(rho) || rho < rho_lower || rho > 1) {
    stop(sprintf("Cardioid theta requires rho in [%g, 1] for k = %d.",
                 rho_lower, as.integer(k)))
  }
  mu <- normalize_unit_vector(theta[["mu"]], arg_name = "mu", min_length = 2L)
  if (length(mu) != 3L) {
    stop("Cardioid theta has incompatible ambient dimension.")
  }

  list(
    mu = mu,
    rho = rho,
    k = k
  )
}
# Fit the cardioid model by weighted maximum likelihood
cardioid_mle_weighted <- function(X, k, weights = NULL, control = list()) {
  p <- 3L
  # L-BFGS-B can step past a bound by rounding
  clamp_rho <- function(rho) min(max(rho, cardioid_rho_lower(k)), 1)
  scaled_weights <- if (is.null(weights)) {
    rep.int(1, nrow(X))
  } else {
    as.numeric(weights) / mean(as.numeric(weights))
  }

  # Starting values: control$theta_start if given; otherwise the moment
  # estimator for k = 2 and the mean resultant for other k
  if (is.null(control$theta_start) && k != 2L) {
    resultant <- if (is.null(weights)) {
      colMeans(X)
    } else {
      colSums(X * normalize_probability_weights(weights))
    }
    resultant_norm <- sqrt(sum(resultant^2))
    zero <- resultant_norm <= 1e-12
    mu0 <- if (zero) replace(numeric(p), 1L, 1) else resultant / resultant_norm
    rho0 <- if (zero) 0 else resultant_norm
  } else {
    start <- if (!is.null(control$theta_start)) {
      normalize_cardioid_theta(control$theta_start, k)
    } else {
      # mu is the eigenvector of the second moment whose eigenvalue stands out
      # most from the mean of the others
      eig <- eigen(crossprod(X, X * (scaled_weights / sum(scaled_weights))),
                   symmetric = TRUE)
      values <- eig$values
      index <- if (abs(values[[1L]] - mean(values[-1L])) >=
                     abs(values[[p]] - mean(values[-p]))) 1L else p
      list(mu = eig$vectors[, index],
           rho = (p + 2) / 2 * (p * values[[index]] - 1))
    }
    mu0 <- start$mu / sqrt(sum(start$mu^2))
    rho0 <- start$rho
  }

  objective <- penalized(function(par) {
    mu_norm <- sqrt(sum(par[-1L]^2))
    if (!is.finite(mu_norm) || mu_norm <= 0) {
      return(Inf)
    }
    -sum(scaled_weights * cardioid_log_density(X, par[-1L] / mu_norm,
                                               clamp_rho(par[[1L]]), k))
  })

  opt <- optim(
    par = c(clamp_rho(rho0), mu0),
    fn = objective,
    method = "L-BFGS-B",
    lower = c(cardioid_rho_lower(k), rep(-Inf, p)),
    upper = c(1, rep(Inf, p)),
    control = control[["optim"]] %||% list()
  )
  warn_bootstrap_optim(opt, if (is.null(weights)) "Observed cardioid fit")
  list(
    mu = opt$par[-1L] / sqrt(sum(opt$par[-1L]^2)),
    rho = clamp_rho(opt$par[[1L]]),
    k = as.integer(k),
    convergence = opt$convergence
  )
}
# Return the specified cardioid parameter (simple null) or fit the model
# (composite null)
fit_cardioid_theta <- function(
  data,
  k,
  weights = NULL,
  null,
  control = list()
) {
  if (null$type == "simple") {
    return(normalize_cardioid_theta(null$theta, k))
  }

  cardioid_mle_weighted(data, k, weights, control)
}
# Build the model spec of the cardioid model of order k on S^2
make_cardioid_spec <- function(k, distance_type) {
  check_integer_argument(k, "k")
  k <- as.integer(k)

  make_rotational_spec(
    sprintf("cardioid_k%d", k), distance_type,
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_cardioid_theta(data, k, weights, null, control)
    },
    # Probability that the projection omega'X exceeds each threshold
    profile_rows = function(x, r, theta) {
      1 - p_proj_car_gamma(x, theta$rho, theta$k, r)
    },
    # With rho = 0 the model is uniform and mu is not identifiable
    fast_multiplier_fallback = function(theta_hat) {
      if (abs(theta_hat$rho) <= 1e-8) "cardioid_rho_zero_nonidentification"
    },
    # Scores in the tangent coordinates of mu and in rho
    fast_multiplier_prepare = function(data, theta_hat, control) {
      k <- theta_hat$k
      # Scores and draws use rho in the interior of its range
      lower <- cardioid_rho_lower(k)
      rho <- min(max(theta_hat$rho, lower + if (lower < 0) 1e-10 else 0),
                 1 - 1e-10)
      prep_rotational_fast(data, theta_hat, control, function(z) {
        angle <- acos(z)
        # On S^2, q_k = P_k = C_k^{1/2} and P_k' = C_{k-1}^{3/2}
        qk <- Gegen_polyn(theta = angle, k = k, p = 3)
        qk_prime <- Gegen_polyn(theta = angle, k = k - 1L, p = 5)
        denom <- 1 + rho * qk
        cbind(rho * qk_prime / denom, qk / denom)
      }, function(n) sample_cardioid(n, theta_hat$mu, rho, k))
    }
  )
}

# Cardioid routines by Eduardo García-Portugués, adapted with permission.

# Log-density of the cardioid model at the rows of x
cardioid_log_density <- function(x, mu, rho, k) {
  p <- 3L
  C1 <- Gegen_polyn(theta = 0, k = k, p = p)
  angles <- acos(pmin(pmax(x %*% mu, -1), 1))
  log1p(rho * Gegen_polyn(theta = angles, k = k, p = p) / C1) -
    rotasym::w_p(p = p, log = TRUE)
}
# Sample n points from the cardioid model on S^2
sample_cardioid <- function(n, mu, rho, k) {

  p <- 3L
  if (k %% 2 == 1 || (k == 2 && rho > 0)) {

    r_V <- if (k %% 2 == 1) {
      function(n) {

        # Draw from the symmetric base density
        r <- abs(2 * rbeta(n, 1, 1) - 1)

        # Sign-selection probability
        q  <- Gegen_polyn(theta = acos(r), k = k, p = p) /
          Gegen_polyn(theta = 0, k = k, p = p)
        p_plus <- pmin(pmax((1 + rho * q) / 2, 0), 1)
        ifelse(runif(n) <= p_plus, 1, -1) * r

      }
    } else {
      # k = 2 and rho > 0: invert the cubic CDF of the projection by Cardano's
      # formula
      function(n) {

        u <- runif(n)
        q3 <- 2 * (1 - 2 * u) / rho
        p3 <- (2 - rho) / rho
        delta <- (q3 / 2)^2 + (p3 / 3)^3
        sqrt_1 <- -q3 / 2 + sqrt(delta)
        sqrt_2 <- -q3 / 2 - sqrt(delta)
        sign(sqrt_1) * abs(sqrt_1)^(1 / 3) + sign(sqrt_2) * abs(sqrt_2)^(1 / 3)

      }
    }
    return(rotasym::r_tang_norm(
      n = n, theta = mu, r_V = r_V,
      r_U = function(n) rotasym::r_unif_sphere(n = n, p = p - 1)
    ))

  }

  # Otherwise, rejection sampling from the uniform distribution, with bound
  # M = 1 + |rho| on the density ratio
  M <- 1 + abs(rho)
  n_try <- ceiling(1.25 * M * n + 10)
  X <- rotasym::r_unif_sphere(n = n_try, p = p)
  U <- runif(n_try)
  C1 <- Gegen_polyn(theta = 0, k = k, p = p)
  dens <- 1 + rho * Gegen_polyn(theta = acos(pmin(pmax(X %*% mu, -1), 1)),
                                     k = k, p = p) / C1
  samp <- X[U <= dens / M, , drop = FALSE]
  samp <- samp[seq_len(min(n, nrow(samp))), , drop = FALSE]
  if (nrow(samp) < n) {
    samp <- rbind(samp, sample_cardioid(n = n - nrow(samp), mu = mu, rho = rho,
                                         k = k))
  }
  samp

}

# Gegenbauer polynomial of order k at cos(theta), lambda = (p - 2) / 2.
Gegen_polyn <- function(theta, k, p) {
  stopifnot(length(p) == 1L, is.finite(p), p >= 3,
            length(k) == 1L, is.finite(k), k >= 0,
            k == as.integer(k), length(theta) > 0L,
            all(is.finite(theta)), all(0 <= theta & theta <= pi))
  cpp_gegen_polyn(as.numeric(theta), as.integer(k), p)
}

# CDF at x of the projection omega'X under the cardioid model, for a center
# omega with omega'mu = gamma_mu
p_proj_car_gamma <- function(x, rho, k, gamma_mu) {
  p <- 3L
  gamma_mu <- max(min(gamma_mu, 1), -1)
  C1 <- Gegen_polyn(theta = 0, k = k, p = p)
  # The projection of the uniform law is 2 Beta(a, a) - 1, a = (p - 1) / 2
  cdf_1 <- pbeta((x + 1) / 2, (p - 1) / 2, (p - 1) / 2)
  lambda_k <- rho * rotasym::w_p(p = p - 1) / rotasym::w_p(p = p) *
    Gegen_polyn(theta = acos(gamma_mu), k = k, p = p) / C1^2
  G_k <- (p - 2) / (k * (k + p - 2)) *
    Gegen_polyn(theta = acos(x), k = k - 1, p = p + 2) *
    (1 - x^2)^((p - 1) / 2)
  pmax(pmin(cdf_1 - lambda_k * G_k, 1), 0)

}
