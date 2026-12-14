# Scores of (kappa, nu) for one small-circle component at the axial
# coordinates s
small_circle_component_scores <- function(s, kappa, nu) {
  root_kappa <- sqrt(as.numeric(kappa))
  # Normalizing constant int_{-1}^1 exp(-kappa (z - nu)^2) dz
  c_value <- (sqrt(pi) / (2 * root_kappa)) * (
    small_circle_erf(root_kappa * (1 - nu)) +
      small_circle_erf(root_kappa * (1 + nu))
  )
  exp_minus <- exp(-kappa * (1 - nu)^2)
  exp_plus <- exp(-kappa * (1 + nu)^2)
  cbind(1 / (2 * kappa) - ((1 - nu) * exp_minus + (1 + nu) * exp_plus) /
          (2 * kappa * c_value) - (s - nu)^2,
        (exp_minus - exp_plus) / c_value + 2 * kappa * (s - nu))
}
# Validate a user-supplied parameter (null$theta or a starting value)
normalize_small_circle_theta <- function(theta) {
  if (!is.list(theta)) {
    stop("Small Circle theta must be a list containing mu, kappa and nu.")
  }

  mu <- normalize_unit_vector(theta[["mu"]], arg_name = "mu", min_length = 3L)
  if (length(mu) != 3L) {
    stop("The Small Circle implementation currently supports only S^2, i.e. ",
         "mu of length 3.")
  }
  kappa <- as.numeric(theta[["kappa"]])
  if (length(kappa) != 1L || !is.finite(kappa) || kappa < 0) {
    stop("kappa must be a finite scalar in [0, Inf).")
  }
  canonical <- small_circle_canonicalize_theta(mu, theta[["nu"]])

  list(
    mu = canonical$mu,
    kappa = kappa,
    nu = canonical$nu,
    ambient_dim = 3L
  )
}
# Return the specified small-circle parameter (simple null) or fit it by
# weighted maximum likelihood
fit_small_circle_theta <- function(
  data,
  weights = NULL,
  null,
  control = list()
) {
  if (null$type == "simple") {
    return(normalize_small_circle_theta(null$theta))
  }

  fit <- small_circle_mle_weighted(
    x = data,
    weights = weights,
    control = control
  )

  warn_bootstrap_optim(fit$opt,
                       if (is.null(weights)) "Observed small-circle fit")
  list(mu = fit$mu, kappa = fit$kappa, nu = fit$nu, ambient_dim = 3L)
}
# Build the model spec of the small-circle model on S^2
make_small_circle_spec <- function(distance_type) {
  make_rotational_spec(
    "small_circle", distance_type, fit_small_circle_theta,
    coefficients = function(theta, control) {
      small_circle_legendre_coefs(theta$kappa, theta$nu, control)
    },
    # Probability that the projection omega'X exceeds each threshold
    profile_rows = function(x, r, theta) {
      1 - cpp_legendre_projection_cdf(x, r, theta$coefficients)
    },
    # Scores in the tangent coordinates of mu and in (kappa, nu)
    fast_multiplier_prepare = function(data, theta_hat, control) {
      kappa <- theta_hat$kappa
      nu <- theta_hat$nu
      prep_rotational_fast(data, theta_hat, control, function(z) {
        cbind(-2 * kappa * (z - nu),
              small_circle_component_scores(z, kappa, nu))
      }, function(n) sample_small_circle(n, theta_hat$mu, kappa, nu))
    }
  )
}

# Make the sign canonical: nu >= 0, flipping mu if needed
small_circle_canonicalize_theta <- function(mu, nu) {
  mu <- normalize_unit_vector(mu, arg_name = "mu", min_length = 3L)
  nu <- as.numeric(nu)
  if (length(nu) != 1L || !is.finite(nu) || abs(nu) >= 1) {
    stop("nu must be a finite scalar in (-1, 1).")
  }

  if (nu < 0) {
    mu <- -mu
    nu <- -nu
  }
  if (abs(nu) <= 1e-12) {
    nu <- 0
  }

  list(mu = mu, nu = nu)
}
# Error function
small_circle_erf <- function(x) {
  2 * pnorm(sqrt(2) * as.numeric(x)) - 1
}
# Log normalizing constant of the small-circle density; kappa is a scalar and
# nu may be a vector
small_circle_log_normalizing_constant <- function(kappa, nu) {
  if (kappa <= 0) {
    return(rep(0, length(nu)))
  }

  root_kappa <- sqrt(kappa)
  erf_sum <- small_circle_erf(root_kappa * (1 - nu)) +
    small_circle_erf(root_kappa * (1 + nu))
  log(sqrt(pi) / (4 * root_kappa)) + log(erf_sum)
}
# Log-density of the axial coordinate z = mu'x of SC(mu, kappa, nu)
small_circle_log_axial_density <- function(z, kappa, nu) {
  -log(2) - small_circle_log_normalizing_constant(kappa = kappa, nu = nu) -
    kappa * (z - nu)^2
}
# Generate the axial coordinates of SC(mu, kappa, nu) from the uniforms u by
# inversion: a normal truncated to [-1, 1]
small_circle_axial_quantile <- function(u, kappa, nu) {
  sigma <- 1 / sqrt(2 * kappa)
  lower_prob <- pnorm((-1 - nu) / sigma)
  upper_prob <- pnorm((1 - nu) / sigma)
  z <- nu + sigma * qnorm(lower_prob + u * (upper_prob - lower_prob))
  pmin(pmax(z, -1), 1)
}
# Sample n points from the small-circle model SC(mu, kappa, nu)
sample_small_circle <- function(n, mu, kappa, nu) {
  n <- as.integer(n)
  mu <- mu / sqrt(sum(mu^2))
  if (kappa <= 0) {
    return(sample_uniform_s2(n))
  }

  z <- small_circle_axial_quantile(runif(n), kappa, nu)
  rotational_s2_points(z, runif(n, min = 0, max = 2 * pi), mu)
}
# Fit the small-circle model by weighted maximum likelihood
small_circle_mle_weighted <- function(
  x,
  weights = NULL,
  control = list()
) {
  prob_weights <- probability_weights(weights, nrow(x))

  start <- if (is.null(control$theta_start)) {
    # mu is the eigenvector of the smallest eigenvalue of the weighted
    # covariance, nu the mean along it and kappa from that eigenvalue
    xbar <- colSums(x * prob_weights)
    eig <- eigen(crossprod(sweep(x, 1, sqrt(prob_weights), "*")) -
                   tcrossprod(xbar), symmetric = TRUE)
    mu0 <- eig$vectors[, which.min(eig$values)]
    c(small_circle_canonicalize_theta(mu0, sum(mu0 * xbar)),
      list(kappa = 1 / (2 * max(min(eig$values), .Machine$double.eps))))
  } else {
    normalize_small_circle_theta(control$theta_start)
  }
  nu0 <- min(max(start$nu, s2_nu_eps), 1 - s2_nu_eps)
  kappa0 <- min(max(start$kappa, s2_kappa_min), s2_kappa_max)

  # kappa = softplus(par[1]), nu = logistic(par[2]) * (1 - nu_eps) and mu the
  # direction of par[3:5]
  unpack <- function(par) {
    list(kappa = min(max(softplus(par[[1L]]), s2_kappa_min), s2_kappa_max),
         nu = (1 - s2_nu_eps) * plogis(par[[2L]]),
         mu = par[3:5] / sqrt(sum(par[3:5]^2)))
  }
  objective <- penalized(function(par) {
    theta <- unpack(par)
    # Normalize mu once more: the optimizer path depends on its last bits
    mu <- theta$mu / sqrt(sum(theta$mu^2))
    theta$kappa * sum(prob_weights * (as.numeric(x %*% mu) - theta$nu)^2) +
      small_circle_log_normalizing_constant(theta$kappa, theta$nu)
  })

  opt <- optim(
    par = c(inverse_softplus(kappa0),
            qlogis(min(max(nu0, 1e-8), 1 - s2_nu_eps - 1e-8) / (1 - s2_nu_eps)),
            start$mu),
    fn = objective,
    method = "BFGS",
    control = control[["optim"]] %||% list(maxit = 500L, reltol = 1e-10)
  )
  theta <- unpack(opt$par)
  canonical <- small_circle_canonicalize_theta(theta$mu, theta$nu)

  list(
    mu = canonical$mu,
    kappa = theta$kappa,
    nu = canonical$nu,
    opt = opt
  )
}

# Legendre coefficients of the density of mu'X, truncated at degree
# control$profile_l_max and computed with a control$profile_quad_n-point rule
small_circle_legendre_coefs <- function(kappa, nu, control) {
  l_max <- as.integer(control$profile_l_max %||% 200L)
  if (kappa == 0) return(c(1, numeric(l_max)))
  log_norm <- small_circle_log_normalizing_constant(kappa, nu)
  coeffs <- as.numeric(legendre_coefficients(
    function(z) exp(-kappa * (z - nu)^2 - log_norm),
    l_max,
    as.integer(control$profile_quad_n %||% 400L)
  ))
  a0_error <- abs(coeffs[[1L]] - 1)
  if (a0_error > 1e-10) {
    stop(sprintf(
      "Small Circle Legendre coefficient check failed: |a0 - 1| = %.3e.",
      a0_error))
  }
  coeffs[[1L]] <- 1
  coeffs
}
