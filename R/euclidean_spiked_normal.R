normalize_restricted_spiked_normal_theta <- function(theta, ambient_dim = NULL) {
  if (!is.list(theta)) {
    stop("Restricted-spiked normal theta must be a list containing theta ",
         "and lambda.")
  }
  theta_vector <- as.numeric(theta$theta)
  lambda <- as.numeric(theta$lambda)
  allow_boundary_lambda_zero <- isTRUE(theta$allow_boundary_lambda_zero)
  if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0 ||
      (lambda == 0 && !allow_boundary_lambda_zero)) {
    stop("Restricted-spiked normal lambda must be a strictly positive ",
         "finite scalar.")
  }
  radius <- sqrt(sum(theta_vector^2))
  if (!is.finite(radius) || radius == 0) {
    stop("Restricted-spiked normal theta must be a finite non-zero vector.")
  }
  u <- theta_vector / radius
  # N(theta, I + lambda u u') is a multivariate normal
  base <- normalize_mvnormal_theta(
    list(mu = theta_vector, Sigma = diag(length(u)) + lambda * tcrossprod(u)),
    ambient_dim, "Restricted-spiked normal")
  c(list(theta = theta_vector, mu = base$mu, lambda = lambda,
         allow_boundary_lambda_zero = allow_boundary_lambda_zero, u = u,
         radius = radius), base[-1L])
}
# The model as a Gaussian restricted to (theta, lambda), with
# d u / d theta_j = (e_j - u_j u) / radius
restricted_spiked_normal_gaussian <- function(theta) {
  u <- theta$u
  d <- length(u)
  dSigma <- lapply(seq_len(d), function(j) {
    du <- (diag(d)[, j] - u[[j]] * u) / theta$radius
    theta$lambda * (tcrossprod(du, u) + tcrossprod(u, du))
  })
  c(theta, list(M = cbind(diag(d), lambda = 0),
                dSigma = c(dSigma, list(tcrossprod(u)))))
}
restricted_spiked_normal_profile_at_tau <- function(tau, xbar, S) {
  c_tau <- -expm1(-tau)
  eig <- eigen(tcrossprod(xbar) + c_tau * S, symmetric = TRUE)
  u <- eig$vectors[, 1L]
  projection <- drop(crossprod(u, xbar))
  list(
    lambda = expm1(tau),
    value = eig$values[[1L]] - tau,
    u = if (projection < 0) -u else u,
    r = abs(projection)
  )
}
restricted_spiked_normal_profile_upper_tau <- function(xbar, S) {
  q0 <- sum(xbar^2)
  C <- eigen(tcrossprod(xbar) + S, symmetric = TRUE,
             only.values = TRUE)$values[[1L]]
  # Q(tau) <= C - tau while Q(0) = q0.  The displayed upper endpoint
  # therefore puts the entire remaining tail at least five log-likelihood
  # units below the boundary candidate.
  tau_upper <- max(1, C - q0 + 5)
  if (!is.finite(tau_upper) || tau_upper >= log(.Machine$double.xmax)) {
    stop("The restricted-spiked profile requires a lambda beyond ",
         "floating-point range.")
  }
  tau_upper
}
restricted_spiked_normal_profile_maximize <- function(
  xbar,
  S,
  grid_size = 401L
) {
  tau_upper <- restricted_spiked_normal_profile_upper_tau(xbar, S)
  # A linear scan resolves interior maxima, while the quadratic scan also
  # diagnoses a profile maximum at the excluded boundary lambda = 0.  This is
  # necessary because a narrow positive-lambda maximum can lie before the
  # first point of a purely linear grid.
  grid_fraction <- seq(0, 1, length.out = grid_size)
  tau_grid <- sort(c(
    tau_upper * grid_fraction,
    tau_upper * grid_fraction^2
  ))
  tau_grid <- tau_grid[c(
    TRUE,
    diff(tau_grid) > sqrt(.Machine$double.eps) * max(1, tau_upper)
  )]
  n_grid <- length(tau_grid)
  profile_grid <- lapply(tau_grid, restricted_spiked_normal_profile_at_tau, xbar = xbar, S = S)
  values <- vapply(profile_grid, `[[`, numeric(1L), "value")
  candidate_idx <- unique(c(
    1L,
    n_grid,
    which(values[2:(n_grid - 1L)] >= values[1:(n_grid - 2L)] &
            values[2:(n_grid - 1L)] >= values[3:n_grid]) + 1L
  ))
  refined <- lapply(candidate_idx, function(index) {
    if (index %in% c(1L, n_grid)) return(profile_grid[[index]])
    optimum <- optimize(
      f = function(tau) -restricted_spiked_normal_profile_at_tau(tau, xbar, S)$value,
      interval = c(tau_grid[[index - 1L]], tau_grid[[index + 1L]]),
      tol = sqrt(.Machine$double.eps)
    )
    restricted_spiked_normal_profile_at_tau(optimum$minimum, xbar, S)
  })
  all_candidates <- c(profile_grid[candidate_idx], refined)
  candidate_values <- vapply(all_candidates, `[[`, numeric(1L), "value")
  all_candidates[[which.max(candidate_values)]]
}
fit_restricted_spiked_normal_theta <- function(data, weights = NULL, null, control = list()) {
  x <- data
  if (null$type == "simple") {
    return(normalize_restricted_spiked_normal_theta(
      null$theta,
      ambient_dim = ncol(x)
    ))
  }
  prob_weights <- probability_weights(weights, nrow(x))
  xbar <- colSums(x * prob_weights)
  S <- mvnormal_weighted_covariance(x, prob_weights, xbar)
  best <- restricted_spiked_normal_profile_maximize(xbar = xbar, S = S)
  # Floating-point threshold; a fitted radius below it stops the fit.
  radius_tolerance <- sqrt(.Machine$double.eps) *
    max(1, sqrt(mean(rowSums(x^2))))
  if (!is.finite(best$r) || best$r <= radius_tolerance) {
    stop(sprintf(
      paste0(
        "Restricted-spiked normal MLE stopped: the profiled radius r = u^T xbar ",
        "is numerically too close to zero (r = %.6e; tolerance = %.6e)."
      ),
      best$r, radius_tolerance
    ))
  }
  # Only bootstrap refits pass weights: a finite-sample weighted MLE may attain
  # its supremum at the excluded boundary lambda = 0, which is allowed there.
  allow_boundary_lambda_zero <- !is.null(weights)
  if (best$lambda == 0 && !allow_boundary_lambda_zero) {
    stop(sprintf(
      paste0(
        "Restricted-spiked normal MLE stopped: the profiled lambda is numerically ",
        "at the excluded boundary lambda = 0 (lambda = %.6e)."
      ),
      best$lambda
    ))
  }
  theta_hat <- best$r * best$u
  normalize_restricted_spiked_normal_theta(
    list(
      theta = theta_hat,
      lambda = best$lambda,
      allow_boundary_lambda_zero =
        allow_boundary_lambda_zero && best$lambda == 0
    ),
    ambient_dim = ncol(x)
  )
}
make_restricted_spiked_normal_spec <- function() {
  # A multivariate normal with its own fit, score and Fisher information. The
  # fast correction y - psi I^{-1} dotF with the positive information I is
  # the paper's y + dotF^T V^{-1} psi, since V = -I.
  modifyList(make_mvnormal_spec(), list(
    name = "restricted_spiked_normal_euclidean",
    fit_theta = fit_restricted_spiked_normal_theta,
    fast_multiplier_prepare = function(data, theta_hat, control) {
      prep_restricted_gaussian_fast(
        data, restricted_spiked_normal_gaussian(theta_hat), control,
        "restricted_spiked_analytic_fisher", mc_size = 1000L)
    }
  ))
}
