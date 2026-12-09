restricted_spiked_normal_radius_tolerance <- function(x) {
  x <- as.matrix(x)
  # Floating-point threshold; a fitted radius below it stops the fit.
  sqrt(.Machine$double.eps) * max(1, sqrt(mean(rowSums(x^2))))
}
normalize_restricted_spiked_normal_theta <- function(theta, ambient_dim = NULL, control = list()) {
  if (!is.list(theta)) {
    stop("Restricted-spiked normal theta must be a list containing theta ",
         "and lambda.")
  }
  theta_vector <- as.numeric(theta$theta)
  lambda <- as.numeric(theta$lambda)
  allow_boundary_lambda_zero <- isTRUE(theta$allow_boundary_lambda_zero)
  if (!length(theta_vector) || any(!is.finite(theta_vector))) {
    stop("Restricted-spiked normal theta requires a finite non-empty theta ",
         "vector.")
  }
  ambient_dim <-
    as.integer(ambient_dim %||% theta$ambient_dim %||% length(theta_vector))
  if (length(ambient_dim) != 1L || !is.finite(ambient_dim) ||
      ambient_dim < 1L ||
      length(theta_vector) != ambient_dim) {
    stop("Restricted-spiked normal theta has incompatible ambient dimension.")
  }
  if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0 ||
      (lambda == 0 && !allow_boundary_lambda_zero)) {
    stop("Restricted-spiked normal lambda must be a strictly positive ",
         "finite scalar.")
  }
  radius <- sqrt(sum(theta_vector^2))
  if (!is.finite(radius) || radius == 0) {
    stop("Restricted-spiked normal theta must be non-zero.")
  }
  u <- theta_vector / radius
  Sigma <- diag(ambient_dim) + lambda * tcrossprod(u)
  list(
    theta = theta_vector,
    mu = theta_vector,
    lambda = lambda,
    allow_boundary_lambda_zero = allow_boundary_lambda_zero,
    u = u,
    radius = radius,
    Sigma = Sigma,
    ambient_dim = ambient_dim
  )
}
rrestricted_spiked_normal <- function(n, theta, lambda, control = list()) {
  n <- as.integer(n)
  normalized <- normalize_restricted_spiked_normal_theta(
    list(theta = theta, lambda = lambda),
    control = control
  )
  mvtnorm::rmvnorm(n, mean = normalized$theta, sigma = normalized$Sigma)
}
restricted_spiked_normal_loglik <- function(x, theta, weights = NULL) {
  prob_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights)
  }
  centered <- sweep(x, 2L, theta$theta, FUN = "-")
  projections <- drop(centered %*% theta$u)
  quadratic <- rowSums(centered^2) -
    theta$lambda / (1 + theta$lambda) * projections^2
  sum(prob_weights * (
    -0.5 * (ncol(x) * log(2 * pi) + log1p(theta$lambda) + quadratic)
  ))
}
restricted_spiked_normal_score_matrix <- function(x, theta) {
  y <- sweep(x, 2L, theta$theta, FUN = "-")
  s <- drop(y %*% theta$u)
  perpendicular_y <- y - tcrossprod(s, theta$u)
  lambda <- theta$lambda
  score_theta <- y + lambda / (1 + lambda) * (
    perpendicular_y * (s / theta$radius) - tcrossprod(s, theta$u)
  )
  score_lambda <- -0.5 / (1 + lambda) + 0.5 * s^2 / (1 + lambda)^2
  cbind(score_theta, lambda = score_lambda)
}
restricted_spiked_normal_fisher_information <- function(theta) {
  d <- theta$ambient_dim
  lambda <- theta$lambda
  uu <- tcrossprod(theta$u)
  P <- diag(d) - uu
  information_theta <-
    uu / (1 + lambda) +
    (1 + lambda^2 / ((1 + lambda) * theta$radius^2)) * P
  information <- matrix(0, nrow = d + 1L, ncol = d + 1L)
  information[seq_len(d), seq_len(d)] <- information_theta
  information[d + 1L, d + 1L] <- 1 / (2 * (1 + lambda)^2)
  0.5 * (information + t(information))
}
prep_restricted_spiked_normal_fast <- function(spec, data, theta_hat, ks_prep = NULL,
                          cvm_prep = NULL, control = list()) {
  d <- theta_hat$ambient_dim
  par0 <- c(theta_hat$theta, theta_hat$lambda)

  # The fields of a fitted parameter used by the score and the sampler
  state_from_par <- function(par) {
    theta <- par[seq_len(d)]
    lambda <- par[[d + 1L]]
    radius <- sqrt(sum(theta^2))
    u <- theta / radius
    list(theta = theta, lambda = lambda, u = u, radius = radius,
         Sigma = diag(d) + lambda * tcrossprod(u))
  }
  score_matrix_fn <- function(sample, par) {
    restricted_spiked_normal_score_matrix(sample, state_from_par(par))
  }
  sample_fn <- function(n_aux, par) {
    state <- state_from_par(par)
    mvtnorm::rmvnorm(n_aux, mean = state$theta, sigma = state$Sigma)
  }
  fisher_hat <- restricted_spiked_normal_fisher_information(theta_hat)

  # `prep_fast_score_model()` represents the same correction as
  # the paper with a positive information matrix: its internal expression is
  # y - psi I^{-1} dotF.  Since V_paper = -I, this equals
  # y + dotF^T V_paper^{-1} psi after transposition.
  prep_fast_score_model(
    spec = spec,
    data = data,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control,
    par0 = par0,
    score_matrix_fn = score_matrix_fn,
    sample_fn = sample_fn,
    Vhat = fisher_hat,
    vhat_method = "restricted_spiked_analytic_fisher"
  )
}
restricted_spiked_normal_profile_at_tau <- function(tau, xbar, S) {
  c_tau <- -expm1(-tau)
  A <- tcrossprod(xbar) + c_tau * S
  eig <- eigen(0.5 * (A + t(A)), symmetric = TRUE)
  u <- eig$vectors[, 1L]
  projection <- drop(crossprod(u, xbar))
  if (projection < 0) u <- -u
  list(
    tau = tau,
    lambda = expm1(tau),
    value = eig$values[[1L]] - tau,
    u = u,
    r = drop(crossprod(u, xbar)),
    leading_eigenvalue = eig$values[[1L]]
  )
}
restricted_spiked_normal_profile_upper_tau <- function(xbar, S) {
  q0 <- sum(xbar^2)
  C <- eigen(0.5 * (tcrossprod(xbar) + S + t(tcrossprod(xbar) + S)),
             symmetric = TRUE, only.values = TRUE)$values[[1L]]
  # Q(tau) <= C - tau while Q(0) = q0.  The displayed upper endpoint
  # therefore puts the entire remaining tail at least five log-likelihood
  # units below the boundary candidate.
  tau_upper <- max(1, C - q0 + 5)
  if (!is.finite(tau_upper) || tau_upper >= log(.Machine$double.xmax)) {
    stop("The restricted-spiked profile requires a lambda beyond ",
         "floating-point range.")
  }
  list(tau_upper = tau_upper, q0 = q0, tail_bound_constant = C)
}
restricted_spiked_normal_profile_maximize <- function(
  xbar,
  S,
  grid_size = 401L,
  tol = sqrt(.Machine$double.eps)
) {
  grid_size <- as.integer(grid_size)
  bound <- restricted_spiked_normal_profile_upper_tau(xbar, S)
  # A linear scan resolves interior maxima, while the quadratic scan also
  # diagnoses a profile maximum at the excluded boundary lambda = 0.  This is
  # necessary because a narrow positive-lambda maximum can lie before the
  # first point of a purely linear grid.
  grid_fraction <- seq(0, 1, length.out = grid_size)
  tau_grid <- sort(c(
    bound$tau_upper * grid_fraction,
    bound$tau_upper * grid_fraction^2
  ))
  tau_grid <- tau_grid[c(
    TRUE,
    diff(tau_grid) > sqrt(.Machine$double.eps) * max(1, bound$tau_upper)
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
    optimum <- stats::optimize(
      f = function(tau) -restricted_spiked_normal_profile_at_tau(tau, xbar, S)$value,
      interval = c(tau_grid[[index - 1L]], tau_grid[[index + 1L]]),
      tol = tol
    )
    restricted_spiked_normal_profile_at_tau(optimum$minimum, xbar, S)
  })
  all_candidates <- c(profile_grid[candidate_idx], refined)
  candidate_values <- vapply(all_candidates, `[[`, numeric(1L), "value")
  best <- all_candidates[[which.max(candidate_values)]]
  list(
    best = best,
    tau_grid = tau_grid,
    profile_values = values,
    local_candidate_indices = candidate_idx,
    candidate_values = candidate_values,
    tau_upper = bound$tau_upper,
    q0 = bound$q0,
    tail_bound_constant = bound$tail_bound_constant,
    grid_size = grid_size,
    profile_points_evaluated = n_grid,
    tol = tol
  )
}
fit_restricted_spiked_normal_theta <- function(data, weights = NULL, null, control = list()) {
  x <- data
  if (null$type == "simple") {
    return(normalize_restricted_spiked_normal_theta(
      null$theta,
      ambient_dim = ncol(x),
      control = control
    ))
  }
  prob_weights <- if (is.null(weights)) {
    rep.int(1 / nrow(x), nrow(x))
  } else {
    normalize_probability_weights(weights)
  }
  xbar <- colSums(x * prob_weights)
  S <- mvnormal_weighted_covariance(x, prob_weights, xbar)
  profile <- restricted_spiked_normal_profile_maximize(
    xbar = xbar,
    S = S,
    grid_size = 401L,
    tol = sqrt(.Machine$double.eps)
  )
  radius_tolerance <- restricted_spiked_normal_radius_tolerance(x)
  if (!is.finite(profile$best$r) || profile$best$r <= radius_tolerance) {
    stop(sprintf(
      paste0(
        "Restricted-spiked normal MLE stopped: the profiled radius r = u^T xbar ",
        "is numerically too close to zero (r = %.6e; tolerance = %.6e)."
      ),
      profile$best$r, radius_tolerance
    ))
  }
  # Only bootstrap refits pass weights: a finite-sample weighted MLE may attain
  # its supremum at the excluded boundary lambda = 0, which is allowed there.
  allow_boundary_lambda_zero <- !is.null(weights)
  if (profile$best$lambda == 0 && !allow_boundary_lambda_zero) {
    stop(sprintf(
      paste0(
        "Restricted-spiked normal MLE stopped: the profiled lambda is numerically ",
        "at the excluded boundary lambda = 0 (lambda = %.6e)."
      ),
      profile$best$lambda
    ))
  }
  theta_hat <- profile$best$r * profile$best$u
  fitted <- normalize_restricted_spiked_normal_theta(
    list(
      theta = theta_hat,
      lambda = profile$best$lambda,
      allow_boundary_lambda_zero =
        allow_boundary_lambda_zero && profile$best$lambda == 0
    ),
    ambient_dim = ncol(x), control = control
  )
  fitted$loglik <- restricted_spiked_normal_loglik(x, fitted, prob_weights)
  fitted$fit_diagnostics <- list(
    optimizer = "profile_grid_local_refinement",
    profile_tau = profile$best$tau,
    profile_value = profile$best$value,
    profile_grid_size = profile$grid_size,
    profile_tolerance = profile$tol,
    profile_tau_upper = profile$tau_upper,
    profile_tail_bound_constant = profile$tail_bound_constant,
    profile_boundary_value = profile$q0,
    profile_local_candidate_indices = profile$local_candidate_indices,
    profile_candidate_values = profile$candidate_values,
    profiled_radius = profile$best$r,
    radius_tolerance = radius_tolerance,
    weighted = !is.null(weights)
  )
  fitted
}
make_restricted_spiked_normal_spec <- function() {
  new_model_spec(
    name = "restricted_spiked_normal_euclidean",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_restricted_spiked_normal_theta(data, weights, null, control)
    },
    distance_matrix = function(data, omega, control = list()) {
      cpp_euclidean_distance_matrix(data, normalize_mvnormal_data(omega, control))
    },
    profile_eval = function(omega, t, theta, control = list()) {
      spectral <- eigen(theta$Sigma, symmetric = TRUE)
      drop(evaluate_mvnorm_profile(
        shift_matrix = matrix(theta$theta - as.numeric(omega), nrow = 1L),
        t_matrix = matrix(as.numeric(t), nrow = 1L),
        eigenvalues_full = spectral$values,
        eigenvectors_full = spectral$vectors,
        positive_idx = rep(TRUE, theta$ambient_dim),
        control = mvnormal_quadform_with_label(
          control, "restricted-spiked normal distance profile")
      ))
    },
    normalize_data = normalize_mvnormal_data,
    n_obs = nrow,
    observation_at = function(data, idx) data[idx, , drop = TRUE],
    extras = list(
      profile_matrix_eval = function(
        omega_grid,
        t_grid,
        theta,
        control = list()
      ) {
        omega_matrix <- normalize_mvnormal_data(omega_grid, control)
        if (ncol(omega_matrix) != theta$ambient_dim) {
          stop("omega_grid has incompatible ambient dimension.")
        }
        spectral <- eigen(theta$Sigma, symmetric = TRUE)
        shift_matrix <- matrix(
          rep(theta$theta, each = nrow(omega_matrix)),
          nrow = nrow(omega_matrix),
          ncol = theta$ambient_dim
        ) - omega_matrix
        t_matrix <- matrix(
          rep(as.numeric(t_grid), each = nrow(omega_matrix)),
          nrow = nrow(omega_matrix),
          ncol = length(t_grid)
        )
        evaluate_mvnorm_profile(
          shift_matrix = shift_matrix,
          t_matrix = t_matrix,
          eigenvalues_full = spectral$values,
          eigenvectors_full = spectral$vectors,
          positive_idx = rep(TRUE, theta$ambient_dim),
          control = mvnormal_quadform_with_label(
            control, "restricted-spiked normal distance-profile grid"
          )
        )
      },
      sample_profile_matrix_eval = function(
        data,
        distance_matrix,
        theta,
        control = list()
      ) {
        spectral <- eigen(theta$Sigma, symmetric = TRUE)
        shift_matrix <- matrix(
          rep(theta$theta, each = nrow(data)),
          nrow = nrow(data),
          ncol = theta$ambient_dim
        ) - data
        evaluate_mvnorm_profile(
          shift_matrix = shift_matrix,
          t_matrix = as.matrix(distance_matrix),
          eigenvalues_full = spectral$values,
          eigenvectors_full = spectral$vectors,
          positive_idx = rep(TRUE, theta$ambient_dim),
          control = mvnormal_quadform_with_label(
            control, "restricted-spiked normal sample distance-profile grid"
          )
        )
      },
      fast_multiplier_prepare = function(data, theta_hat, ks_prep = NULL,
                                         cvm_prep = NULL, control = list()) {
        prep_restricted_spiked_normal_fast(
          spec = make_restricted_spiked_normal_spec(),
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
