vech <- function(mat) {
  mat <- as.matrix(mat)
  mat[lower.tri(mat, diag = TRUE)]
}
# Scores and Fisher information in (mu, vech(Sigma))
gaussian_score_matrix_vech <- function(x, mu, Sigma) {
  Sigma_inv <- solve(0.5 * (Sigma + t(Sigma)))
  centered <- sweep(x, 2L, mu, FUN = "-")
  score_mu <- centered %*% Sigma_inv
  # Column (i, j) of vech: 0.5 * (s_i s_j - Sigma_inv[i, j]), doubled off the
  # diagonal (the factor 0.5 or 1 is exact).
  index <- which(lower.tri(Sigma, diag = TRUE), arr.ind = TRUE)
  score_sigma <- sweep(
    sweep(score_mu[, index[, 1L], drop = FALSE] *
            score_mu[, index[, 2L], drop = FALSE], 2L, Sigma_inv[index]),
    2L, 0.5 * vech(2 - diag(nrow(Sigma))), FUN = "*"
  )
  cbind(score_mu, score_sigma)
}
gaussian_fisher_information_vech <- function(Sigma) {
  q <- nrow(Sigma)
  Sigma_inv <- solve(0.5 * (Sigma + t(Sigma)))
  index <- which(lower.tri(Sigma, diag = TRUE), arr.ind = TRUE)
  i <- index[, 1L]
  j <- index[, 2L]
  weights <- ifelse(i == j, 0.5, 1)
  output <- matrix(0, q + length(weights), q + length(weights))
  output[seq_len(q), seq_len(q)] <- Sigma_inv
  # For A = Sigma_inv, expanding D' (A %x% A) D / 2 gives the two
  # pairings A[i,k] A[j,l] and A[i,l] A[j,k]. D duplicates only
  # off-diagonal entries, so each diagonal pair contributes a factor of 1/2.
  output[-seq_len(q), -seq_len(q)] <- tcrossprod(weights) *
    (Sigma_inv[i, i, drop = FALSE] * Sigma_inv[j, j, drop = FALSE] +
       Sigma_inv[i, j, drop = FALSE] * Sigma_inv[j, i, drop = FALSE])
  output
}
# Scores at the rows of z and Fisher information of N(mu, Sigma) in a
# parameter with mean Jacobian M (one column per parameter) and covariance
# derivatives dSigma (one matrix per parameter), all fields of g
restricted_gaussian_score <- function(z, g) {
  Sigma_inv <- solve(g$Sigma)
  w <- sweep(z, 2L, g$mu) %*% Sigma_inv
  score <- w %*% g$M
  for (k in seq_along(g$dSigma)) {
    score[, k] <- score[, k] + 0.5 * (rowSums((w %*% g$dSigma[[k]]) * w) -
                                        sum(Sigma_inv * g$dSigma[[k]]))
  }
  score
}
restricted_gaussian_information <- function(g) {
  Sigma_inv <- solve(g$Sigma)
  K <- lapply(g$dSigma, function(D) Sigma_inv %*% D)
  information <- crossprod(g$M, Sigma_inv %*% g$M)
  for (k in seq_along(K)) for (l in seq_along(K)) {
    information[k, l] <- information[k, l] + 0.5 * sum(K[[k]] * t(K[[l]]))
  }
  information
}
# Score Monte Carlo of the restricted Gaussian g, with its Fisher information
# as Vhat, in the coordinates z = coords(x) of the data x = from_gauss(z)
prep_restricted_gaussian_fast <- function(data, g, control, vhat_method,
                                          mc_size = 10000L, coords = identity,
                                          from_gauss = identity) {
  prep_fast_score_model(
    data, control, function(x) restricted_gaussian_score(coords(x), g),
    function(n) from_gauss(mvtnorm::rmvnorm(n, g$mu, g$Sigma)),
    Vhat = restricted_gaussian_information(g), vhat_method = vhat_method,
    default_mc_size = mc_size
  )
}
# Model spec shared by the Gaussian models. `gauss(theta)` gives the fit in
# the coordinates where the model is N(mu, Sigma), `coords(data)` the data in
# those coordinates, `from_gauss` maps them back and `centers(data)` gives the
# centers of the profile derivatives. The fast bootstrap estimates the mean
# and covariance coordinates in `unknown_param`. `...` passes other hooks.
make_gaussian_spec <- function(name, fit_theta, unknown_param = "both",
                               gauss = identity,
                               coords = normalize_mvnormal_data,
                               from_gauss = identity, centers = coords,
                               normalize_data = normalize_mvnormal_data, ...) {
  new_model_spec(
    name = name,
    fit_theta = fit_theta,
    distance_matrix = function(data, omega, control = list()) {
      cpp_euclidean_distance_matrix(coords(data), coords(omega))
    },
    profile_eval = function(omega, t, theta, control = list()) {
      g <- gauss(theta)
      drop(evaluate_mvnorm_profile(matrix(g$mu - coords(omega)[1L, ], 1L),
                                   matrix(t, 1L), g, control))
    },
    normalize_data = normalize_data,
    ...,
    sample_profile_matrix_eval = function(data, distance_matrix, theta,
                                          control) {
      # Profiles at the sample points, one row of thresholds per center
      g <- gauss(theta)
      evaluate_mvnorm_profile(t(g$mu - t(coords(data))), distance_matrix, g,
                              control)
    },
    fast_multiplier_prepare = function(data, theta_hat, control) {
      g <- gauss(theta_hat)
      d <- length(g$mu)
      free <- switch(unknown_param, mu = seq_len(d),
                     sigma = d + seq_len(d * (d + 1L) / 2L),
                     both = seq_len(d + d * (d + 1L) / 2L))
      score <- function(z) {
        gaussian_score_matrix_vech(z, g$mu, g$Sigma)[, free, drop = FALSE]
      }
      # S_obs contains the Gaussian MLE influence for the free mean and
      # covariance coordinates. It already includes the inverse information
      # applied to the score, so the generic fast correction uses the
      # identity for Vhat.
      information <- gaussian_fisher_information_vech(g$Sigma)
      S_obs <- score(coords(data)) %*% solve(information[free, free,
                                                         drop = FALSE])
      output <- list(
        S_obs = S_obs, Vhat = diag(ncol(S_obs)),
        vhat_method = "fitted_gaussian_influence_reparameterization")

      # Score-MC is the default; quadrature only on explicit request.
      if (identical(control$derivative_method, "quadrature")) {
        z <- centers(data)
        spectral <- list(values = g$eigenvalues_full,
                         vectors = g$eigenvectors_full)
        output$derivative <- function(i, thresholds) {
          gaussian_ball_profile_quadrature(
            z[i, ], g$mu, g$Sigma, thresholds, control, spectral
          )$derivative[, free, drop = FALSE]
        }
        return(output)
      }

      aux <- draw_derivative_sample(control, 10000L, function(n) {
        from_gauss(mvtnorm::rmvnorm(n, g$mu, g$Sigma))
      })
      # Auxiliary scores estimate the profile derivative.
      c(output, list(Psi_aux = score(coords(aux$aux_sample))), aux)
    }
  )
}

normalize_normal_data <- function(data, control = list()) {
  if (is.matrix(data) || is.data.frame(data)) {
    if (ncol(as.matrix(data)) != 1L) {
      stop("Normal data must be a numeric vector or a one-column matrix/data ",
           "frame.")
    }
    data <- as.matrix(data)[, 1]
  }

  if (!is.numeric(data)) {
    stop("Normal data must have real numeric coordinates.")
  }
  data <- as.numeric(data)
  if (length(data) == 0) {
    stop("data cannot be empty.")
  }
  if (any(!is.finite(data))) {
    stop("Normal data must be finite.")
  }

  data
}
normalize_normal_theta <- function(theta) {
  if (!is.list(theta)) {
    stop("Normal theta must be a list with entries mu and sigma.")
  }

  mu <- as.numeric(theta$mu)
  sigma <- as.numeric(theta$sigma)

  if (length(mu) != 1L || !is.finite(mu)) {
    stop("Normal theta requires a finite scalar mu.")
  }
  if (length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) {
    stop("Normal theta requires a strictly positive finite scalar sigma.")
  }

  list(mu = mu, sigma = sigma)
}
# A fixed mu or sigma comes from null$fixed and is validated here; a fitted
# sigma may be zero
fit_normal_theta <- function(data, weights = NULL, null,
                             unknown_param = NULL) {
  if (null$type == "simple") {
    return(normalize_normal_theta(null$theta))
  }
  prob_weights <- probability_weights(weights, length(data))
  fixed <- null$fixed %||% list()
  mu <- if (unknown_param == "sigma") as.numeric(fixed$mu) else
    sum(prob_weights * data)
  if (unknown_param == "mu") {
    return(normalize_normal_theta(list(mu = mu, sigma = fixed$sigma)))
  }
  if (length(mu) != 1L || !is.finite(mu)) {
    stop("Composite normal null with unknown sigma requires null$fixed$mu.")
  }
  list(mu = mu, sigma = sqrt(sum(prob_weights * (data - mu)^2)))
}
prep_normal_fast <- function(data, theta_hat, control, unknown_param) {
  mu <- theta_hat$mu
  # The auxiliary draws depend on the exp(log(sigma)) round trip of a fitted
  # sigma
  sigma <- theta_hat$sigma
  if (unknown_param != "mu") sigma <- exp(log(sigma))
  free <- switch(unknown_param, mu = 1L, sigma = 2L, both = 1:2)
  prep_fast_score_model(data, control, function(sample) {
    centered <- sample - mu
    cbind(centered / sigma^2, -1 + centered^2 / sigma^2)[, free, drop = FALSE]
  }, function(n_aux) rnorm(n_aux, mean = mu, sd = sigma))
}
make_normal_spec <- function(unknown_param) {
  new_model_spec(
    name = "normal",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_normal_theta(data = data, weights = weights, null = null,
                       unknown_param = unknown_param)
    },
    distance_matrix = function(data, omega, control = list()) {
      abs(outer(data, as.numeric(omega), FUN = "-"))
    },
    profile_eval = function(omega, t, theta, control = list()) {
      profile_normal(
        omega = as.numeric(omega),
        mu = theta$mu,
        sigma = theta$sigma,
        t_values = as.numeric(t)
      )
    },
    normalize_data = normalize_normal_data,
    observation_at = function(data, idx) data[[idx]],
    fast_multiplier_prepare = function(...) {
      prep_normal_fast(..., unknown_param = unknown_param)
    }
  )
}

normalize_normal_sigma_Id_theta <- function(theta, ambient_dim = NULL) {
  if (!is.list(theta)) {
    stop("Normal-sigma-Id theta must be a list containing mu and sigma.")
  }
  sigma <- as.numeric(theta$sigma)
  if (length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) {
    stop("Normal-sigma-Id sigma must be a strictly positive finite scalar.")
  }
  mu <- as.numeric(theta$mu)
  base <- normalize_mvnormal_theta(
    list(mu = mu, Sigma = diag(sigma^2, length(mu))), ambient_dim,
    "Normal-sigma-Id")
  c(base, list(sigma = sigma, sigma2 = sigma^2))
}
# N(mu, sigma^2 I) as a Gaussian restricted to (mu, sigma)
normal_sigma_Id_gaussian <- function(theta) {
  d <- length(theta$mu)
  c(theta, list(M = cbind(diag(d), sigma = 0),
                dSigma = lapply(c(rep(0, d), 2 * theta$sigma), `*`, diag(d))))
}
fit_normal_sigma_Id_theta <- function(data, weights = NULL, null, control = list()) {
  x <- data
  if (null$type == "simple") {
    return(normalize_normal_sigma_Id_theta(
      null$theta,
      ambient_dim = ncol(x)
    ))
  }
  prob_weights <- probability_weights(weights, nrow(x))
  mu_hat <- colSums(x * prob_weights)
  z <- sweep(x, 2L, mu_hat, FUN = "-")
  sigma2_hat <- sum(prob_weights * rowSums(z^2)) / ncol(x)
  normalize_normal_sigma_Id_theta(
    list(mu = mu_hat, sigma = sqrt(sigma2_hat)),
    ambient_dim = ncol(x)
  )
}
make_normal_sigma_Id_spec <- function() {
  # N(mu, sigma^2 I) is a multivariate normal: reuse its distance and profiles
  modifyList(make_mvnormal_spec(), list(
    name = "normal_sigma_Id_euclidean",
    fit_theta = fit_normal_sigma_Id_theta,
    fast_multiplier_prepare = function(data, theta_hat, control) {
      prep_restricted_gaussian_fast(data, normal_sigma_Id_gaussian(theta_hat),
                                    control, "normal_sigma_Id_analytic_fisher")
    }
  ))
}

normalize_mvnormal_data <- function(data, control = list()) {
  data <- as_row_matrix(data)

  if (nrow(data) == 0L || ncol(data) == 0L) {
    stop("Multivariate normal data must be a non-empty matrix.")
  }

  if (!is.numeric(data)) {
    stop("Multivariate normal data must have real numeric coordinates.")
  }
  data <- matrix(
    as.numeric(data),
    nrow = nrow(data),
    ncol = ncol(data)
  )

  if (any(!is.finite(data))) {
    stop("Multivariate normal data must be finite.")
  }

  data
}
normalize_mvnormal_theta <- function(theta, ambient_dim = NULL,
                                     label = "Multivariate normal") {
  if (!is.list(theta)) {
    stop(label, " theta must be a list containing mu and Sigma.")
  }

  mu <- as.numeric(theta$mu)
  Sigma <- theta$Sigma
  ambient_dim <- ambient_dim %||% length(mu)

  if (length(mu) == 0L || any(!is.finite(mu))) {
    stop(label, " theta requires a finite vector mu.")
  }
  if (length(mu) != ambient_dim) {
    stop(label, " theta has incompatible dimension.")
  }

  Sigma <- as.matrix(Sigma)
  if (!all(dim(Sigma) == c(ambient_dim, ambient_dim))) {
    stop(label, " theta requires a square covariance matrix Sigma.")
  }
  if (any(!is.finite(Sigma))) {
    stop(label, " covariance must be finite.")
  }

  Sigma <- 0.5 * (Sigma + t(Sigma))

  # Relative tolerances, as in mvtnorm (semidefiniteness) and
  # Matrix::rankMatrix (rank), so the test is invariant to x -> c x
  eigen_sigma <- eigen(Sigma, symmetric = TRUE)
  lambda_max <- max(eigen_sigma$values[1L], 0)
  if (any(eigen_sigma$values < -sqrt(.Machine$double.eps) * lambda_max)) {
    stop(label, " covariance must be positive semidefinite.")
  }

  eigenvalues_full <- pmax(eigen_sigma$values, 0)
  positive_idx <- eigenvalues_full > ambient_dim * .Machine$double.eps * lambda_max

  list(
    mu = mu,
    Sigma = Sigma,
    ambient_dim = ambient_dim,
    eigenvalues_full = eigenvalues_full,
    eigenvectors_full = eigen_sigma$vectors,
    positive_idx = positive_idx,
    rank = sum(positive_idx)
  )
}
mvnormal_weighted_covariance <- function(x, prob_weights, center) {
  centered <- sweep(x, 2L, center, FUN = "-")
  crossprod(centered * sqrt(prob_weights))
}
# A fixed mean or covariance comes from null$fixed and is validated here
fit_mvnormal_theta <- function(data, weights = NULL, null,
                               unknown_param = "both",
                               label = "Multivariate normal") {
  if (null$type == "simple") {
    return(normalize_mvnormal_theta(null$theta, ncol(data), label))
  }
  prob_weights <- probability_weights(weights, nrow(data))
  fixed <- null$fixed %||% list()
  mu <- if (unknown_param == "sigma") as.numeric(fixed$mu) else
    colSums(data * prob_weights)
  if (length(mu) != ncol(data) || any(!is.finite(mu))) {
    stop(label, " fixed mean mu must be a finite vector of length ",
         ncol(data), ".", call. = FALSE)
  }
  Sigma <- if (unknown_param == "mu") fixed$Sigma else
    mvnormal_weighted_covariance(data, prob_weights, mu)
  theta <- normalize_mvnormal_theta(list(mu = mu, Sigma = Sigma), ncol(data),
                                    label)
  # The composite null needs a nonsingular Sigma (score and information); a
  # weighted refit may be singular
  if (theta$rank < ncol(data) && (unknown_param == "mu" || is.null(weights))) {
    stop(label, if (unknown_param == "mu") " fixed" else " fitted",
         " covariance Sigma must be positive definite in a composite null.",
         call. = FALSE)
  }
  theta
}
make_mvnormal_spec <- function(unknown_param = "both") {
  make_gaussian_spec(
    name = "mvnormal_euclidean",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_mvnormal_theta(data, weights, null, unknown_param)
    },
    unknown_param = unknown_param
  )
}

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
