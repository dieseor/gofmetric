# Stack the lower triangle of a matrix, diagonal included, column by column
vech <- function(mat) {
  mat <- as.matrix(mat)
  mat[lower.tri(mat, diag = TRUE)]
}
# Scores of N(mu, Sigma) at the rows of x, in (mu, vech(Sigma))
gaussian_score_matrix_vech <- function(x, mu, Sigma) {
  Sigma_inv <- solve(0.5 * (Sigma + t(Sigma)))
  centered <- sweep(x, 2L, mu, FUN = "-")
  score_mu <- centered %*% Sigma_inv
  # Column (i, j) of vech: 0.5 * (s_i s_j - Sigma_inv[i, j]), doubled off the
  # diagonal
  index <- which(lower.tri(Sigma, diag = TRUE), arr.ind = TRUE)
  score_sigma <- sweep(
    sweep(score_mu[, index[, 1L], drop = FALSE] *
            score_mu[, index[, 2L], drop = FALSE], 2L, Sigma_inv[index]),
    2L, 0.5 * vech(2 - diag(nrow(Sigma))), FUN = "*"
  )
  cbind(score_mu, score_sigma)
}
# Fisher information of N(mu, Sigma) in (mu, vech(Sigma))
gaussian_fisher_information_vech <- function(Sigma) {
  q <- nrow(Sigma)
  Sigma_inv <- solve(0.5 * (Sigma + t(Sigma)))
  index <- which(lower.tri(Sigma, diag = TRUE), arr.ind = TRUE)
  i <- index[, 1L]
  j <- index[, 2L]
  weights <- ifelse(i == j, 0.5, 1)
  output <- matrix(0, q + length(weights), q + length(weights))
  output[seq_len(q), seq_len(q)] <- Sigma_inv
  # Expanding D' (A %x% A) D / 2, with A = Sigma_inv and D the duplication
  # matrix, gives A[i,k] A[j,l] + A[i,l] A[j,k], with a factor 1/2 for each
  # diagonal index
  output[-seq_len(q), -seq_len(q)] <- tcrossprod(weights) *
    (Sigma_inv[i, i, drop = FALSE] * Sigma_inv[j, j, drop = FALSE] +
       Sigma_inv[i, j, drop = FALSE] * Sigma_inv[j, i, drop = FALSE])
  output
}
# Compute the scores of a Gaussian model with a structured mean or covariance,
# with respect to its free parameters. g stores the mean Jacobian M (one column
# per parameter) and the covariance derivatives dSigma (one matrix per
# parameter).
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
# Compute the Fisher information for the free parameters of a structured
# Gaussian model
restricted_gaussian_information <- function(g) {
  Sigma_inv <- solve(g$Sigma)
  K <- lapply(g$dSigma, function(D) Sigma_inv %*% D)
  information <- crossprod(g$M, Sigma_inv %*% g$M)
  for (k in seq_along(K)) for (l in seq_along(K)) {
    information[k, l] <- information[k, l] + 0.5 * sum(K[[k]] * t(K[[l]]))
  }
  information
}
# Prepare the fast multiplier bootstrap for a structured Gaussian model using
# score Monte Carlo and its Fisher information. coords maps the data to Gaussian
# coordinates and from_gauss maps auxiliary draws back to the data space.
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
# Build the model spec shared by the Gaussian models. gauss(theta) gives the
# parameter in the coordinates where the model is N(mu, Sigma), coords(data)
# maps the data to those coordinates, and from_gauss maps auxiliary draws back
# to the data space.
make_gaussian_spec <- function(name, fit_theta, unknown_param,
                               gauss = identity, coords = as_row_matrix,
                               from_gauss = identity,
                               normalize_data = normalize_mvnormal_data, ...) {
  new_model_spec(
    name = name,
    fit_theta = fit_theta,
    # Compute pairwise distances in Gaussian coordinates
    distance_matrix = function(data, omega, control = list()) {
      cpp_euclidean_distance_matrix(coords(data), coords(omega))
    },
    # Evaluate the null distance profile at a single center
    profile_eval = function(omega, t, theta, control = list()) {
      g <- gauss(theta)
      drop(evaluate_mvnorm_profile(matrix(g$mu - coords(omega)[1L, ], 1L),
                                   matrix(t, 1L), g))
    },
    normalize_data = normalize_data,
    ...,
    # Evaluate the null profiles at all sample points using their pairwise
    # distances as radii
    sample_profile_matrix_eval = function(data, distance_matrix, theta,
                                          control) {
      g <- gauss(theta)
      evaluate_mvnorm_profile(t(g$mu - t(coords(data))), distance_matrix, g)
    },
    # Prepare the fast multiplier bootstrap for the unknown Gaussian parameters
    fast_multiplier_prepare = function(data, theta_hat, control) {
      g <- gauss(theta_hat)
      if (unknown_param == "mu") {
        information <- solve(0.5 * (g$Sigma + t(g$Sigma)))
        score <- function(z) sweep(z, 2L, g$mu, FUN = "-") %*% information
      } else {
        d <- length(g$mu)
        free <- seq_len(d + d * (d + 1L) / 2L)
        if (unknown_param == "sigma") free <- free[-seq_len(d)]
        score <- function(z) {
          gaussian_score_matrix_vech(z, g$mu, g$Sigma)[, free, drop = FALSE]
        }
        information <- gaussian_fisher_information_vech(g$Sigma)[free, free, drop = FALSE]
      }
      # Apply the inverse Fisher information to the observed scores here rather
      # than in the bootstrap engine
      S_obs <- score(coords(data)) %*% solve(information)
      output <- list(
        S_obs = S_obs, Vhat = diag(ncol(S_obs)),
        vhat_method = "fitted_gaussian_influence_reparameterization")

      aux <- draw_derivative_sample(control, 10000L, function(n) {
        from_gauss(mvtnorm::rmvnorm(n, g$mu, g$Sigma))
      })
      # Auxiliary scores estimate the profile derivative
      c(output, list(Psi_aux = score(coords(aux$aux_sample))), aux)
    }
  )
}

# Check univariate normal data and return them as a numeric vector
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
# Check a user-supplied normal parameter list(mu, sigma)
normalize_normal_theta <- function(theta) {
  if (!is.list(theta)) {
    stop("Normal theta must be a list with entries mu and sigma.")
  }

  mu <- as.numeric(theta[["mu"]])
  sigma <- as.numeric(theta[["sigma"]])

  if (length(mu) != 1L || !is.finite(mu)) {
    stop("Normal theta requires a finite scalar mu.")
  }
  if (length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) {
    stop("Normal theta requires a strictly positive finite scalar sigma.")
  }

  list(mu = mu, sigma = sigma)
}
# Check exactly whether the sample is constant: a rounded weighted mean can
# leave a nonzero residual on a constant sample
constant_gaussian_sample <- function(x, weights) {
  positive <- weights > 0
  if (is.null(dim(x))) return(all(x[positive] == x[which.max(weights)]))
  all(t(x[positive, , drop = FALSE]) == x[which.max(weights), ])
}
# Return the specified normal parameter (simple null) or fit the unknown mean
# and/or standard deviation by weighted maximum likelihood
fit_normal_theta <- function(data, weights = NULL, null, unknown_param) {
  if (null$type == "simple") {
    return(normalize_normal_theta(null$theta))
  }
  prob_weights <- probability_weights(weights, length(data))
  if (unknown_param == "both" && constant_gaussian_sample(data, prob_weights)) {
    stop("Normal sigma must be strictly positive.")
  }
  fixed <- null$fixed %||% list()
  mu <- if (unknown_param == "sigma") as.numeric(fixed[["mu"]]) else
    sum(prob_weights * data)
  sigma <- if (unknown_param == "mu") fixed[["sigma"]] else
    sqrt(sum(prob_weights * (data - mu)^2))
  normalize_normal_theta(list(mu = mu, sigma = sigma))
}
# Prepare the univariate normal fast bootstrap with analytic scores, Fisher
# information and profile derivatives. Taking them with respect to mu / sigma
# (sigma fixed at its estimate) and log(sigma) makes all three scale free.
prep_normal_fast <- function(data, theta_hat, control, unknown_param) {
  free <- switch(unknown_param, mu = 1L, sigma = 2L, both = 1:2)
  z <- (data - theta_hat$mu) / theta_hat$sigma
  list(
    S_obs = cbind(z, z^2 - 1, deparse.level = 0)[, free, drop = FALSE],
    Vhat = diag(c(1, 2))[free, free, drop = FALSE],
    vhat_method = "analytic_fisher_information",
    # Derivatives of Phi(a) - Phi(b), with a, b = z_i +/- t / sigma
    derivative = function(i, thresholds) {
      a <- z[[i]] + thresholds / theta_hat$sigma
      b <- z[[i]] - thresholds / theta_hat$sigma
      cbind(dnorm(b) - dnorm(a),
            b * dnorm(b) - a * dnorm(a))[, free, drop = FALSE]
    }
  )
}
# Build the model spec of the univariate normal model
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

# Check a user-supplied parameter of N(mu, sigma^2 I)
normalize_normal_sigma_Id_theta <- function(theta, ambient_dim = NULL) {
  if (!is.list(theta)) {
    stop("Normal-sigma-Id theta must be a list containing mu and sigma.")
  }
  sigma <- as.numeric(theta[["sigma"]])
  if (length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) {
    stop("Normal-sigma-Id sigma must be a strictly positive finite scalar.")
  }
  mu <- as.numeric(theta[["mu"]])
  base <- normalize_mvnormal_theta(
    list(mu = mu, Sigma = diag(sigma^2, length(mu))), ambient_dim,
    "Normal-sigma-Id")
  c(base, list(sigma = sigma))
}
# Express N(mu, sigma^2 I) as a structured Gaussian model with free parameters
# (mu, sigma)
normal_sigma_Id_gaussian <- function(theta) {
  d <- length(theta$mu)
  c(theta, list(M = cbind(diag(d), sigma = 0),
                dSigma = lapply(c(rep(0, d), 2 * theta$sigma), `*`, diag(d))))
}
# Return the specified parameter of N(mu, sigma^2 I) (simple null) or fit it by
# weighted maximum likelihood
fit_normal_sigma_Id_theta <- function(data, weights = NULL, null, control = list()) {
  x <- data
  if (null$type == "simple") {
    return(normalize_normal_sigma_Id_theta(
      null$theta,
      ambient_dim = ncol(x)
    ))
  }
  prob_weights <- probability_weights(weights, nrow(x))
  if (constant_gaussian_sample(x, prob_weights)) {
    stop("Normal-sigma-Id sigma must be strictly positive.")
  }
  mu_hat <- colSums(x * prob_weights)
  z <- sweep(x, 2L, mu_hat, FUN = "-")
  sigma2_hat <- sum(prob_weights * rowSums(z^2)) / ncol(x)
  normalize_normal_sigma_Id_theta(
    list(mu = mu_hat, sigma = sqrt(sigma2_hat)),
    ambient_dim = ncol(x)
  )
}
# Build the model spec of N(mu, sigma^2 I)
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

# Check multivariate normal data and return them as a numeric matrix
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
# Check a user-supplied multivariate normal parameter and add the
# eigendecomposition of Sigma used by the profiles
normalize_mvnormal_theta <- function(theta, ambient_dim = NULL,
                                     label = "Multivariate normal") {
  if (!is.list(theta)) {
    stop(label, " theta must be a list containing mu and Sigma.")
  }

  mu <- as.numeric(theta[["mu"]])
  Sigma <- theta[["Sigma"]]
  ambient_dim <- ambient_dim %||% length(mu)

  if (length(mu) == 0L || any(!is.finite(mu))) {
    stop(label, " theta requires a finite vector mu.")
  }
  if (length(mu) != ambient_dim) {
    stop(label, " theta has incompatible dimension.")
  }

  if (is.null(Sigma)) stop(label, " theta requires Sigma.")
  Sigma <- as.matrix(Sigma)
  if (!all(dim(Sigma) == c(ambient_dim, ambient_dim))) {
    stop(label, " theta requires a square covariance matrix Sigma.")
  }
  if (any(!is.finite(Sigma))) {
    stop(label, " covariance must be finite.")
  }

  Sigma <- 0.5 * (Sigma + t(Sigma))

  spectral <- eigen(Sigma, symmetric = TRUE)
  # Relative numerical rank threshold, invariant to a change of scale
  if (min(spectral$values) <= ambient_dim * .Machine$double.eps * spectral$values[1L]) {
    stop(label, " covariance Sigma must be positive definite.", call. = FALSE)
  }
  list(mu = mu, Sigma = Sigma, ambient_dim = ambient_dim,
       eigenvalues_full = spectral$values, eigenvectors_full = spectral$vectors)
}
# Compute the weighted covariance matrix after centering the data at the
# supplied mean
mvnormal_weighted_covariance <- function(x, prob_weights, center) {
  centered <- sweep(x, 2L, center, FUN = "-")
  crossprod(centered * sqrt(prob_weights))
}
# Return the specified parameter (simple null) or fit the model (composite
# null). A fixed mean or covariance comes from null$fixed and is validated here.
fit_mvnormal_theta <- function(data, weights = NULL, null,
                               unknown_param,
                               label = "Multivariate normal") {
  if (null$type == "simple") {
    return(normalize_mvnormal_theta(null$theta, ncol(data), label))
  }
  prob_weights <- probability_weights(weights, nrow(data))
  if (unknown_param == "both" && ncol(data) == 1L &&
      constant_gaussian_sample(data, prob_weights)) {
    stop(label, " covariance Sigma must be positive definite.", call. = FALSE)
  }
  fixed <- null$fixed %||% list()
  mu <- if (unknown_param == "sigma") as.numeric(fixed[["mu"]]) else
    colSums(data * prob_weights)
  if (length(mu) != ncol(data) || any(!is.finite(mu))) {
    stop(label, " fixed mean mu must be a finite vector of length ",
         ncol(data), ".", call. = FALSE)
  }
  Sigma <- if (unknown_param == "mu") fixed[["Sigma"]] else
    mvnormal_weighted_covariance(data, prob_weights, mu)
  normalize_mvnormal_theta(list(mu = mu, Sigma = Sigma), ncol(data), label)
}
# Build the model spec of the multivariate normal model
make_mvnormal_spec <- function(unknown_param = "both") {
  make_gaussian_spec(
    name = "mvnormal_euclidean",
    fit_theta = function(data, weights = NULL, null, control = list()) {
      fit_mvnormal_theta(data, weights, null, unknown_param)
    },
    unknown_param = unknown_param
  )
}

# Check a parameter of the restricted spiked normal N(theta, I + lambda u u'),
# with u = theta / |theta|
normalize_restricted_spiked_normal_theta <- function(theta, ambient_dim = NULL,
                                                     allow_boundary = FALSE) {
  if (!is.list(theta)) {
    stop("Restricted-spiked normal theta must be a list containing theta ",
         "and lambda.")
  }
  theta_vector <- as.numeric(theta[["theta"]])
  lambda <- as.numeric(theta[["lambda"]])
  if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0 ||
      (lambda == 0 && !allow_boundary)) {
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
  c(list(theta = theta_vector, mu = base$mu, lambda = lambda, u = u,
         radius = radius), base[-1L])
}
# Express the model as a structured Gaussian model with free parameters
# (theta, lambda), using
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
# Profile log-likelihood Q(tau), with lambda = expm1(tau): twice the
# log-likelihood per observation, up to a constant
restricted_spiked_normal_profile_loglik <- function(tau, xbar, S) {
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
# Maximize the profile log-likelihood in tau: scan a grid, then refine each
# local maximum
restricted_spiked_normal_max_lik <- function(
  xbar,
  S,
  grid_size = 401L
) {
  # Upper end of the search range for tau = log(1 + lambda): Q(tau) <= C - tau
  # and Q(0) = q0, so beyond this endpoint Q stays at least five units below
  # Q(0)
  q0 <- sum(xbar^2)
  C <- eigen(tcrossprod(xbar) + S, symmetric = TRUE,
             only.values = TRUE)$values[[1L]]
  tau_upper <- max(1, C - q0 + 5)
  if (!is.finite(tau_upper) || tau_upper >= log(.Machine$double.xmax)) {
    stop("The restricted-spiked profile requires a lambda beyond ",
         "floating-point range.")
  }
  # A linear grid resolves interior maxima; a quadratic grid, dense near
  # tau = 0, also catches a narrow maximum next to the excluded boundary
  # lambda = 0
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
  profile_grid <- lapply(tau_grid, restricted_spiked_normal_profile_loglik, xbar = xbar, S = S)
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
      f = function(tau) -restricted_spiked_normal_profile_loglik(tau, xbar, S)$value,
      interval = c(tau_grid[[index - 1L]], tau_grid[[index + 1L]]),
      tol = sqrt(.Machine$double.eps)
    )
    restricted_spiked_normal_profile_loglik(optimum$minimum, xbar, S)
  })
  all_candidates <- c(profile_grid[candidate_idx], refined)
  candidate_values <- vapply(all_candidates, `[[`, numeric(1L), "value")
  all_candidates[[which.max(candidate_values)]]
}
# Return the specified restricted spiked normal parameter (simple null) or fit
# it by weighted maximum likelihood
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
  best <- restricted_spiked_normal_max_lik(xbar = xbar, S = S)
  # A fitted radius below this floating-point threshold stops the fit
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
  normalize_restricted_spiked_normal_theta(
    list(theta = best$r * best$u, lambda = best$lambda),
    ambient_dim = ncol(x), allow_boundary = !is.null(weights)
  )
}
# Build the model spec of the restricted spiked normal model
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
