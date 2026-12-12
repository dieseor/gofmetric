fit_uniform_beta_mixture_theta <- function(
  data,
  weights = NULL,
  null,
  control = list()
) {
  if (null$type == "simple") {
    return(normalize_uniform_beta_mixture_theta(null$theta))
  }

  fit <- uniform_beta_mixture_mle_s2_weighted(
    x = data,
    weights = weights,
    control = control
  )

  warn_bootstrap_optim(fit$opt,
                       if (is.null(weights)) "Observed uniform-beta fit")
  uniform_beta_mixture_pars(fit$mu, fit$weight_uniform, fit$alpha, fit$beta)
}
make_uniform_beta_mixture_spec <- function(distance_type) {
  make_rotational_spec(
    "uniform_beta_mixture", distance_type, fit_uniform_beta_mixture_theta,
    uniform_beta_mixture_profile_rows,
    # Refits start from the observed estimate unless a refit start is given
    refit_from_estimate = TRUE,
    fast_multiplier_fallback = function(theta_hat) {
      if (min(theta_hat$alpha, theta_hat$beta) <= 1) {
        "uniform_beta_mixture_shape_nonregular"
      }
    },
    # Scores in the tangent coordinates of mu and in (logit weight, log alpha,
    # log beta)
    fast_multiplier_prepare = function(data, theta_hat, control) {
      weight <- theta_hat$weight_uniform
      alpha <- theta_hat$alpha
      beta <- theta_hat$beta
      prep_rotational_fast(data, theta_hat, control, function(z) {
        y <- rotational_clamp_unit_interval((z + 1) / 2, eps = 1e-12)
        r_beta <- rotational_responsibility(
          log1p(-weight) + dbeta(y, alpha, beta, log = TRUE), log(weight))
        cbind(0.5 * r_beta * ((alpha - 1) / y - (beta - 1) / (1 - y)),
              1 - r_beta - weight, beta_shape_scores(y, r_beta, alpha, beta))
      }, function(n) {
        r_sph_uniform_beta_mixture(n, theta_hat$mu, weight, alpha, beta)
      })
    }
  )
}

# Validates a user parameter (null$theta or a start)
normalize_uniform_beta_mixture_theta <- function(theta) {
  if (!is.list(theta)) {
    stop("Uniform-beta-mixture theta must be a list.")
  }
  mu <- jp_normalize_unit_vector(theta$mu, arg_name = "mu", min_length = 3L)
  weight_uniform <- as.numeric(theta$weight_uniform)
  alpha <- as.numeric(theta$alpha)
  beta <- as.numeric(theta$beta)
  if (length(mu) != 3L) {
    stop("Uniform-beta-mixture theta has incompatible ambient dimension.")
  }
  if (length(weight_uniform) != 1L || !is.finite(weight_uniform) ||
      weight_uniform <= 0 || weight_uniform >= 1) {
    stop("weight_uniform must be a finite scalar in (0, 1).")
  }
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 ||
      length(beta) != 1L || !is.finite(beta) || beta <= 0) {
    stop("Uniform-beta-mixture shape parameters must be finite and strictly ",
         "positive.")
  }
  list(mu = mu, weight_uniform = weight_uniform, alpha = alpha, beta = beta,
       ambient_dim = 3L)
}

# Parameter list with mu as a unit vector; the fit, the starts and the
# objective build theta through it
uniform_beta_mixture_pars <- function(mu, weight_uniform, alpha, beta) {
  list(
    mu = mu / sqrt(sum(mu^2)),
    weight_uniform = weight_uniform,
    alpha = alpha,
    beta = beta,
    ambient_dim = 3L
  )
}
# Log-density of y = (mu'x + 1) / 2
uniform_beta_mixture_log_density_y <- function(
  y,
  weight_uniform,
  alpha,
  beta
) {
  y <- rotational_clamp_unit_interval(y, eps = 1e-12)
  rotational_logsumexp2(
    log(weight_uniform),
    log1p(-weight_uniform) + dbeta(y, shape1 = alpha, shape2 = beta,
                                          log = TRUE)
  )
}
# Starts from the directions of the resultant, the extreme eigenvectors of the
# weighted covariance and e3, each with the beta component fitted by moments
# to the upper part of y = (mu'x + 1) / 2 at several splits
uniform_beta_mixture_start_thetas_s2 <- function(x, prob_weights,
                                                 theta_start = NULL) {
  out <- list()
  if (!is.null(theta_start)) {
    out[[1L]] <- normalize_uniform_beta_mixture_theta(theta_start)
  }

  center <- colSums(x * prob_weights)
  eig <- eigen(crossprod(sweep(x, 2L, center) * sqrt(prob_weights)),
               symmetric = TRUE)
  tried <- list()
  for (mu0 in list(center, eig$vectors[, which.max(eig$values)],
                   eig$vectors[, which.min(eig$values)], c(0, 0, 1))) {
    mu0 <- rotational_unit_vector_fallback(mu0)
    # Skip a direction already tried, up to its sign
    if (any(vapply(tried, function(mu) {
      min(max(abs(mu0 - mu)), max(abs(mu0 + mu))) <= 1e-8
    }, logical(1L)))) {
      next
    }
    tried[[length(tried) + 1L]] <- mu0
    y <- rotational_clamp_unit_interval((as.numeric(x %*% mu0) + 1) / 2,
                                        eps = 1e-8)
    ord <- order(y)
    cum_weights <- cumsum(prob_weights[ord])
    for (split_prob in c(0.15, 0.25, 0.35, 0.5)) {
      # The beta component takes y above its weighted split_prob-quantile
      beta_group <- y > y[ord][[which(
        cum_weights >= split_prob * cum_weights[[length(cum_weights)]])[[1L]]]]
      weight_uniform0 <- sum(prob_weights[!beta_group])
      if (all(beta_group) || !any(beta_group) || weight_uniform0 <= 1e-6 ||
          weight_uniform0 >= 1 - 1e-6) {
        next
      }

      w_beta <- prob_weights[beta_group]
      w_beta <- normalize_probability_weights(w_beta / sum(w_beta))
      m <- min(max(sum(w_beta * y[beta_group]), 1e-4), 1 - 1e-4)
      shapes <- beta_moment_match(m, sum(w_beta * (y[beta_group] - m)^2),
                                  1e-3, 1e4, 1e4)
      out[[length(out) + 1L]] <- uniform_beta_mixture_pars(
        mu0, weight_uniform0, shapes$alpha, shapes$beta)
    }
  }

  if (length(out) == 0L) {
    out[[1L]] <- uniform_beta_mixture_pars(c(0, 0, 1), 0.2, 8, 2)
  }

  out
}
# Weight in [0.01, 0.99], shapes in [0.05, 1000] and mu the direction of
# par[4:6] (e3 if it vanishes)
uniform_beta_mixture_unpack_par <- function(par) {
  values <- rotational_unpack_weight_shapes(par[1:3], shape_lower = 0.05)
  uniform_beta_mixture_pars(rotational_unit_vector_fallback(par[4:6]),
                            values[[1L]], values[[2L]], values[[3L]])
}
# A refit with a start (the observed estimate) first runs a short
# optimization from that start alone, and the multistart led by it only if
# this does not converge.
uniform_beta_mixture_mle_s2_weighted <- function(x, weights = NULL, control = list(),
                                warm_start = !is.null(weights) &&
                                  !is.null(control$theta_start)) {
  prob_weights <- probability_weights(weights, nrow(x))
  # The starts and the log-likelihood normalize the weights once more
  loglik_weights <- normalize_probability_weights(prob_weights)

  candidate_thetas <- if (warm_start) {
    list(normalize_uniform_beta_mixture_theta(control$theta_start))
  } else {
    uniform_beta_mixture_start_thetas_s2(x, loglik_weights,
                                         control$theta_start)
  }

  objective <- penalized(function(par) {
    theta <- uniform_beta_mixture_unpack_par(par)
    # Normalized once more: the optimizer path depends on its last bits
    mu <- theta$mu / sqrt(sum(theta$mu^2))
    -sum(loglik_weights * uniform_beta_mixture_log_density_y(
      (as.numeric(x %*% mu) + 1) / 2, theta$weight_uniform, theta$alpha,
      theta$beta))
  })

  optim_control <- control[["optim"]] %||% if (warm_start) {
    list(maxit = 80L, reltol = 1e-6)
  } else {
    list(maxit = 400L, reltol = 1e-9)
  }
  starts <- lapply(head(candidate_thetas, 12L), function(theta) {
    c(rotational_pack_weight_shapes(theta$weight_uniform,
                                    c(theta$alpha, theta$beta)),
      theta$mu / sqrt(sum(theta$mu^2)))
  })
  selection <- optim_multistart(starts, objective, method = "BFGS",
                                control = optim_control)

  if (warm_start &&
      (is.null(selection) || selection$fit$convergence != 0L)) {
    control$optim <- optim_control
    return(uniform_beta_mixture_mle_s2_weighted(
      x = x,
      weights = prob_weights,
      control = control,
      warm_start = FALSE
    ))
  }

  if (is.null(selection)) {
    stop("Uniform-beta-mixture weighted MLE failed for all starting values.")
  }

  c(uniform_beta_mixture_unpack_par(selection$fit$par),
    list(opt = selection$fit))
}
r_sph_uniform_beta_mixture <- function(
  n,
  mu,
  weight_uniform,
  alpha,
  beta
) {
  n <- as.integer(n)
  theta <- uniform_beta_mixture_pars(mu, weight_uniform, alpha, beta)

  x <- matrix(0, nrow = n, ncol = 3L)
  uniform <- runif(n) <= theta$weight_uniform
  x[uniform, ] <- jp_uniform_sphere(n = sum(uniform), ambient_dim = 3L)
  z <- pmin(pmax(2 * rbeta(n - sum(uniform), theta$alpha, theta$beta) - 1, -1),
            1)
  x[!uniform, ] <- rotational_s2_points(z, runif(length(z), 0, 2 * pi),
                                        theta$mu)
  x
}

# At the poles r = 1 and r = -1 the profiles are the CDF of y = (mu'X + 1) / 2
uniform_beta_mixture_profile_rows <- function(x, r, theta, control) {
  out <- 1 - cpp_legendre_projection_cdf(
    x, r, uniform_beta_mixture_legendre_coefs(theta, control))
  cdf_y <- function(y) {
    uniform_beta_mixture_cdf_y(y, theta$weight_uniform, theta$alpha, theta$beta)
  }
  pole <- abs(r - 1) <= 1e-12
  out[pole, ] <- 1 - cdf_y((x[pole, , drop = FALSE] + 1) / 2)
  pole <- abs(r + 1) <= 1e-12
  out[pole, ] <- cdf_y((1 - x[pole, , drop = FALSE]) / 2)
  out
}
uniform_beta_mixture_cdf_y <- function(y, weight_uniform, alpha, beta) {
  y <- pmin(pmax(y, 0), 1)
  pmin(pmax(weight_uniform * y + (1 - weight_uniform) * pbeta(y, alpha, beta),
            0), 1)
}
# Legendre coefficients of the density of mu'X, truncated at
# control$profile_l_max, with the expectations of P_ell under the beta
# component by a Gauss-Jacobi rule of control$profile_quad_n nodes or more
uniform_beta_mixture_legendre_coefs <- function(theta, control) {
  l_max <- as.integer(control$profile_l_max %||% 150L)
  jacobi <- beta_mixture2_gauss_jacobi(
    max(as.integer(control$profile_quad_n %||% 100L),
        as.integer(ceiling((l_max + 1L) / 2))),
    alpha = theta$beta - 1,
    beta = theta$alpha - 1
  )
  beta_part <- as.numeric(crossprod(
    cpp_dp_legendre_matrix(jacobi$nodes, l_max = l_max), jacobi$weights))
  coeffs <- (1 - theta$weight_uniform) * (2 * (0:l_max) + 1) * beta_part

  if (any(!is.finite(coeffs))) {
    stop("Uniform-beta-mixture Legendre coefficient computation produced ",
         "nonfinite coefficients.")
  }

  coeffs[[1L]] <- 1
  coeffs
}
