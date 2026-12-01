gaussian_quadrature_settings <- function(control = list()) {
  positive_scalar <- function(name, default) {
    value <- control[[name]] %||% default
    if (!is_finite_numeric_scalar(value) || value <= 0) {
      stop(sprintf("`control$%s` must be positive and finite.", name))
    }
    value
  }
  positive_integer <- function(name, default) {
    value <- control[[name]] %||% default
    check_integer_argument(value, paste0("control$", name))
    as.integer(value)
  }
  list(
    algorithm = "joint_gil_pelaez_contrasts_nested_infinite_rule",
    abs_tol = positive_scalar("gaussian_quadrature_abs_tol", 1e-5),
    initial_upper = positive_scalar("gaussian_quadrature_initial_upper", 8),
    max_upper = positive_scalar("gaussian_quadrature_max_upper", 8192),
    max_intervals = positive_integer(
      "gaussian_quadrature_max_intervals",
      control$gaussian_quadrature_max_terms %||% 1000000L
    ),
    max_terms = positive_integer(
      "gaussian_quadrature_max_intervals",
      control$gaussian_quadrature_max_terms %||% 1000000L
    ),
    tail_consecutive = positive_integer(
      "gaussian_quadrature_tail_consecutive", 3L
    ),
    eigen_rel_tol = positive_scalar("gaussian_quadrature_eigen_rel_tol", 1e-12),
    clip_tol = positive_scalar("gaussian_quadrature_clip_tol", 1e-9)
  )
}
gaussian_joint_contrast_integrand <- function(u, y, a, delta, pairs,
                                               compute_derivative = TRUE,
                                               include_base = TRUE) {
  q <- length(a)
  first_moment <- sum(a * (1 + delta))
  if (u == 0) {
    base <- (y - first_moment) / pi
    if (!isTRUE(compute_derivative)) return(base)
    A <- matrix(rep(-2 * a / pi, each = length(y)), nrow = length(y))
    B <- matrix(0, length(y), q)
    C <- matrix(0, length(y), ncol(pairs))
    return(c(if (isTRUE(include_base)) base else numeric(), A, B, C))
  }
  denominator <- 1 - 2i * u * a
  log_phi <- sum(-0.5 * log(denominator) +
                   1i * u * a * delta / denominator)
  z <- exp(-1i * u * y + log_phi)
  d <- 1 / denominator - 1
  base <- -Im(z) / (pi * u)
  if (!isTRUE(compute_derivative)) return(base)
  A <- -Im(outer(z, d)) / (pi * u)
  B <- -Im(outer(z, d^2)) / (pi * u)
  C <- if (ncol(pairs)) {
    factors <- d[pairs[1L, ]] * d[pairs[2L, ]]
    -Im(outer(z, factors)) / (pi * u)
  } else matrix(0, length(y), 0L)
  c(if (isTRUE(include_base)) base else numeric(), A, B, C)
}
gaussian_joint_contrast_trapezoid <- function(upper, step, y, a, delta,
                                               pairs,
                                               compute_derivative = TRUE,
                                               include_base = TRUE) {
  number_steps <- as.integer(ceiling(upper / step))
  step <- upper / number_steps
  u <- seq.int(0, number_steps) * step
  weights <- rep(step, number_steps + 1L)
  weights[c(1L, number_steps + 1L)] <- step / 2
  positive <- seq.int(2L, number_steps + 1L)
  up <- u[positive]
  denominator <- outer(up, a, function(left, right) 1 - 2i * left * right)
  log_phi <- rowSums(-0.5 * log(denominator) +
                       1i * up * rep(a * delta, each = length(up)) /
                       denominator)
  z <- exp(-1i * outer(up, y) + log_phi)
  weighted_z <- z * (weights[positive] / (pi * up))
  first_moment <- sum(a * (1 + delta))
  base <- weights[[1L]] * (y - first_moment) / pi - colSums(Im(weighted_z))
  if (!isTRUE(compute_derivative)) {
    return(list(value = base, nodes = number_steps + 1L,
                step = step, upper = upper))
  }
  d <- 1 / denominator - 1
  q <- length(a); nt <- length(y)
  A <- B <- matrix(0, nt, q)
  for (i in seq_len(q)) {
    A[, i] <- -weights[[1L]] * 2 * a[[i]] / pi -
      colSums(Im(weighted_z * d[, i]))
    B[, i] <- -colSums(Im(weighted_z * d[, i]^2))
  }
  C <- matrix(0, nt, ncol(pairs))
  if (ncol(pairs)) for (k in seq_len(ncol(pairs))) {
    C[, k] <- -colSums(Im(
      weighted_z * d[, pairs[1L, k]] * d[, pairs[2L, k]]
    ))
  }
  list(value = c(if (isTRUE(include_base)) base else numeric(), A, B, C),
       nodes = number_steps + 1L,
       step = step, upper = upper)
}
tanh_sinh_rule <- function() {
  # Start with the full grid, then add only the odd points at each refinement.
  t_k <- function(k) {
    if (k == 1L) seq(3, 0, by = -0.5) else
      rev(seq(0.5 / 2^(k - 1), 3, by = 0.5 / 2^(k - 2)))
  }
  t <- lapply(1:7, t_k)
  list(nodes = lapply(t, function(t) tanh(pi / 2 * sinh(t))),
       weights = lapply(t, function(t)
         pi / 2 * cosh(t) / cosh(pi / 2 * sinh(t))^2))
}
gaussian_joint_contrast_quadinf <- function(fun, target) {
  rule <- tanh_sinh_rule()
  transformed <- function(node) {
    z <- (node + 1) / 2
    u <- z / (1 - z)
    2 / (1 - node)^2 * fun(u)
  }
  nodes <- rule$nodes[[1L]]; weights <- rule$weights[[1L]]
  value <- weights[[7L]] * transformed(nodes[[7L]])
  for (j in seq_len(6L)) {
    value <- value + weights[[j]] *
      (transformed(nodes[[j]]) + transformed(-nodes[[j]]))
  }
  h <- 0.5; value <- h * value
  evaluations <- 13L
  error <- rep(Inf, length(value))
  iteration <- 1L
  for (k in 2:7) {
    nodes <- rule$nodes[[k]]; weights <- rule$weights[[k]]
    increment <- numeric(length(value))
    for (j in seq_along(weights)) {
      increment <- increment + weights[[j]] *
        (transformed(nodes[[j]]) + transformed(-nodes[[j]]))
    }
    h <- h / 2
    refined <- h * increment + value / 2
    error <- abs(refined - value)
    value <- refined
    evaluations <- evaluations + 2L * length(weights)
    iteration <- k
    if (max(error / target) <= 1) break
  }
  if (max(error / target) > 1) {
    stop(sprintf(
      "Joint Gaussian infinite quadrature did not attain tolerance (scaled estimate %.3g).",
      max(error / target)
    ))
  }
  list(value = value, error = error, evaluations = evaluations,
       iterations = iteration)
}
gaussian_joint_contrast_trapezoid_refine <- function(y, a, delta, pairs,
                                                      target, settings,
                                                      compute_derivative) {
  frequency <- max(c(abs(y), sum(a * (1 + delta)), 1))
  step <- min(0.05, pi / (8 * frequency))
  upper <- settings$initial_upper
  evaluations <- 0L
  repeat {
    if (ceiling(upper / step) + 1L > settings$max_intervals) {
      stop(sprintf(
        "Joint Gaussian quadrature requires more than %d shared nodes.",
        settings$max_intervals
      ))
    }
    fine <- gaussian_joint_contrast_trapezoid(
      upper, step, y, a, delta, pairs, compute_derivative,
      include_base = FALSE
    )
    coarse <- gaussian_joint_contrast_trapezoid(
      upper, 2 * step, y, a, delta, pairs, compute_derivative,
      include_base = FALSE
    )
    half_domain <- gaussian_joint_contrast_trapezoid(
      upper / 2, step, y, a, delta, pairs, compute_derivative,
      include_base = FALSE
    )
    discretization <- abs(fine$value - coarse$value) / 3
    truncation <- 2 * abs(fine$value - half_domain$value)
    error <- discretization + truncation
    evaluations <- evaluations + fine$nodes + coarse$nodes + half_domain$nodes
    if (max(error / target) <= 1) break
    if (max(discretization / target) > 0.5) step <- step / 2
    if (max(truncation / target) > 0.5) upper <- 2 * upper
    if (upper > settings$max_upper) {
      stop(sprintf(
        "Joint Gaussian quadrature did not attain tolerance by u=%g (scaled estimate %.3g).",
        settings$max_upper, max(error / target)
      ))
    }
  }
  list(value = fine$value, error = error, evaluations = evaluations,
       iterations = NA_integer_, nodes = fine$nodes, upper = upper,
       step = fine$step,
       estimator = "Richardson_plus_successive_truncation_difference")
}
gaussian_univariate_ball_profile <- function(omega, mu, variance, t_values) {
  sd_value <- sqrt(variance)
  finite_positive <- is.finite(t_values) & t_values > 0
  F_value <- gradient_mu <- gradient_sigma <- numeric(length(t_values))
  F_value[is.infinite(t_values) & t_values > 0] <- 1
  if (any(finite_positive)) {
    upper <- (omega + t_values[finite_positive] - mu) / sd_value
    lower <- (omega - t_values[finite_positive] - mu) / sd_value
    phi_upper <- stats::dnorm(upper)
    phi_lower <- stats::dnorm(lower)
    F_value[finite_positive] <- stats::pnorm(upper) - stats::pnorm(lower)
    gradient_mu[finite_positive] <- (phi_lower - phi_upper) / sd_value
    gradient_sigma[finite_positive] <-
      (lower * phi_lower - upper * phi_upper) / (2 * variance)
  }
  list(F = F_value, derivative = cbind(gradient_mu, gradient_sigma),
       gradient_mu = matrix(gradient_mu, ncol = 1L),
       gradient_vech_sigma = matrix(gradient_sigma, ncol = 1L),
       hessian_nu = array(2 * gradient_sigma, c(1L, 1L, length(t_values))))
}
gaussian_ball_profile_quadrature <- function(omega, mu, Sigma, t_values,
                                             control = list(), spectral = NULL,
                                             compute_derivative = TRUE) {
  omega <- as.numeric(omega); mu <- as.numeric(mu)
  Sigma <- 0.5 * (as.matrix(Sigma) + t(as.matrix(Sigma)))
  t_values <- as.numeric(t_values); q <- length(mu)
  if (length(omega) != q || !identical(dim(Sigma), c(q, q)) ||
      any(!is.finite(c(omega, mu, Sigma))) || any(is.na(t_values))) {
    stop("Invalid input to Gaussian quadrature.")
  }
  settings <- gaussian_quadrature_settings(control)
  spectral <- spectral %||% eigen(Sigma, symmetric = TRUE)
  lambda <- as.numeric(spectral$values); U <- as.matrix(spectral$vectors)
  if (max(lambda) <= 0 || min(lambda) <= settings$eigen_rel_tol * max(lambda)) {
    stop("Gaussian quadrature requires a positive-definite covariance above the relative eigenvalue floor.")
  }
  nu <- drop(crossprod(U, mu - omega)); delta <- nu^2 / lambda
  if (q == 1L) {
    answer <- gaussian_univariate_ball_profile(omega, mu, Sigma[[1L]], t_values)
    answer$nu <- nu; answer$lambda <- lambda; answer$eigenvectors <- U
    answer$delta <- delta
    answer$diagnostics <- list(
      algorithm = "univariate_closed_form", abs_tol = settings$abs_tol,
      residual_error_estimate = 0, propagated_error_estimate = 0,
      terms_used = 0L,
      evaluations = 0L, upper_limit = Inf,
      condition_number = 1, eigen_rel_tol = settings$eigen_rel_tol,
      clip_tol = settings$clip_tol
    )
    answer$coefficient_table <- NULL
    return(answer)
  }

  finite_positive <- is.finite(t_values) & t_values > 0
  n_t <- length(t_values)
  F_value <- numeric(n_t); F_value[is.infinite(t_values) & t_values > 0] <- 1
  gradient_mu <- matrix(0, n_t, q)
  gradient_sigma <- matrix(0, n_t, q * (q + 1L) / 2L)
  hessian_nu <- array(0, c(q, q, n_t))
  diagnostics <- list(algorithm = settings$algorithm, abs_tol = settings$abs_tol,
                      residual_error_estimate = 0,
                      propagated_error_estimate = 0,
                      terms_used = 0L, evaluations = 0L, upper_limit = 0)
  if (any(finite_positive)) {
    radii <- t_values[finite_positive]
    density_bound <- (2 * pi)^(-q / 2) / sqrt(prod(lambda))
    probability_bound <- pi^(q / 2) / gamma(q / 2 + 1) *
      radii^q * density_bound
    inverse_norm <- 1 / min(lambda)
    displacement <- sqrt(sum((mu - omega)^2)) + radii
    score_mu_bound <- inverse_norm * displacement
    score_sigma_bound <- inverse_norm^2 *
      (displacement^2 + sqrt(sum(Sigma^2)))
    output_bound <- probability_bound *
      pmax(1, score_mu_bound, score_sigma_bound)
    negligible_local <- output_bound <= settings$abs_tol / 4
    negligible <- which(finite_positive)[negligible_local]
    finite_positive[negligible] <- FALSE
    diagnostics$small_ball_analytic_bound <- if (length(negligible)) {
      max(output_bound[negligible_local])
    } else 0
  }
  if (any(finite_positive)) {
    scale <- max(lambda); a <- lambda / scale
    y <- t_values[finite_positive]^2 / scale
    if (!exists("mvnormal_quadform_cdf", mode = "function")) {
      stop("Gaussian quadrature requires the shared MVN quadratic-form CDF engine.")
    }
    F_value[finite_positive] <- mvnormal_quadform_cdf(
      q = t_values[finite_positive]^2,
      lambda = lambda,
      h = rep.int(1, q),
      delta = delta,
      control = control
    )
    diagnostics$profile_cdf_algorithm <- "mvnormal_quadform_cdf"
    if (!isTRUE(compute_derivative)) {
      diagnostics$condition_number <- max(lambda) / min(lambda)
      diagnostics$eigen_rel_tol <- settings$eigen_rel_tol
      diagnostics$clip_tol <- settings$clip_tol
      return(list(
        F = F_value,
        derivative = cbind(gradient_mu, gradient_sigma),
        gradient_mu = gradient_mu,
        gradient_vech_sigma = gradient_sigma,
        hessian_nu = hessian_nu,
        nu = nu, lambda = lambda, eigenvectors = U, delta = delta,
        diagnostics = diagnostics, coefficient_table = NULL
      ))
    }
    pairs <- if (q >= 2L) utils::combn(q, 2L) else matrix(integer(), 2L, 0L)
    nt <- length(y); np <- ncol(pairs)
    if (isTRUE(compute_derivative)) {
      amplification_A <- pmax(abs(nu / lambda), 1 / lambda)
      amplification_B <- pmax(1, nu^2 / lambda^2)
      amplification_C <- if (np) abs(nu[pairs[1L, ]] * nu[pairs[2L, ]] /
                                        (lambda[pairs[1L, ]] * lambda[pairs[2L, ]])) else numeric()
      amplification <- c(rep(amplification_A, each = nt),
                         rep(amplification_B, each = nt),
                         rep(pmax(1, amplification_C), each = nt))
    } else {
      amplification <- rep(1, nt)
    }
    target <- settings$abs_tol / pmax(1, amplification)
    integrand <- function(u) gaussian_joint_contrast_integrand(
      u, y, a, delta, pairs, compute_derivative, include_base = FALSE
    )
    infinite_attempt <- tryCatch(
      gaussian_joint_contrast_quadinf(integrand, target),
      error = function(error) error
    )
    if (inherits(infinite_attempt, "error")) {
      integral <- gaussian_joint_contrast_trapezoid_refine(
        y, a, delta, pairs, target, settings, compute_derivative
      )
      diagnostics$algorithm <-
        "joint_gil_pelaez_contrasts_shared_trapezoid"
      diagnostics$primary_attempt_error <- conditionMessage(infinite_attempt)
    } else {
      integral <- infinite_attempt
      integral$nodes <- integral$evaluations
      integral$upper <- Inf
      integral$step <- NA_real_
      integral$estimator <- "successive_nested_infinite_rule_difference"
    }
    total <- integral$value
    total_error <- integral$error
    diagnostics$evaluations <- integral$evaluations
    diagnostics$terms_used <- integral$evaluations
    diagnostics$residual_error_estimate <- max(total_error)
    diagnostics$propagated_error_estimate <-
      max(total_error * amplification)
    diagnostics$upper_limit <- integral$upper
    diagnostics$step <- integral$step
    diagnostics$iterations <- integral$iterations
    diagnostics$error_estimator <- integral$estimator
    diagnostics$infinite_interval_transform <- if (is.infinite(integral$upper)) {
      "u=z/(1-z)"
    } else NA_character_
    offset <- 0L
    take <- function(number) {
      index <- offset + seq_len(number); offset <<- offset + number; total[index]
    }
    A <- matrix(take(nt * q), nt, q)
    B <- matrix(take(nt * q), nt, q)
    C <- if (np) matrix(take(nt * np), nt, np) else matrix(0, nt, 0L)
    rows <- which(finite_positive)
    if (isTRUE(compute_derivative)) for (r in seq_len(nt)) {
      g <- (nu / lambda) * A[r, ]
      H <- matrix(0, q, q)
      diag(H) <- A[r, ] / lambda + (nu^2 / lambda^2) * B[r, ]
      if (np) for (k in seq_len(np)) {
        i <- pairs[1L, k]; j <- pairs[2L, k]
        H[i, j] <- H[j, i] <-
          nu[[i]] * nu[[j]] / (lambda[[i]] * lambda[[j]]) * C[r, k]
      }
      gradient_mu[rows[[r]], ] <- drop(U %*% g)
      K <- 0.5 * U %*% H %*% t(U)
      gradient_sigma[rows[[r]], ] <- fast_multiplier_sym_score_to_vech(K)
      hessian_nu[, , rows[[r]]] <- H
    }
  }
  diagnostics$condition_number <- max(lambda) / min(lambda)
  diagnostics$eigen_rel_tol <- settings$eigen_rel_tol
  diagnostics$clip_tol <- settings$clip_tol
  list(F = F_value, derivative = cbind(gradient_mu, gradient_sigma),
       gradient_mu = gradient_mu, gradient_vech_sigma = gradient_sigma,
       hessian_nu = hessian_nu, nu = nu, lambda = lambda,
       eigenvectors = U, delta = delta, diagnostics = diagnostics,
       coefficient_table = NULL)
}
gaussian_fast_quadrature_tables <- function(data_centers,
                                            ks_centers,
                                            ks_prep,
                                            cvm_prep,
                                            observed_distance_matrix = NULL,
                                            evaluator) {
  data_centers <- as.matrix(data_centers)
  ks_centers <- if (is.null(ks_centers)) NULL else as.matrix(ks_centers)
  diagnostics <- new.env(parent = emptyenv())
  diagnostics$calls <- 0L
  diagnostics$max_terms <- 0L
  diagnostics$max_residual <- 0
  diagnostics$max_condition_number <- 0
  diagnostics$max_propagated_error <- 0
  diagnostics$max_upper_limit <- 0
  diagnostics$max_evaluations <- 0L
  diagnostics$algorithms <- character()

  evaluate_derivative <- function(center, thresholds) {
    result <- evaluator(center, thresholds)
    diagnostics$calls <- diagnostics$calls + 1L
    diagnostics$algorithms <- unique(c(
      diagnostics$algorithms, result$diagnostics$algorithm
    ))
    diagnostics$max_terms <- max(
      diagnostics$max_terms, result$diagnostics$terms_used
    )
    diagnostics$max_residual <- max(
      diagnostics$max_residual,
      result$diagnostics$residual_error_estimate
    )
    diagnostics$max_condition_number <- max(
      diagnostics$max_condition_number,
      result$diagnostics$condition_number
    )
    diagnostics$max_propagated_error <- max(
      diagnostics$max_propagated_error,
      result$diagnostics$propagated_error_estimate %||% 0
    )
    diagnostics$max_upper_limit <- max(
      diagnostics$max_upper_limit,
      result$diagnostics$upper_limit %||% 0
    )
    diagnostics$max_evaluations <- max(
      diagnostics$max_evaluations,
      result$diagnostics$evaluations %||% 0L
    )
    result$derivative
  }

  D_ks <- if (is.null(ks_prep)) {
    NULL
  } else if (identical(
    ks_prep$ks_grid_mode %||% "fixed",
    "sample_points_unique_distances"
  )) {
    list(
      mode = "sample_points_unique_distances",
      derivative_sorted = profile_derivative_stack_centers(
        centers = ks_centers,
        thresholds = ks_prep$sorted_distance_matrix,
        evaluator = evaluate_derivative
      )
    )
  } else {
    do.call(rbind, lapply(seq_len(nrow(ks_centers)), function(i) {
      evaluate_derivative(ks_centers[i, ], ks_prep$t_grid)
    }))
  }

  D_cvm <- if (is.null(cvm_prep)) {
    NULL
  } else if (isTRUE(cvm_prep$shared_with_ks) &&
             is.list(D_ks) && !is.null(D_ks$derivative_sorted)) {
    list(
      mode = "sample_points_unique_distances_sorted_rows",
      derivative_sorted = D_ks$derivative_sorted,
      shared_with_ks = TRUE
    )
  } else if (isTRUE(cvm_prep$light) &&
             !is.null(cvm_prep$sorted_distance_matrix)) {
    list(
      mode = "sample_points_unique_distances_sorted_rows",
      derivative_sorted = profile_derivative_stack_centers(
        centers = data_centers,
        thresholds = cvm_prep$sorted_distance_matrix,
        evaluator = evaluate_derivative
      )
    )
  } else {
    if (is.null(observed_distance_matrix)) {
      stop("Dense Gaussian CvM quadrature requires observed distances.")
    }
    profile_derivative_stack_centers(
      centers = data_centers,
      thresholds = observed_distance_matrix,
      evaluator = evaluate_derivative
    )
  }
  list(
    D_ks = D_ks,
    D_cvm = D_cvm,
    diagnostics = list(
      center_evaluations = diagnostics$calls,
      max_terms_used = diagnostics$max_terms,
      max_residual_error_estimate = diagnostics$max_residual,
      max_condition_number = diagnostics$max_condition_number,
      max_propagated_error_estimate = diagnostics$max_propagated_error,
      max_upper_limit = diagnostics$max_upper_limit,
      max_evaluations = diagnostics$max_evaluations,
      algorithms_effective = diagnostics$algorithms
    )
  )
}

fast_multiplier_vech <- function(mat) {
  mat <- as.matrix(mat)
  mat[lower.tri(mat, diag = TRUE)]
}
fast_multiplier_ivech <- function(values, dim_size) {
  dim_size <- as.integer(dim_size)
  values <- as.numeric(values)
  expected <- dim_size * (dim_size + 1L) / 2L
  if (length(values) != expected) {
    stop("`values` has incompatible length for the requested symmetric dimension.")
  }

  out <- matrix(0, nrow = dim_size, ncol = dim_size)
  out[lower.tri(out, diag = TRUE)] <- values
  out[upper.tri(out)] <- t(out)[upper.tri(out)]
  out
}
fast_multiplier_sym_score_to_vech <- function(mat) {
  mat <- as.matrix(mat)
  idx <- which(lower.tri(mat, diag = TRUE), arr.ind = TRUE)
  out <- numeric(nrow(idx))
  for (i in seq_len(nrow(idx))) {
    row_idx <- idx[i, 1L]
    col_idx <- idx[i, 2L]
    factor <- if (row_idx == col_idx) 1 else 2
    out[[i]] <- factor * mat[row_idx, col_idx]
  }
  out
}
fast_multiplier_duplication_matrix <- function(dim_size) {
  dim_size <- as.integer(dim_size)
  if (length(dim_size) != 1L || !is.finite(dim_size) || dim_size < 1L) {
    stop("`dim_size` must be a positive integer.")
  }
  template <- matrix(0, dim_size, dim_size)
  index <- which(lower.tri(template, diag = TRUE), arr.ind = TRUE)
  D <- matrix(0, nrow = dim_size^2, ncol = nrow(index))
  for (column in seq_len(nrow(index))) {
    i <- index[column, 1L]
    j <- index[column, 2L]
    D[i + (j - 1L) * dim_size, column] <- 1
    if (i != j) D[j + (i - 1L) * dim_size, column] <- 1
  }
  D
}
gaussian_score_matrix_vech <- function(x,
                                       mu,
                                       Sigma,
                                       unknown_param = "both") {
  x <- as.matrix(x)
  mu <- as.numeric(mu)
  Sigma <- as.matrix(Sigma)
  q <- length(mu)
  if (ncol(x) != q || !identical(dim(Sigma), c(q, q)) ||
      any(!is.finite(c(x, mu, Sigma)))) {
    stop("Gaussian score inputs have incompatible dimensions or non-finite values.")
  }
  unknown_param <- tolower(as.character(unknown_param %||% "both"))
  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported Gaussian unknown-parameter specification.")
  }
  Sigma_inv <- solve(0.5 * (Sigma + t(Sigma)))
  centered <- sweep(x, 2L, mu, FUN = "-")
  score_mu <- centered %*% Sigma_inv
  transformed <- score_mu
  index <- which(lower.tri(Sigma, diag = TRUE), arr.ind = TRUE)
  score_sigma <- vapply(seq_len(nrow(index)), function(k) {
    i <- index[k, 1L]
    j <- index[k, 2L]
    symmetry_factor <- if (i == j) 1 else 2
    0.5 * symmetry_factor * (
      transformed[, i] * transformed[, j] - Sigma_inv[i, j]
    )
  }, numeric(nrow(x)))
  if (is.null(dim(score_sigma))) {
    score_sigma <- matrix(score_sigma, nrow = nrow(x))
  }
  switch(
    unknown_param,
    mu = score_mu,
    sigma = score_sigma,
    both = cbind(score_mu, score_sigma)
  )
}
gaussian_fisher_information_vech <- function(Sigma,
                                              unknown_param = "both") {
  Sigma <- as.matrix(Sigma)
  q <- nrow(Sigma)
  if (!identical(dim(Sigma), c(q, q)) || any(!is.finite(Sigma))) {
    stop("`Sigma` must be a finite square matrix.")
  }
  unknown_param <- tolower(as.character(unknown_param %||% "both"))
  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported Gaussian unknown-parameter specification.")
  }
  Sigma_inv <- solve(0.5 * (Sigma + t(Sigma)))
  D <- fast_multiplier_duplication_matrix(q)
  information_sigma <- 0.5 * crossprod(
    D,
    kronecker(Sigma_inv, Sigma_inv) %*% D
  )
  switch(
    unknown_param,
    mu = Sigma_inv,
    sigma = information_sigma,
    both = {
      output <- matrix(0, q + ncol(D), q + ncol(D))
      output[seq_len(q), seq_len(q)] <- Sigma_inv
      sigma_index <- q + seq_len(ncol(D))
      output[sigma_index, sigma_index] <- information_sigma
      output
    }
  )
}
gaussian_mle_influence_matrix_vech <- function(x,
                                                mu,
                                                Sigma,
                                                unknown_param = "both") {
  score <- gaussian_score_matrix_vech(x, mu, Sigma, unknown_param)
  information <- gaussian_fisher_information_vech(Sigma, unknown_param)
  score %*% solve(information)
}
fast_multiplier_gaussian_influence_covariance <- function(Sigma,
                                                           unknown_param = "both") {
  Sigma <- as.matrix(Sigma)
  d <- nrow(Sigma)
  if (!identical(dim(Sigma), c(d, d)) || any(!is.finite(Sigma))) {
    stop("`Sigma` must be a finite square matrix.")
  }
  unknown_param <- tolower(as.character(unknown_param %||% "both"))
  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported Gaussian unknown-parameter specification.")
  }
  idx <- which(lower.tri(Sigma, diag = TRUE), arr.ind = TRUE)
  p_sigma <- nrow(idx)
  covariance_sigma <- matrix(0, p_sigma, p_sigma)
  for (a in seq_len(p_sigma)) {
    i <- idx[a, 1L]
    j <- idx[a, 2L]
    for (b in seq_len(p_sigma)) {
      k <- idx[b, 1L]
      ell <- idx[b, 2L]
      covariance_sigma[a, b] <-
        Sigma[i, k] * Sigma[j, ell] + Sigma[i, ell] * Sigma[j, k]
    }
  }
  switch(
    unknown_param,
    mu = Sigma,
    sigma = covariance_sigma,
    both = {
      out <- matrix(0, d + p_sigma, d + p_sigma)
      out[seq_len(d), seq_len(d)] <- Sigma
      out[d + seq_len(p_sigma), d + seq_len(p_sigma)] <- covariance_sigma
      out
    }
  )
}
fast_multiplier_gaussian_paper_vhat <- function(Sigma,
                                                 unknown_param = "both") {
  -solve(fast_multiplier_gaussian_influence_covariance(
    Sigma = Sigma,
    unknown_param = unknown_param
  ))
}
