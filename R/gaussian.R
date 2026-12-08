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
    max_intervals = positive_integer("gaussian_quadrature_max_intervals",
                                     1000000L),
    max_terms = positive_integer("gaussian_quadrature_max_intervals", 1000000L),
    tail_consecutive = positive_integer("gaussian_quadrature_tail_consecutive",
                                        3L),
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
  log_phi <- sum(-0.5 * log(denominator) + 1i * u * a * delta / denominator)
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
gaussian_joint_contrast_trapezoid <- function(upper, step, y, a, delta, pairs,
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
  q <- length(a)
  nt <- length(y)
  A <- B <- matrix(0, nt, q)
  for (i in seq_len(q)) {
    A[, i] <- -weights[[1L]] * 2 * a[[i]] / pi -
      colSums(Im(weighted_z * d[, i]))
    B[, i] <- -colSums(Im(weighted_z * d[, i]^2))
  }
  C <- matrix(0, nt, ncol(pairs))
  if (ncol(pairs)) for (k in seq_len(ncol(pairs))) {
    C[, k] <- -colSums(Im(weighted_z * d[, pairs[1L, k]] * d[, pairs[2L, k]]))
  }
  list(value = c(if (isTRUE(include_base)) base else numeric(), A, B, C),
       nodes = number_steps + 1L, step = step, upper = upper)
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
  nodes <- rule$nodes[[1L]]
  weights <- rule$weights[[1L]]
  value <- weights[[7L]] * transformed(nodes[[7L]])
  for (j in seq_len(6L)) {
    value <- value + weights[[j]] *
      (transformed(nodes[[j]]) + transformed(-nodes[[j]]))
  }
  h <- 0.5
  value <- h * value
  evaluations <- 13L
  error <- rep(Inf, length(value))
  iteration <- 1L
  for (k in 2:7) {
    nodes <- rule$nodes[[k]]
    weights <- rule$weights[[k]]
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
    fine <- gaussian_joint_contrast_trapezoid(upper, step, y, a, delta, pairs,
                                              compute_derivative,
                                              include_base = FALSE)
    coarse <- gaussian_joint_contrast_trapezoid(upper, 2 * step, y, a, delta,
                                                pairs, compute_derivative,
                                                include_base = FALSE)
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
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  Sigma <- 0.5 * (as.matrix(Sigma) + t(as.matrix(Sigma)))
  t_values <- as.numeric(t_values)
  q <- length(mu)
  if (length(omega) != q || !identical(dim(Sigma), c(q, q)) ||
      any(!is.finite(c(omega, mu, Sigma))) || any(is.na(t_values))) {
    stop("Invalid input to Gaussian quadrature.")
  }
  settings <- gaussian_quadrature_settings(control)
  spectral <- spectral %||% eigen(Sigma, symmetric = TRUE)
  lambda <- as.numeric(spectral$values)
  U <- as.matrix(spectral$vectors)
  if (max(lambda) <= 0 || min(lambda) <= settings$eigen_rel_tol * max(lambda)) {
    stop("Gaussian quadrature requires a positive-definite covariance above ",
         "the relative eigenvalue floor.")
  }
  nu <- drop(crossprod(U, mu - omega))
  delta <- nu^2 / lambda
  if (q == 1L) {
    answer <- gaussian_univariate_ball_profile(omega, mu, Sigma[[1L]], t_values)
    answer$nu <- nu
    answer$lambda <- lambda
    answer$eigenvectors <- U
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
  F_value <- numeric(n_t)
  F_value[is.infinite(t_values) & t_values > 0] <- 1
  gradient_mu <- matrix(0, n_t, q)
  gradient_sigma <- matrix(0, n_t, q * (q + 1L) / 2L)
  hessian_nu <- array(0, c(q, q, n_t))
  diagnostics <- list(algorithm = settings$algorithm,
                      abs_tol = settings$abs_tol, residual_error_estimate = 0,
                      propagated_error_estimate = 0, terms_used = 0L,
                      evaluations = 0L, upper_limit = 0)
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
    scale <- max(lambda)
    a <- lambda / scale
    y <- t_values[finite_positive]^2 / scale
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
      return(list(F = F_value, derivative = cbind(gradient_mu, gradient_sigma),
                  gradient_mu = gradient_mu,
                  gradient_vech_sigma = gradient_sigma, hessian_nu = hessian_nu,
                  nu = nu, lambda = lambda, eigenvectors = U, delta = delta,
                  diagnostics = diagnostics, coefficient_table = NULL))
    }
    pairs <- if (q >= 2L) utils::combn(q, 2L) else matrix(integer(), 2L, 0L)
    nt <- length(y)
    np <- ncol(pairs)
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
      index <- offset + seq_len(number)
      offset <<- offset + number
      total[index]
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
        i <- pairs[1L, k]
        j <- pairs[2L, k]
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
       hessian_nu = hessian_nu, nu = nu, lambda = lambda, eigenvectors = U,
       delta = delta, diagnostics = diagnostics, coefficient_table = NULL)
}
gaussian_fast_quadrature_tables <- function(data_centers, ks_centers, ks_prep,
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
    diagnostics$algorithms <- unique(c(diagnostics$algorithms,
                                       result$diagnostics$algorithm))
    diagnostics$max_terms <- max(diagnostics$max_terms,
                                 result$diagnostics$terms_used)
    diagnostics$max_residual <- max(diagnostics$max_residual,
                                    result$diagnostics$residual_error_estimate)
    diagnostics$max_condition_number <- max(diagnostics$max_condition_number,
                                            result$diagnostics$condition_number)
    diagnostics$max_propagated_error <- max(
      diagnostics$max_propagated_error,
      result$diagnostics$propagated_error_estimate %||% 0
    )
    diagnostics$max_upper_limit <- max(diagnostics$max_upper_limit,
                                       result$diagnostics$upper_limit %||% 0)
    diagnostics$max_evaluations <- max(diagnostics$max_evaluations,
                                       result$diagnostics$evaluations %||% 0L)
    result$derivative
  }

  tables <- stack_deterministic_profile_derivatives(
    ks_prep, cvm_prep, ks_centers,
    data_centers, evaluate_derivative,
    if (is.null(observed_distance_matrix)) {
      stop("Dense Gaussian CvM quadrature requires observed distances.")
    } else observed_distance_matrix
  )
  D_ks <- tables$D_ks
  D_cvm <- tables$D_cvm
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
gaussian_score_matrix_vech <- function(x, mu, Sigma, unknown_param = "both") {
  x <- as.matrix(x)
  mu <- as.numeric(mu)
  Sigma <- as.matrix(Sigma)
  q <- length(mu)
  if (ncol(x) != q || !identical(dim(Sigma), c(q, q)) ||
      any(!is.finite(c(x, mu, Sigma)))) {
    stop("Gaussian score inputs have incompatible dimensions or non-finite ",
         "values.")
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
  switch(unknown_param, mu = score_mu, sigma = score_sigma,
         both = cbind(score_mu, score_sigma))
}
gaussian_fisher_information_vech <- function(Sigma, unknown_param = "both") {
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
  information_sigma <- 0.5 * crossprod(D, kronecker(Sigma_inv, Sigma_inv) %*% D)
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
gaussian_mle_influence_matrix_vech <- function(x, mu, Sigma,
                                               unknown_param = "both") {
  score <- gaussian_score_matrix_vech(x, mu, Sigma, unknown_param)
  information <- gaussian_fisher_information_vech(Sigma, unknown_param)
  score %*% solve(information)
}


mvnormal_quadform_control <- function(control, name, default,
                                      aliases = character()) {
  keys <- c(paste0("mvnormal_quadform_", name), aliases)
  for (key in keys) {
    value <- control[[key]]
    if (!is.null(value)) return(value)
  }
  default
}
mvnormal_quadform_with_label <- function(control, label) {
  if (is.null(control$mvnormal_quadform_mc_label) &&
      is.null(control$logistic_gaussian_quadform_mc_label)) {
    control$mvnormal_quadform_mc_label <- label
  }
  control
}
mvnormal_quadform_validate_scalar <- function(value, name, lower = 0,
                                              upper = Inf, integer = FALSE) {
  if (integer) {
    check_integer_argument(value, name, lower = lower + 1)
    return(as.integer(value))
  }
  if (!is_finite_numeric_scalar(value) || value <= lower || value >= upper) {
    stop("`", name, "` must be a finite number in (", lower, ", ", upper, ").",
         call. = FALSE)
  }
  value
}
mvnormal_quadform_settings <- function(control = list()) {
  method <- mvnormal_quadform_control(
    control, "method", "auto", aliases = "logistic_gaussian_quadform_method"
  )
  check_selector(method, "mvnormal_quadform_method",
                 c("auto", "farebrother", "imhof", "davies", "hbe"))
  method <- tolower(method)

  batch_names <- c("mvnormal_quadform_mc_batch_size",
                   "logistic_gaussian_quadform_mc_batch_size")
  for (name in batch_names) {
    if (!is.null(control[[name]])) check_integer_argument(control[[name]], name)
  }

  settings <- list(
    method = method,
    condition_threshold = mvnormal_quadform_validate_scalar(
      mvnormal_quadform_control(
        control, "condition_threshold", 1e4,
        aliases = c("mvnormal_quadform_cond_threshold",
                    "logistic_gaussian_ill_conditioned_cond_threshold")
      ), "mvnormal_quadform_condition_threshold"
    ),
    log_a0_threshold = mvnormal_quadform_validate_scalar(mvnormal_quadform_control(
      control, "log_a0_threshold", log(.Machine$double.xmin),
      aliases = "logistic_gaussian_quadform_log_a0_threshold"
    ), "mvnormal_quadform_log_a0_threshold", lower = -Inf),
    farebrother_eps = mvnormal_quadform_validate_scalar(
      mvnormal_quadform_control(control, "eps", 1e-8,
                                aliases = "logistic_gaussian_quadform_eps"),
      "mvnormal_quadform_eps"
    ),
    farebrother_maxit = mvnormal_quadform_validate_scalar(
      mvnormal_quadform_control(control, "maxit", 100000L,
                                aliases = "logistic_gaussian_quadform_maxit"),
      "mvnormal_quadform_maxit", lower = 999, integer = TRUE
    ),
    imhof_epsabs = mvnormal_quadform_validate_scalar(
      mvnormal_quadform_control(
        control, "imhof_epsabs", 1e-8,
        aliases = "logistic_gaussian_quadform_imhof_epsabs"),
      "mvnormal_quadform_imhof_epsabs"
    ),
    imhof_epsrel = mvnormal_quadform_validate_scalar(
      mvnormal_quadform_control(
        control, "imhof_epsrel", 1e-8,
        aliases = "logistic_gaussian_quadform_imhof_epsrel"),
      "mvnormal_quadform_imhof_epsrel"
    ),
    imhof_limit = mvnormal_quadform_validate_scalar(
      mvnormal_quadform_control(
        control, "imhof_limit", 20000L,
        aliases = "logistic_gaussian_quadform_imhof_limit"),
      "mvnormal_quadform_imhof_limit", lower = 999, integer = TRUE
    ),
    rescue_abserr = mvnormal_quadform_validate_scalar(
      mvnormal_quadform_control(
        control, "rescue_abserr", 1e-4,
        aliases = c("logistic_gaussian_quadform_rescue_abserr",
                    "logistic_gaussian_quadform_imhof_max_abserr")
      ), "mvnormal_quadform_rescue_abserr"
    ),
    davies_acc = mvnormal_quadform_validate_scalar(
      mvnormal_quadform_control(control, "davies_acc", 1e-4, aliases = c(
        "logistic_gaussian_quadform_acc",
        "logistic_gaussian_quadform_davies_acc")),
      "mvnormal_quadform_davies_acc"
    ),
    davies_lim = mvnormal_quadform_validate_scalar(
      mvnormal_quadform_control(control, "davies_lim", 200000L, aliases = c(
        "logistic_gaussian_quadform_lim",
        "logistic_gaussian_quadform_davies_lim")),
      "mvnormal_quadform_davies_lim", lower = 999, integer = TRUE
    ),
    mc_conf_level = mvnormal_quadform_validate_scalar(
      mvnormal_quadform_control(
        control, "mc_conf_level", 0.95,
        aliases = "logistic_gaussian_quadform_mc_conf_level"),
      "mvnormal_quadform_mc_conf_level", upper = 1
    ),
    mc_abs_error = mvnormal_quadform_validate_scalar(
      mvnormal_quadform_control(
        control, "mc_abs_error", 1e-4,
        aliases = "logistic_gaussian_quadform_mc_abs_error"),
      "mvnormal_quadform_mc_abs_error"
    ),
    mc_batch_size = as.integer(mvnormal_quadform_control(
      control, "mc_batch_size", 1000000L,
      aliases = "logistic_gaussian_quadform_mc_batch_size")),
    mc_seed = {
      seed <- mvnormal_quadform_control(
        control, "mc_seed", 20260725L,
        aliases = "logistic_gaussian_quadform_mc_seed")
      check_integer_argument(seed, "mvnormal_quadform_mc_seed",
                             lower = -.Machine$integer.max)
      as.integer(seed)
    },
    mc_label = as.character(mvnormal_quadform_control(
      control, "mc_label", "unspecified MVN/LG profile", aliases = "logistic_gaussian_quadform_mc_label"
    ))[1L]
  )
  settings
}
mvnormal_quadform_canonicalize <- function(q, lambda, h, delta) {
  q <- as.numeric(q)
  lambda <- as.numeric(lambda)
  h <- as.numeric(h)
  delta <- as.numeric(delta)
  if (!length(q) || any(!is.finite(q))) {
    stop("`q` must be a non-empty finite numeric vector.")
  }
  if (!length(lambda) || length(h) != length(lambda) ||
      length(delta) != length(lambda) ||
      any(!is.finite(lambda)) || any(!is.finite(h)) || any(!is.finite(delta)) ||
      any(lambda <= 0) || any(h <= 0) || any(delta < 0)) {
    stop("`lambda`, `h`, and `delta` must have equal positive finite length, ",
         "with non-negative `delta`.")
  }
  scale <- max(lambda)
  lambda <- lambda / scale
  q <- q / scale
  ordering <- order(lambda)
  lambda <- lambda[ordering]
  h <- h[ordering]
  delta <- delta[ordering]
  starts <- c(TRUE, lambda[-1L] != lambda[-length(lambda)])
  groups <- cumsum(starts)
  lambda <- lambda[starts]
  h <- as.numeric(rowsum(h, group = groups, reorder = FALSE)[, 1L])
  delta <- as.numeric(rowsum(delta, group = groups, reorder = FALSE)[, 1L])
  lambda_min <- min(lambda)
  list(q = q, lambda = lambda, h = h, delta = delta, scale = scale,
       condition_number = max(lambda) / lambda_min,
       log_a0 = 0.5 * sum(h * log(lambda_min / lambda)) - 0.5 * sum(delta))
}
mvnormal_quadform_capture <- function(fun) {
  warnings <- character()
  value <- tryCatch(
    withCallingHandlers(fun(), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) e
  )
  list(value = value, warnings = unique(warnings))
}
mvnormal_quadform_backend_call <- function(method, ...) {
  switch(method, farebrother = CompQuadForm::farebrother(...),
         imhof = CompQuadForm::imhof(...), davies = CompQuadForm::davies(...),
         stop("Unknown quadratic-form method: ", method))
}
mvnormal_quadform_raw_cdf <- function(captured) {
  if (inherits(captured$value, "error") || is.null(captured$value$Qq)) {
    return(NA_real_)
  }
  raw <- suppressWarnings(as.numeric(1 - captured$value$Qq)[1L])
  if (is.finite(raw)) raw else NA_real_
}
mvnormal_quadform_safe_clip <- function(raw_probability, abserr) {
  if (length(raw_probability) != 1L || length(abserr) != 1L ||
      !is.finite(raw_probability) || !is.finite(abserr) || abserr < 0 ||
      raw_probability < -abserr || raw_probability > 1 + abserr) {
    return(NA_real_)
  }
  pmin(pmax(raw_probability, 0), 1)
}
mvnormal_quadform_run_farebrother <- function(q, canonical, settings) {
  captured <-
    mvnormal_quadform_capture(function() mvnormal_quadform_backend_call(
      "farebrother", q = q, lambda = canonical$lambda, h = canonical$h,
      delta = canonical$delta, eps = settings$farebrother_eps,
      maxit = settings$farebrother_maxit, mode = 1L))
  result <- captured$value
  ifault <-
    if (!inherits(result, "error")) as.integer(result$ifault %||% NA_integer_) else NA_integer_
  raw <- mvnormal_quadform_raw_cdf(captured)
  list(
    probability = if (is.finite(raw) && raw >= 0 && raw <= 1 && identical(ifault, 0L)) raw else NA_real_,
    raw_probability = raw, ifault = ifault, warnings = captured$warnings,
    error = if (inherits(result, "error")) conditionMessage(result) else
      NA_character_,
    settings = list(eps = settings$farebrother_eps,
                    maxit = settings$farebrother_maxit, mode = 1L)
  )
}
mvnormal_quadform_run_imhof <- function(q, canonical, epsabs, epsrel, limit,
                                        accepted_error) {
  captured <-
    mvnormal_quadform_capture(function() mvnormal_quadform_backend_call("imhof",
    q = q, lambda = canonical$lambda, h = canonical$h, delta = canonical$delta,
    epsabs = epsabs, epsrel = epsrel, limit = limit
  ))
  result <- captured$value
  abserr <-
    if (!inherits(result, "error")) suppressWarnings(as.numeric(result$abserr)[1L]) else NA_real_
  raw <- mvnormal_quadform_raw_cdf(captured)
  clipped <- mvnormal_quadform_safe_clip(raw, abserr)
  list(
    probability = if (is.finite(abserr) && abserr <= accepted_error) clipped else NA_real_,
    raw_probability = raw, abserr = abserr, warnings = captured$warnings,
    error = if (inherits(result, "error")) conditionMessage(result) else
      NA_character_,
    settings = list(epsabs = epsabs, epsrel = epsrel, limit = limit,
                    accepted_error = accepted_error)
  )
}
mvnormal_quadform_run_davies <- function(q, canonical, settings) {
  captured <-
    mvnormal_quadform_capture(function() mvnormal_quadform_backend_call(
      "davies", q = q, lambda = canonical$lambda, h = canonical$h,
      delta = canonical$delta, acc = settings$davies_acc,
      lim = settings$davies_lim))
  result <- captured$value
  ifault <-
    if (!inherits(result, "error")) as.integer(result$ifault %||% NA_integer_) else NA_integer_
  raw <- mvnormal_quadform_raw_cdf(captured)
  list(
    probability = if (identical(ifault, 0L) && is.finite(raw) && raw >= 0 && raw <= 1) raw else NA_real_,
    raw_probability = raw, ifault = ifault, warnings = captured$warnings,
    error = if (inherits(result, "error")) conditionMessage(result) else
      NA_character_,
    settings = list(acc = settings$davies_acc, lim = settings$davies_lim)
  )
}
mvnormal_quadform_cp_interval <- function(successes, n, conf_level) {
  alpha <- 1 - conf_level
  lower <- ifelse(successes == 0L, 0,
                  stats::qbeta(alpha / 2, successes, n - successes + 1))
  upper <- ifelse(successes == n, 1,
                  stats::qbeta(1 - alpha / 2, successes + 1, n - successes))
  cbind(lower = lower, upper = upper)
}
mvnormal_quadform_mc_cdf <- function(q, canonical, settings) {
  q <- as.numeric(q)
  if (!length(q) || any(!is.finite(q))) stop("MC requires finite thresholds.")
  start_time <- proc.time()[["elapsed"]]
  message(sprintf(
    "[mvnormal_quadform MC] start | %s | tolerance=%g | thresholds=%d",
    settings$mc_label, settings$mc_abs_error, length(q)
  ))
  completed <- FALSE
  n_total <- 0L
  successes <- integer(length(q))
  interval <- matrix(NA_real_, nrow = length(q), ncol = 2L,
                     dimnames = list(NULL, c("lower", "upper")))
  on.exit({
    if (!completed) {
      elapsed <- proc.time()[["elapsed"]] - start_time
      estimate_text <- if (n_total > 0L) {
        paste(formatC(successes / n_total, digits = 7L, format = "fg"),
              collapse = ", ")
      } else {
        "unavailable"
      }
      interval_text <- if (n_total > 0L && all(is.finite(interval))) {
        paste(apply(interval, 1L, function(x) paste(formatC(x, digits = 7L, format = "fg"), collapse = ",")), collapse = "; ")
      } else {
        "unavailable"
      }
      message(sprintf(
        "[mvnormal_quadform MC] interrupted | %s | tolerance=%g | B=%d | estimate=[%s] | CI%g=[%s] | elapsed=%.2fs",
        settings$mc_label, settings$mc_abs_error, n_total, estimate_text, 100 *
          settings$mc_conf_level, interval_text, elapsed
      ))
    }
  }, add = TRUE)

  had_rng <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_rng) {
    old_rng <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  old_kind <- RNGkind()[[1L]]
  on.exit({
    RNGkind(old_kind)
    if (had_rng) {
      assign(".Random.seed", old_rng, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE, after = FALSE)
  if (is.na(settings$mc_seed)) {
    stop("`mvnormal_quadform_mc_seed` must be a finite integer.")
  }
  set.seed(settings$mc_seed, kind = "Mersenne-Twister")

  repeat {
    batch <- settings$mc_batch_size
    draws <- numeric(batch)
    for (j in seq_along(canonical$lambda)) {
      draws <- draws + canonical$lambda[[j]] * stats::rchisq(
        batch, df = canonical$h[[j]], ncp = canonical$delta[[j]]
      )
    }
    sorted_draws <- sort(draws)
    successes <- successes + findInterval(q, sorted_draws)
    n_total <- n_total + batch
    interval <- mvnormal_quadform_cp_interval(successes, n_total,
                                              settings$mc_conf_level)
    if (all((interval[, "upper"] - interval[, "lower"]) /
            2 <= settings$mc_abs_error)) {
      break
    }
  }

  probability <- successes / n_total
  elapsed <- proc.time()[["elapsed"]] - start_time
  completed <- TRUE
  message(sprintf(
    "[mvnormal_quadform MC] complete | %s | B=%d | estimate=[%s] | CI%g=[%s] | elapsed=%.2fs",
    settings$mc_label, n_total,
    paste(formatC(probability, digits = 7L, format = "fg"), collapse = ", "),
    100 * settings$mc_conf_level,
    paste(apply(interval, 1L, function(x) paste(formatC(x, digits = 7L, format = "fg"), collapse = ",")), collapse = "; "),
    elapsed
  ))
  list(probability = probability, interval = interval, n = n_total,
       elapsed = elapsed)
}
mvnormal_quadform_one_auto <- function(q, canonical, settings) {
  pre_screen <- canonical$condition_number > settings$condition_threshold ||
    canonical$log_a0 < settings$log_a0_threshold
  attempts <- list()
  if (!pre_screen) {
    attempts$farebrother <- mvnormal_quadform_run_farebrother(q, canonical,
                                                              settings)
    if (is.finite(attempts$farebrother$probability)) {
      return(list(probability = attempts$farebrother$probability,
                  status = "farebrother", attempts = attempts,
                  pre_screen = FALSE))
    }
  }

  attempts$imhof_usual <- mvnormal_quadform_run_imhof(
    q, canonical, settings$imhof_epsabs, settings$imhof_epsrel,
    settings$imhof_limit, settings$rescue_abserr
  )
  if (is.finite(attempts$imhof_usual$probability)) {
    return(list(probability = attempts$imhof_usual$probability,
                status = "imhof_usual", attempts = attempts,
                pre_screen = pre_screen))
  }

  attempts$imhof_rescue <- mvnormal_quadform_run_imhof(
    q, canonical, settings$rescue_abserr, settings$rescue_abserr,
    settings$imhof_limit, settings$rescue_abserr
  )
  if (is.finite(attempts$imhof_rescue$probability)) {
    return(list(probability = attempts$imhof_rescue$probability,
                status = "imhof_rescue", attempts = attempts,
                pre_screen = pre_screen))
  }

  attempts$davies <- mvnormal_quadform_run_davies(q, canonical, settings)
  if (is.finite(attempts$davies$probability)) {
    return(list(probability = attempts$davies$probability, status = "davies",
                attempts = attempts, pre_screen = pre_screen))
  }
  list(probability = NA_real_, status = "needs_mc", attempts = attempts,
       pre_screen = pre_screen)
}
# Hall-Buckley-Eagleson: match the first three cumulants of a positive
# weighted noncentral chi-square sum to a shifted, scaled chi-square law.
mvnormal_quadform_hbe <- function(x, weights, dfs, ncps = 0) {
  if (length(weights) == 1L) {
    return(stats::pchisq(x / weights[[1L]], df = sum(dfs), ncp = sum(ncps)))
  }
  kappa1 <- sum(weights * (dfs + ncps))
  kappa2 <- 2 * sum(weights^2 * (dfs + 2 * ncps))
  kappa3 <- 8 * sum(weights^3 * (dfs + 3 * ncps))
  nu <- 8 * kappa2^3 / kappa3^2
  stats::pgamma(nu + sqrt(2 * nu / kappa2) * (x - kappa1),
                shape = nu / 2, scale = 2)
}
mvnormal_quadform_one_explicit <- function(q, canonical, settings) {
  method <- settings$method
  if (identical(method, "hbe")) {
    probability <- mvnormal_quadform_hbe(x = q, weights = canonical$lambda,
                                         dfs = canonical$h,
                                         ncps = canonical$delta)
    if (!is.finite(probability) || probability < 0 || probability > 1) {
      stop("Explicit HBE returned an invalid probability.")
    }
    return(list(probability = probability, status = "hbe", attempts = list(),
                pre_screen = NA))
  }
  if (identical(method, "farebrother")) {
    attempt <- mvnormal_quadform_run_farebrother(q, canonical, settings)
    if (!is.finite(attempt$probability)) {
      stop("Explicit Farebrother evaluation failed.")
    }
    return(list(probability = attempt$probability, status = "farebrother",
                attempts = list(farebrother = attempt), pre_screen = NA))
  }
  if (identical(method, "imhof")) {
    attempt <- mvnormal_quadform_run_imhof(q, canonical, settings$imhof_epsabs,
                                           settings$imhof_epsrel,
                                           settings$imhof_limit,
                                           settings$rescue_abserr)
    if (!is.finite(attempt$probability)) {
      stop("Explicit Imhof evaluation did not reach the requested accuracy.")
    }
    return(list(probability = attempt$probability, status = "imhof",
                attempts = list(imhof = attempt), pre_screen = NA))
  }
  attempt <- mvnormal_quadform_run_davies(q, canonical, settings)
  if (!is.finite(attempt$probability)) {
    stop("Explicit Davies evaluation failed (ifault must be zero).")
  }
  list(probability = attempt$probability, status = "davies",
       attempts = list(davies = attempt), pre_screen = NA)
}
mvnormal_quadform_cdf_diagnostics <- function(q, lambda, h = rep(1, length(lambda)),
                                       delta = rep(0, length(lambda)),
                                       control = list()) {
  canonical <- mvnormal_quadform_canonicalize(q, lambda, h, delta)
  settings <- mvnormal_quadform_settings(control)
  results <- vector("list", length(canonical$q))
  for (i in seq_along(canonical$q)) {
    threshold <- canonical$q[[i]]
    if (threshold <= 0) {
      results[[i]] <- list(probability = 0, status = "analytic_below_support",
                           attempts = list(), pre_screen = NA)
    } else if (length(canonical$lambda) == 1L && !identical(settings$method,
                                                            "hbe")) {
      results[[i]] <- list(
        probability = stats::pchisq(threshold / canonical$lambda,
                                    df = canonical$h, ncp = canonical$delta),
        status = "analytic_noncentral_chisquare", attempts = list(), pre_screen = NA
      )
    } else if (identical(settings$method, "auto")) {
      results[[i]] <- mvnormal_quadform_one_auto(threshold, canonical, settings)
    } else {
      results[[i]] <- mvnormal_quadform_one_explicit(threshold, canonical,
                                                     settings)
    }
  }
  need_mc <- which(vapply(results, function(x) identical(x$status, "needs_mc"),
                          logical(1)))
  if (length(need_mc)) {
    mc <- mvnormal_quadform_mc_cdf(canonical$q[need_mc], canonical, settings)
    for (j in seq_along(need_mc)) {
      i <- need_mc[[j]]
      results[[i]]$probability <- mc$probability[[j]]
      results[[i]]$status <- "mc"
      results[[i]]$mc <- list(interval = mc$interval[j, , drop = FALSE],
                              n = mc$n, elapsed = mc$elapsed)
    }
  }
  list(probability = vapply(results, `[[`, numeric(1), "probability"),
       details = results, canonical = canonical, settings = settings)
}
mvnormal_quadform_cdf <- function(q, lambda, h = rep(1, length(lambda)),
                                  delta = rep(0, length(lambda)),
                                  control = list()) {
  mvnormal_quadform_cdf_diagnostics(q, lambda, h, delta, control)$probability
}
evaluate_mvnorm_distance_profile <- function(shift, t_values, eigenvalues_full,
                                    eigenvectors_full, positive_idx,
                                    tol = 1e-12, control = list()) {
  shift <- as.numeric(shift)
  t_values <- as.numeric(t_values)
  if (any(!is.finite(shift)) || any(!is.finite(t_values))) {
    stop("`shift` and `t_values` must be finite.")
  }
  nu <- as.vector(crossprod(eigenvectors_full, shift))
  null_const <- sum(nu[!positive_idx]^2)
  threshold_sq <- t_values^2 - null_const
  output <- numeric(length(t_values))
  positive <- threshold_sq >= -tol
  if (!any(positive_idx)) {
    output[positive] <- 1
    return(output)
  }
  threshold_sq[threshold_sq < 0] <- 0
  if (any(positive)) {
    lambda <- as.numeric(eigenvalues_full[positive_idx])
    delta <- nu[positive_idx]^2 / lambda
    output[positive] <- mvnormal_quadform_cdf(threshold_sq[positive], lambda,
                                              rep.int(1, length(lambda)), delta,
                                              control)
  }
  pmin(pmax(output, 0), 1)
}
evaluate_mvnorm_distance_profile_matrix <- function(shift_matrix, t_matrix,
                                           eigenvalues_full, eigenvectors_full,
                                           positive_idx, tol = 1e-12,
                                           control = list()) {
  shift_matrix <- as.matrix(shift_matrix)
  t_matrix <- as.matrix(t_matrix)
  if (nrow(shift_matrix) == 0L || ncol(shift_matrix) == 0L ||
      nrow(t_matrix) != nrow(shift_matrix) ||
      any(!is.finite(shift_matrix)) || any(!is.finite(t_matrix))) {
    stop("`shift_matrix` and `t_matrix` must be finite, non-empty and have ",
         "equal row counts.")
  }
  nu <- shift_matrix %*% eigenvectors_full
  null_const <-
    if (any(!positive_idx)) rowSums(nu[, !positive_idx, drop = FALSE]^2) else
      rep.int(0, nrow(nu))
  threshold_sq <- t_matrix^2 - matrix(
    null_const, nrow(t_matrix), ncol(t_matrix))
  positive <- threshold_sq >= -tol
  output <- matrix(0, nrow(t_matrix), ncol(t_matrix))
  if (!any(positive_idx)) {
    output[positive] <- 1
    return(output)
  }
  threshold_sq[threshold_sq < 0] <- 0
  lambda <- as.numeric(eigenvalues_full[positive_idx])
  for (i in seq_len(nrow(t_matrix))) {
    idx <- which(positive[i, ])
    if (!length(idx)) next
    delta <- nu[i, positive_idx]^2 / lambda
    output[i, idx] <- mvnormal_quadform_cdf(threshold_sq[i, idx], lambda,
                                            rep.int(1, length(lambda)), delta,
                                            control)
  }
  pmin(pmax(output, 0), 1)
}
# Fast-bootstrap preparation shared by the Gaussian models. `z` holds the
# observations in the coordinates where the model is N(mu, Sigma) (the data
# themselves, or their ilr coordinates), `theta_hat` the fit in those
# coordinates, `ks_coordinates()` maps KS centers to them and `sample_aux(n)`
# returns an auxiliary sample (`sample`, in data space) and its coordinates
# (`z`).
gaussian_fast_prep <- function(spec, normalized, z, theta_hat, ks_coordinates,
                               sample_aux, ks_prep = NULL, cvm_prep = NULL,
                               control = list(), unknown_param = "both") {
  d <- length(theta_hat$mu)
  sigma_vech_hat <- fast_multiplier_vech(theta_hat$Sigma)
  unknown_param <- tolower(as.character(unknown_param %||% "both"))

  if (!unknown_param %in% c("mu", "sigma", "both")) {
    stop("Unsupported `unknown_param` for the fast Gaussian multiplier ",
         "bootstrap.")
  }

  par0 <- switch(unknown_param, mu = theta_hat$mu, sigma = sigma_vech_hat,
                 both = c(theta_hat$mu, sigma_vech_hat))

  # Score-MC is the default; quadrature only on explicit request.
  derivative_control <- fast_multiplier_parse_derivative_control(control,
                                                 default_method = "score_mc",
                                                 default_mc_size = 10000L)
  paper_influence_obs <- gaussian_mle_influence_matrix_vech(
    z, theta_hat$mu, theta_hat$Sigma, unknown_param = unknown_param)

  observed_cvm_distance_matrix <- NULL
  if (!is.null(cvm_prep) && !isTRUE(cvm_prep$light)) {
    observed_cvm_distance_matrix <- cvm_prep$distance_matrix
    if (is.null(observed_cvm_distance_matrix)) {
      observed_cvm_distance_matrix <- spec$distance_matrix(normalized,
                                                           normalized, control)
    }
    observed_cvm_distance_matrix <- as.matrix(observed_cvm_distance_matrix)
  }

  if (identical(derivative_control$derivative_method, "quadrature")) {
    parameter_index <- switch(unknown_param, mu = seq_len(d),
                              sigma = d + seq_len(d * (d + 1L) / 2L),
                              both = seq_len(d + d * (d + 1L) / 2L))
    spectral <- list(values = theta_hat$eigenvalues_full,
                     vectors = theta_hat$eigenvectors_full)
    evaluator <- function(omega, thresholds) {
      result <- gaussian_ball_profile_quadrature(omega = omega,
                                                 mu = theta_hat$mu,
                                                 Sigma = theta_hat$Sigma,
                                                 t_values = thresholds,
                                                 control = control,
                                                 spectral = spectral)
      result$derivative <- result$derivative[, parameter_index, drop = FALSE]
      result
    }
    table_result <- gaussian_fast_quadrature_tables(
      data_centers = z,
      ks_centers = if (is.null(ks_prep)) NULL else
        ks_coordinates(ks_prep$omega_grid),
      ks_prep = ks_prep,
      cvm_prep = cvm_prep,
      observed_distance_matrix = observed_cvm_distance_matrix,
      evaluator = evaluator
    )
    S_obs <- paper_influence_obs
    Vhat <- diag(ncol(S_obs))
    vhat_diagnostics <- fast_multiplier_deterministic_vhat_diagnostics(S_obs = S_obs, Vhat = Vhat,
                                                     par0 = par0)
    quadrature_settings <- gaussian_quadrature_settings(control)
    return(list(
      S_obs = S_obs,
      Vhat = Vhat,
      Psi_aux = matrix(numeric(0), nrow = 0L, ncol = ncol(S_obs)),
      correction_representation = "fitted_mle_influence",
      paper_influence_obs = paper_influence_obs,
      vhat_method = "fitted_gaussian_influence_reparameterization",
      vhat_diagnostics = vhat_diagnostics,
      observed_cvm_distance_matrix = observed_cvm_distance_matrix,
      derivative_method_requested = derivative_control$derivative_method_requested,
      derivative_method_effective = "quadrature",
      derivative_method_selection_source =
        derivative_control$derivative_method_selection_source,
      derivative_method = "quadrature",
      derivative_mc_size = NA_integer_,
      derivative_mc_seed = NA_integer_,
      quadrature_settings = quadrature_settings,
      quadrature_diagnostics = table_result$diagnostics,
      D_ks = table_result$D_ks,
      D_cvm = table_result$D_cvm
    ))
  }

  if (!is.null(derivative_control$derivative_mc_seed)) {
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
    set.seed(derivative_control$derivative_mc_seed)
  }
  aux <- sample_aux(derivative_control$derivative_mc_size)
  aux_sample <- aux$sample
  Psi_aux <- gaussian_score_matrix_vech(aux$z, theta_hat$mu, theta_hat$Sigma,
                                        unknown_param = unknown_param)
  # The fast engine reads the correction in fitted MLE-influence coordinates:
  # S_obs = -paper_Vhat^{-1} paper_score_obs and the metric Vhat is the
  # identity.
  S_obs <- paper_influence_obs
  Vhat <- diag(ncol(S_obs))
  vhat_diagnostics <- fast_multiplier_vhat_diagnostics(S_obs = S_obs, Psi_aux = Psi_aux,
                                     Vhat = Vhat, par0 = par0)

  D_ks <- fast_multiplier_compute_D_ks(spec = spec, aux_sample = aux_sample, Psi_aux = Psi_aux,
                    ks_prep = ks_prep, control = control)
  D_cvm <- fast_multiplier_reuse_sample_ks_derivative_for_cvm(D_ks, cvm_prep)
  if (is.null(D_cvm)) {
    D_cvm <- fast_multiplier_compute_D_cvm(spec = spec, aux_sample = aux_sample, Psi_aux = Psi_aux,
                        data = normalized, cvm_prep = cvm_prep,
                        control = control)
  }

  list(
    S_obs = S_obs,
    Vhat = Vhat,
    Psi_aux = Psi_aux,
    correction_representation = "fitted_mle_influence",
    paper_influence_obs = paper_influence_obs,
    vhat_method = "fitted_gaussian_influence_reparameterization",
    vhat_diagnostics = vhat_diagnostics,
    observed_cvm_distance_matrix = observed_cvm_distance_matrix,
    derivative_method_requested = derivative_control$derivative_method_requested,
    derivative_method_effective = derivative_control$derivative_method_effective,
    derivative_method_selection_source =
      derivative_control$derivative_method_selection_source,
    derivative_method = derivative_control$derivative_method,
    derivative_mc_size = derivative_control$derivative_mc_size,
    derivative_mc_seed = if (is.null(derivative_control$derivative_mc_seed)) NA_integer_ else derivative_control$derivative_mc_seed,
    D_ks = D_ks,
    D_cvm = D_cvm
  )
}
# Model spec shared by the Gaussian models. `gauss(theta)` gives the fit in the
# coordinates where the model is N(mu, Sigma), `coords(data)` the data in those
# coordinates and `point(omega, theta)` one center; `label` names the
# quadratic-form
# messages. The remaining arguments are the model's own data handling.
make_gaussian_spec <- function(name, label, distance_type, unknown_param,
                               fit_theta, normalize_theta, gauss, coords, point,
                               distance_matrix, normalize_data, n_obs,
                               observation_at, fast_prepare, extras = list()) {
  use_quadrature <- function(control) {
    check_derivative_selector(control$derivative_method, "quadrature")
    derivative_method <-
      tolower(as.character(control$derivative_method %||% ""))
    isTRUE(control$.gof_gaussian_profile_quadrature) ||
      derivative_method %in% c("quadrature", "auto")
  }
  spectral <- function(g) list(values = g$eigenvalues_full,
                               vectors = g$eigenvectors_full)
  # Profiles at the rows of `z`, with one row of thresholds per center.
  profile_rows <- function(z, t_matrix, g, control, what) {
    shift_matrix <-
      matrix(rep(g$mu, each = nrow(z)), nrow = nrow(z), ncol = length(g$mu)) - z
    if (use_quadrature(control)) {
      return(t(vapply(seq_len(nrow(z)), function(i) {
        gaussian_ball_profile_quadrature(
          omega = z[i, ], mu = g$mu, Sigma = g$Sigma, t_values = t_matrix[i, ],
          control = control, spectral = spectral(g), compute_derivative = FALSE
        )$F
      }, numeric(ncol(t_matrix)))))
    }
    evaluate_mvnorm_distance_profile_matrix(
      shift_matrix = shift_matrix, t_matrix = t_matrix,
      eigenvalues_full = g$eigenvalues_full,
      eigenvectors_full = g$eigenvectors_full, positive_idx = g$positive_idx,
      control = mvnormal_quadform_with_label(control, paste(label, what)))
  }
  new_model_spec(
    name = name,
    fit_theta = fit_theta,
    distance_matrix = distance_matrix,
    profile_eval = function(omega, t, theta, control = list()) {
      theta <- normalize_theta(theta, control = control)
      omega <- point(omega, theta, control)
      g <- gauss(theta)
      if (use_quadrature(control)) {
        return(gaussian_ball_profile_quadrature(
          omega = omega, mu = g$mu, Sigma = g$Sigma, t_values = as.numeric(t),
          control = control, spectral = spectral(g), compute_derivative = FALSE
        )$F)
      }
      evaluate_mvnorm_distance_profile(
        shift = g$mu - omega, t_values = as.numeric(t),
        eigenvalues_full = g$eigenvalues_full, eigenvectors_full = g$eigenvectors_full,
        positive_idx = g$positive_idx,
        control = mvnormal_quadform_with_label(control,
                                               paste(label, "distance profile"))
      )
    },
    normalize_data = normalize_data,
    n_obs = n_obs,
    observation_at = observation_at,
    extras = c(extras, list(
      profile_matrix_eval = function(
        omega_grid, t_grid, theta, control = list()) {
        g <- gauss(normalize_theta(theta, control = control))
        z <- coords(omega_grid, control)
        if (ncol(z) != length(g$mu)) {
          stop("`omega_grid` has incompatible ambient dimension.")
        }
        t_matrix <- matrix(rep(as.numeric(t_grid), each = nrow(z)),
                           nrow = nrow(z), ncol = length(t_grid))
        profile_rows(z, t_matrix, g, control, "distance-profile grid")
      },
      sample_profile_matrix_eval = function(data, distance_matrix, theta,
                                            control = list()) {
        g <- gauss(normalize_theta(theta, control = control))
        z <- coords(data, control)
        if (ncol(z) != length(g$mu)) {
          stop("`data` has incompatible ambient dimension.")
        }
        profile_rows(z, distance_matrix, g, control,
                     "sample distance-profile grid")
      },
      score_matrix = function(data, theta, control = list()) {
        g <- gauss(normalize_theta(theta, control = control))
        gaussian_score_matrix_vech(coords(data, control), g$mu, g$Sigma,
                                   unknown_param = unknown_param)
      },
      fisher_information = function(theta, control = list()) {
        g <- gauss(normalize_theta(theta, control = control))
        gaussian_fisher_information_vech(g$Sigma, unknown_param = unknown_param)
      },
      unknown_param = unknown_param,
      distance_type = distance_type,
      weighted_mle = TRUE,
      fast_multiplier_prepare = fast_prepare
    ))
  )
}
