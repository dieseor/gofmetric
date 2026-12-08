gaussian_quadrature_settings <- function(control = list()) {
  positive_scalar <- function(name, default) {
    value <- control[[name]] %||% default
    if (!is_finite_numeric_scalar(value) || value <= 0) {
      stop(sprintf("control$%s must be positive and finite.", name))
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
    if (!compute_derivative) return(base)
    A <- matrix(rep(-2 * a / pi, each = length(y)), nrow = length(y))
    B <- matrix(0, length(y), q)
    C <- matrix(0, length(y), ncol(pairs))
    return(c(if (include_base) base else numeric(), A, B, C))
  }
  denominator <- 1 - 2i * u * a
  log_phi <- sum(-0.5 * log(denominator) + 1i * u * a * delta / denominator)
  z <- exp(-1i * u * y + log_phi)
  d <- 1 / denominator - 1
  base <- -Im(z) / (pi * u)
  if (!compute_derivative) return(base)
  A <- -Im(outer(z, d)) / (pi * u)
  B <- -Im(outer(z, d^2)) / (pi * u)
  C <- if (ncol(pairs)) {
    factors <- d[pairs[1L, ]] * d[pairs[2L, ]]
    -Im(outer(z, factors)) / (pi * u)
  } else matrix(0, length(y), 0L)
  c(if (include_base) base else numeric(), A, B, C)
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
  if (!compute_derivative) {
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
  list(value = c(if (include_base) base else numeric(), A, B, C),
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
    if (!compute_derivative) {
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
    if (compute_derivative) {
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
    if (compute_derivative) for (r in seq_len(nt)) {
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
      gradient_sigma[rows[[r]], ] <- sym_score_to_vech(K)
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
sym_score_to_vech <- function(mat) {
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

mvnormal_quadform_with_label <- function(control, label) {
  control$mvnormal_quadform_mc_label <- control$mvnormal_quadform_mc_label %||% label
  control
}
mvnormal_quadform_canonicalize <- function(q, lambda, h, delta) {
  q <- as.numeric(q)
  lambda <- as.numeric(lambda)
  h <- as.numeric(h)
  delta <- as.numeric(delta)
  if (!length(q) || any(!is.finite(q))) {
    stop("q must be a non-empty finite numeric vector.")
  }
  if (!length(lambda) || length(h) != length(lambda) ||
      length(delta) != length(lambda) ||
      any(!is.finite(lambda)) || any(!is.finite(h)) || any(!is.finite(delta)) ||
      any(lambda <= 0) || any(h <= 0) || any(delta < 0)) {
    stop("lambda, h, and delta must have equal positive finite length, ",
         "with non-negative delta.")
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
# One CompQuadForm method; NULL if it fails. A failed method only hands the threshold to the
# next one, so its warnings are not reported.
mvnormal_quadform_try <- function(method, q, canonical, ...) {
  fun <- switch(method, farebrother = CompQuadForm::farebrother,
                imhof = CompQuadForm::imhof, davies = CompQuadForm::davies)
  tryCatch(suppressWarnings(fun(q = q, lambda = canonical$lambda, h = canonical$h,
                                delta = canonical$delta, ...)),
           error = function(e) NULL)
}
mvnormal_quadform_raw_cdf <- function(result) {
  raw <- if (is.null(result$Qq)) NA_real_ else as.numeric(1 - result$Qq)[1L]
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
# Farebrother and Davies: a probability in [0, 1] with ifault = 0, else NA
mvnormal_quadform_ifault_cdf <- function(method, q, canonical, ...) {
  result <- mvnormal_quadform_try(method, q, canonical, ...)
  raw <- mvnormal_quadform_raw_cdf(result)
  if (is.finite(raw) && raw >= 0 && raw <= 1 &&
      identical(as.integer(result$ifault %||% NA_integer_), 0L)) raw else NA_real_
}
# Imhof: accepted when its error bound is at most `accepted_error`, else NA
mvnormal_quadform_imhof_cdf <- function(q, canonical, epsabs, epsrel, limit,
                                        accepted_error) {
  result <- mvnormal_quadform_try("imhof", q, canonical, epsabs = epsabs,
                                  epsrel = epsrel, limit = limit)
  abserr <- as.numeric(result$abserr)[1L]
  if (is.finite(abserr) && abserr <= accepted_error) {
    mvnormal_quadform_safe_clip(mvnormal_quadform_raw_cdf(result), abserr)
  } else NA_real_
}
mvnormal_quadform_farebrother <- function(q, canonical, settings) {
  mvnormal_quadform_ifault_cdf("farebrother", q, canonical,
                               eps = settings$farebrother_eps,
                               maxit = settings$farebrother_maxit, mode = 1L)
}
mvnormal_quadform_davies <- function(q, canonical, settings) {
  mvnormal_quadform_ifault_cdf("davies", q, canonical, acc = settings$davies_acc,
                               lim = settings$davies_lim)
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
  message(sprintf("Monte Carlo evaluation of %d quadratic-form probabilities (%s)",
                  length(q), settings$mc_label))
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
  set.seed(settings$mc_seed, kind = "Mersenne-Twister")
  n_total <- 0L
  successes <- integer(length(q))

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

  successes / n_total
}
# Farebrother (skipped for ill-conditioned forms), Imhof, Imhof with the rescue tolerance,
# Davies; NA if all fail, and then Monte Carlo
mvnormal_quadform_one_auto <- function(q, canonical, settings) {
  pre_screen <- canonical$condition_number > settings$condition_threshold ||
    canonical$log_a0 < settings$log_a0_threshold
  p <- if (pre_screen) NA_real_ else mvnormal_quadform_farebrother(q, canonical, settings)
  if (!is.finite(p)) {
    p <- mvnormal_quadform_imhof_cdf(q, canonical, settings$imhof_epsabs,
                                     settings$imhof_epsrel, settings$imhof_limit,
                                     settings$rescue_abserr)
  }
  if (!is.finite(p)) {
    p <- mvnormal_quadform_imhof_cdf(q, canonical, settings$rescue_abserr,
                                     settings$rescue_abserr, settings$imhof_limit,
                                     settings$rescue_abserr)
  }
  if (!is.finite(p)) p <- mvnormal_quadform_davies(q, canonical, settings)
  p
}
mvnormal_quadform_cdf <- function(q, lambda, h = rep(1, length(lambda)),
                                  delta = rep(0, length(lambda)),
                                  control = list()) {
  canonical <- mvnormal_quadform_canonicalize(q, lambda, h, delta)
  settings <- mvnormal_quadform_settings(control)
  probability <- vapply(canonical$q, function(threshold) {
    if (threshold <= 0) {
      0
    } else if (length(canonical$lambda) == 1L) {
      stats::pchisq(threshold / canonical$lambda, df = canonical$h,
                    ncp = canonical$delta)
    } else {
      mvnormal_quadform_one_auto(threshold, canonical, settings)
    }
  }, numeric(1))
  need_mc <- which(!is.finite(probability))
  if (length(need_mc)) {
    probability[need_mc] <- mvnormal_quadform_mc_cdf(canonical$q[need_mc],
                                                     canonical, settings)
  }
  probability
}
evaluate_mvnorm_profile <- function(shift, t_values, eigenvalues_full,
                                    eigenvectors_full, positive_idx,
                                    tol = 1e-12, control = list()) {
  shift <- as.numeric(shift)
  t_values <- as.numeric(t_values)
  if (any(!is.finite(shift)) || any(!is.finite(t_values))) {
    stop("shift and t_values must be finite.")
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
evaluate_mvnorm_profile_matrix <- function(shift_matrix, t_matrix,
                                           eigenvalues_full, eigenvectors_full,
                                           positive_idx, tol = 1e-12,
                                           control = list()) {
  shift_matrix <- as.matrix(shift_matrix)
  t_matrix <- as.matrix(t_matrix)
  if (nrow(shift_matrix) == 0L || ncol(shift_matrix) == 0L ||
      nrow(t_matrix) != nrow(shift_matrix) ||
      any(!is.finite(shift_matrix)) || any(!is.finite(t_matrix))) {
    stop("shift_matrix and t_matrix must be finite, non-empty and have ",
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

# Mathematical and numerical helpers: normal.

profile_normal <- function(omega, mu, sigma, t_values) {
  n <- max(length(omega), length(t_values))
  omega <- rep(omega, length.out = n)
  t_values <- rep(t_values, length.out = n)
  result <- numeric(n)
  valid_t <- t_values > 0
  if (any(valid_t)) {
    upper_bound <- (omega[valid_t] + t_values[valid_t] - mu) / sigma
    lower_bound <- (omega[valid_t] - t_values[valid_t] - mu) / sigma
    result[valid_t] <- pnorm(upper_bound) - pnorm(lower_bound)
  }
  return(result)
}
