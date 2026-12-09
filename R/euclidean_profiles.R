# Gil-Pelaez integrand of the contrasts A, B and C of the noncentral quadratic
# form (scaled eigenvalues a, noncentralities delta) at frequency u
gaussian_joint_contrast_integrand <- function(u, y, a, delta, pairs) {
  q <- length(a)
  if (u == 0) {
    A <- matrix(rep(-2 * a / pi, each = length(y)), nrow = length(y))
    B <- matrix(0, length(y), q)
    C <- matrix(0, length(y), ncol(pairs))
    return(c(A, B, C))
  }
  denominator <- 1 - 2i * u * a
  log_phi <- sum(-0.5 * log(denominator) + 1i * u * a * delta / denominator)
  z <- exp(-1i * u * y + log_phi)
  d <- 1 / denominator - 1
  A <- -Im(outer(z, d)) / (pi * u)
  B <- -Im(outer(z, d^2)) / (pi * u)
  C <- if (ncol(pairs)) {
    factors <- d[pairs[1L, ]] * d[pairs[2L, ]]
    -Im(outer(z, factors)) / (pi * u)
  } else matrix(0, length(y), 0L)
  c(A, B, C)
}
# Trapezoid rule of the same integrand on [0, upper], vectorized over the nodes
gaussian_joint_contrast_trapezoid <- function(upper, step, y, a, delta, pairs) {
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
  c(A, B, C)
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
# Nested tanh-sinh rule on [0, Inf) after u = z / (1 - z)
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
  error <- rep(Inf, length(value))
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
    if (max(error / target) <= 1) break
  }
  if (max(error / target) > 1) {
    stop(sprintf(
      "Joint Gaussian infinite quadrature did not attain tolerance (scaled estimate %.3g).",
      max(error / target)
    ))
  }
  value
}
# Shared trapezoid on [0, upper]: halve the step while the Richardson estimate
# is too large and double upper while the truncation estimate is
gaussian_joint_contrast_trapezoid_refine <- function(y, a, delta, pairs,
                                                      target) {
  max_upper <- 8192
  max_nodes <- 1000000L
  frequency <- max(c(abs(y), sum(a * (1 + delta)), 1))
  step <- min(0.05, pi / (8 * frequency))
  upper <- 8
  repeat {
    if (ceiling(upper / step) + 1L > max_nodes) {
      stop(sprintf(
        "Joint Gaussian quadrature requires more than %d shared nodes.",
        max_nodes
      ))
    }
    fine <- gaussian_joint_contrast_trapezoid(upper, step, y, a, delta, pairs)
    coarse <- gaussian_joint_contrast_trapezoid(upper, 2 * step, y, a, delta,
                                                pairs)
    half_domain <- gaussian_joint_contrast_trapezoid(upper / 2, step, y, a,
                                                     delta, pairs)
    discretization <- abs(fine - coarse) / 3
    truncation <- 2 * abs(fine - half_domain)
    error <- discretization + truncation
    if (max(error / target) <= 1) break
    if (max(discretization / target) > 0.5) step <- step / 2
    if (max(truncation / target) > 0.5) upper <- 2 * upper
    if (upper > max_upper) {
      stop(sprintf(
        "Joint Gaussian quadrature did not attain tolerance by u=%g (scaled estimate %.3g).",
        max_upper, max(error / target)
      ))
    }
  }
  fine
}
# Ball probability F(t) = P(||X - omega|| <= t), X ~ N(mu, Sigma), and its
# derivative in (mu, vech(Sigma)), with absolute tolerance
# control$gaussian_quadrature_abs_tol
gaussian_ball_profile_quadrature <- function(omega, mu, Sigma, t_values,
                                             control = list(), spectral = NULL) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  Sigma <- 0.5 * (as.matrix(Sigma) + t(as.matrix(Sigma)))
  t_values <- as.numeric(t_values)
  q <- length(mu)
  if (length(omega) != q || !identical(dim(Sigma), c(q, q)) ||
      any(!is.finite(c(omega, mu, Sigma))) || any(is.na(t_values))) {
    stop("Invalid input to Gaussian quadrature.")
  }
  abs_tol <- control$gaussian_quadrature_abs_tol %||% 1e-5
  spectral <- spectral %||% eigen(Sigma, symmetric = TRUE)
  lambda <- as.numeric(spectral$values)
  U <- as.matrix(spectral$vectors)
  if (max(lambda) <= 0 || min(lambda) <= 1e-12 * max(lambda)) {
    stop("Gaussian quadrature requires a positive-definite covariance above ",
         "the relative eigenvalue floor.")
  }
  finite_positive <- is.finite(t_values) & t_values > 0

  # One dimension: closed-form derivatives of Phi(upper) - Phi(lower)
  if (q == 1L) {
    variance <- Sigma[[1L]]
    sd_value <- sqrt(variance)
    gradient_mu <- gradient_sigma <- numeric(length(t_values))
    upper <- (omega + t_values[finite_positive] - mu) / sd_value
    lower <- (omega - t_values[finite_positive] - mu) / sd_value
    gradient_mu[finite_positive] <-
      (stats::dnorm(lower) - stats::dnorm(upper)) / sd_value
    gradient_sigma[finite_positive] <- (lower * stats::dnorm(lower) -
      upper * stats::dnorm(upper)) / (2 * variance)
    return(list(F = profile_normal(omega, mu, sd_value, t_values),
                derivative = cbind(gradient_mu, gradient_sigma)))
  }

  nu <- drop(crossprod(U, mu - omega))
  delta <- nu^2 / lambda
  n_t <- length(t_values)
  F_value <- numeric(n_t)
  F_value[is.infinite(t_values) & t_values > 0] <- 1
  if (any(finite_positive)) {
    F_value[finite_positive] <- mvnormal_quadform_cdf(
      t_values[finite_positive]^2, lambda, rep.int(1, q), delta, control)
  }

  # The derivative is negligible (below abs_tol / 4) on balls whose probability
  # bound times the score bound is that small
  gradient_mu <- matrix(0, n_t, q)
  gradient_sigma <- matrix(0, n_t, q * (q + 1L) / 2L)
  rows <- which(finite_positive)
  if (length(rows)) {
    radii <- t_values[rows]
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
    rows <- rows[!(output_bound <= abs_tol / 4)]
  }
  if (length(rows)) {
    # Contrasts A, B and C on the scale max(lambda), each with its target
    # tolerance divided by its amplification in the derivative
    scale <- max(lambda)
    a <- lambda / scale
    y <- t_values[rows]^2 / scale
    pairs <- utils::combn(q, 2L)
    nt <- length(y)
    np <- ncol(pairs)
    amplification_A <- pmax(abs(nu / lambda), 1 / lambda)
    amplification_B <- pmax(1, nu^2 / lambda^2)
    amplification_C <- abs(nu[pairs[1L, ]] * nu[pairs[2L, ]] /
                             (lambda[pairs[1L, ]] * lambda[pairs[2L, ]]))
    amplification <- c(rep(amplification_A, each = nt),
                       rep(amplification_B, each = nt),
                       rep(pmax(1, amplification_C), each = nt))
    target <- abs_tol / pmax(1, amplification)
    integrand <- function(u) gaussian_joint_contrast_integrand(
      u, y, a, delta, pairs
    )
    # The nested infinite rule is cheap but often misses the tolerance; the
    # shared trapezoid then refines until it does
    total <- tryCatch(
      gaussian_joint_contrast_quadinf(integrand, target),
      error = function(error) gaussian_joint_contrast_trapezoid_refine(
        y, a, delta, pairs, target
      )
    )
    A <- matrix(total[seq_len(nt * q)], nt, q)
    B <- matrix(total[nt * q + seq_len(nt * q)], nt, q)
    C <- matrix(total[2L * nt * q + seq_len(nt * np)], nt, np)
    # Gradient in mu and heat identity dF/dSigma = (1/2) d^2F/dmu^2
    for (r in seq_len(nt)) {
      g <- (nu / lambda) * A[r, ]
      H <- matrix(0, q, q)
      diag(H) <- A[r, ] / lambda + (nu^2 / lambda^2) * B[r, ]
      for (k in seq_len(np)) {
        i <- pairs[1L, k]
        j <- pairs[2L, k]
        H[i, j] <- H[j, i] <-
          nu[[i]] * nu[[j]] / (lambda[[i]] * lambda[[j]]) * C[r, k]
      }
      gradient_mu[rows[[r]], ] <- drop(U %*% g)
      K <- 0.5 * U %*% H %*% t(U)
      gradient_sigma[rows[[r]], ] <- sym_score_to_vech(K)
    }
  }
  list(F = F_value, derivative = cbind(gradient_mu, gradient_sigma))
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
  list(
    q = q,
    lambda = lambda,
    h = h,
    delta = delta,
    scale = scale,
    condition_number = max(lambda) / lambda_min,
    log_a0 = 0.5 * sum(h * log(lambda_min / lambda)) - 0.5 * sum(delta)
  )
}
# One CompQuadForm method at threshold q: its CDF value (NA if the method fails or the value
# is not finite), ifault and abserr. A failed method only hands q to the next one, so its
# warnings are not reported.
mvnormal_quadform_try <- function(fun, q, canonical, ...) {
  result <- tryCatch(suppressWarnings(fun(q = q, lambda = canonical$lambda, h = canonical$h,
                                          delta = canonical$delta, ...)),
                     error = function(e) NULL)
  p <- if (is.null(result$Qq)) NA_real_ else as.numeric(1 - result$Qq)[1L]
  list(p = if (is.finite(p)) p else NA_real_,
       ifault = as.integer(result$ifault %||% NA_integer_),
       abserr = as.numeric(result$abserr)[1L])
}
# Fraction of draws <= q, by batches until every Clopper-Pearson half-width is at most
# mc_abs_error. Own seed; the caller's RNG kind and .Random.seed are restored on exit.
mvnormal_quadform_mc_cdf <- function(q, canonical, settings) {
  message(sprintf("Monte Carlo evaluation of %d quadratic-form probabilities (%s)",
                  length(q), settings$mc_label))
  had_rng <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_rng) old_rng <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_kind <- RNGkind()[[1L]]
  on.exit({
    RNGkind(old_kind)
    if (had_rng) {
      assign(".Random.seed", old_rng, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  set.seed(settings$mc_seed, kind = "Mersenne-Twister")
  alpha <- 1 - settings$mc_conf_level
  n_total <- 0L
  successes <- integer(length(q))
  repeat {
    batch <- settings$mc_batch_size
    draws <- numeric(batch)
    for (j in seq_along(canonical$lambda)) {
      draws <- draws + canonical$lambda[[j]] *
        stats::rchisq(batch, df = canonical$h[[j]], ncp = canonical$delta[[j]])
    }
    successes <- successes + findInterval(q, sort(draws))
    n_total <- n_total + batch
    lower <- ifelse(successes == 0L, 0,
                    stats::qbeta(alpha / 2, successes, n_total - successes + 1))
    upper <- ifelse(successes == n_total, 1,
                    stats::qbeta(1 - alpha / 2, successes + 1, n_total - successes))
    if (all((upper - lower) / 2 <= settings$mc_abs_error)) break
  }
  successes / n_total
}
# Farebrother (skipped for ill-conditioned forms), Imhof, Imhof with the rescue tolerance,
# Davies; NA if all fail, and then Monte Carlo. Farebrother and Davies need ifault = 0 and a
# value in [0, 1]; Imhof needs abserr <= rescue_abserr and a value within abserr of [0, 1].
mvnormal_quadform_one_auto <- function(q, canonical, settings) {
  by_ifault <- function(r) {
    if (identical(r$ifault, 0L) && is.finite(r$p) && r$p >= 0 && r$p <= 1) r$p else NA_real_
  }
  imhof <- function(epsabs, epsrel) {
    r <- mvnormal_quadform_try(CompQuadForm::imhof, q, canonical, epsabs = epsabs,
                               epsrel = epsrel, limit = settings$imhof_limit)
    e <- r$abserr
    if (is.finite(e) && e >= 0 && e <= settings$rescue_abserr && is.finite(r$p) &&
        r$p >= -e && r$p <= 1 + e) min(max(r$p, 0), 1) else NA_real_
  }
  ill <- canonical$condition_number > settings$condition_threshold ||
    canonical$log_a0 < settings$log_a0_threshold
  p <- if (ill) NA_real_ else by_ifault(mvnormal_quadform_try(
    CompQuadForm::farebrother, q, canonical, eps = settings$farebrother_eps,
    maxit = settings$farebrother_maxit, mode = 1L))
  if (is.na(p)) p <- imhof(settings$imhof_epsabs, settings$imhof_epsrel)
  if (is.na(p)) p <- imhof(settings$rescue_abserr, settings$rescue_abserr)
  if (is.na(p)) p <- by_ifault(mvnormal_quadform_try(
    CompQuadForm::davies, q, canonical, acc = settings$davies_acc, lim = settings$davies_lim))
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
                                    control = list()) {
  shift <- as.numeric(shift)
  t_values <- as.numeric(t_values)
  if (any(!is.finite(shift)) || any(!is.finite(t_values))) {
    stop("shift and t_values must be finite.")
  }
  nu <- as.vector(crossprod(eigenvectors_full, shift))
  null_const <- sum(nu[!positive_idx]^2)
  threshold_sq <- t_values^2 - null_const
  output <- numeric(length(t_values))
  # Rounding tolerance relative to the scale of t^2 (point mass when rank 0)
  positive <- threshold_sq >= -sqrt(.Machine$double.eps) * t_values^2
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
                                           positive_idx, control = list()) {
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
  positive <- threshold_sq >= -sqrt(.Machine$double.eps) * t_matrix^2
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
