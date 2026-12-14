# Put the quadratic form sum_j lambda_j chi^2_1(delta_j) and its thresholds q
# in canonical form: scale the weights by their maximum and merge repeated
# weights into h degrees of freedom
mvnormal_quadform_canonicalize <- function(q, lambda, delta) {
  if (any(!is.finite(q))) stop("Quadratic-form thresholds must be finite.")
  if (any(!is.finite(lambda) | lambda <= 0)) {
    stop("Quadratic-form eigenvalues must be positive and finite.")
  }
  scale <- max(lambda)
  lambda <- lambda / scale
  q <- q / scale
  ordering <- order(lambda)
  lambda <- lambda[ordering]
  delta <- delta[ordering]
  starts <- c(TRUE, lambda[-1L] != lambda[-length(lambda)])
  groups <- cumsum(starts)
  lambda <- lambda[starts]
  h <- as.numeric(tabulate(groups))
  delta <- as.numeric(rowsum(delta, group = groups, reorder = FALSE)[, 1L])
  if (any(!is.finite(delta))) stop("Quadratic-form noncentralities must be finite.")
  lambda_min <- min(lambda)
  list(
    q = q,
    lambda = lambda,
    h = h,
    delta = delta,
    condition_number = max(lambda) / lambda_min,
    log_a0 = 0.5 * sum(h * log(lambda_min / lambda)) - 0.5 * sum(delta)
  )
}
# Run one CompQuadForm method at threshold q and return its CDF value, ifault
# and abserr. A failed method only hands q over to the next one, so its
# warnings are not reported.
mvnormal_quadform_try <- function(fun, q, canonical, ...) {
  result <- tryCatch(suppressWarnings(fun(q = q, lambda = canonical$lambda, h = canonical$h,
                                          delta = canonical$delta, ...)),
                     error = function(e) NULL)
  list(p = as.numeric(1 - result$Qq)[1L],
       ifault = as.integer(result$ifault %||% NA_integer_),
       abserr = as.numeric(result$abserr)[1L])
}
# Monte Carlo CDF of the quadratic form, with a fixed seed for reproducibility.
# Batches of draws are added until each 95% Clopper-Pearson interval has
# half-width <= 1e-4.
mvnormal_quadform_mc_cdf <- function(q, canonical) {
  batch <- 1000000L
  abs_error <- 1e-4
  message(sprintf("Monte Carlo evaluation of %d quadratic-form probabilities",
                  length(q)))
  restore_rng <- save_rng_state()
  old_kind <- RNGkind()[[1L]]
  on.exit({
    RNGkind(old_kind)
    restore_rng()
  })
  set.seed(20260725L, kind = "Mersenne-Twister")
  alpha <- 1 - 0.95
  n_total <- 0
  successes <- numeric(length(q))
  repeat {
    draws <- numeric(batch)
    for (j in seq_along(canonical$lambda)) {
      draws <- draws + canonical$lambda[[j]] *
        rchisq(batch, df = canonical$h[[j]], ncp = canonical$delta[[j]])
    }
    successes <- successes + findInterval(q, sort(draws))
    n_total <- n_total + batch
    lower <- ifelse(successes == 0L, 0,
                    qbeta(alpha / 2, successes, n_total - successes + 1))
    upper <- ifelse(successes == n_total, 1,
                    qbeta(1 - alpha / 2, successes + 1, n_total - successes))
    if (all((upper - lower) / 2 <= abs_error)) break
  }
  successes / n_total
}
# CDF at q from the first method that succeeds: Farebrother (skipped for
# ill-conditioned forms: condition number above 1e4 or log a0 below
# log(double.xmin)), Imhof (tolerances 1e-8, then 1e-4) and Davies (accuracy
# 1e-4). NA if all fail; the caller then uses Monte Carlo. Farebrother and
# Davies need ifault = 0 and a value in [0, 1]; Imhof needs abserr <= 1e-4 and
# a value within abserr of [0, 1].
mvnormal_quadform_one_auto <- function(q, canonical) {
  by_ifault <- function(r) {
    if (identical(r$ifault, 0L) && is.finite(r$p) && r$p >= 0 && r$p <= 1) r$p else NA_real_
  }
  imhof <- function(epsabs, epsrel) {
    r <- mvnormal_quadform_try(CompQuadForm::imhof, q, canonical, epsabs = epsabs,
                               epsrel = epsrel, limit = 20000L)
    e <- r$abserr
    if (is.finite(e) && e >= 0 && e <= 1e-4 && is.finite(r$p) &&
        r$p >= -e && r$p <= 1 + e) min(max(r$p, 0), 1) else NA_real_
  }
  ill <- canonical$condition_number > 1e4 ||
    canonical$log_a0 < log(.Machine$double.xmin)
  p <- if (ill) NA_real_ else by_ifault(mvnormal_quadform_try(
    CompQuadForm::farebrother, q, canonical, eps = 1e-8, maxit = 100000L,
    mode = 1L))
  if (is.na(p)) p <- imhof(1e-8, 1e-8)
  if (is.na(p)) p <- imhof(1e-4, 1e-4)
  if (is.na(p)) p <- by_ifault(mvnormal_quadform_try(
    CompQuadForm::davies, q, canonical, acc = 1e-4, lim = 200000L))
  p
}
# CDF at q of the quadratic form sum_j lambda_j chi^2_1(delta_j), using Monte
# Carlo where all the exact methods fail
mvnormal_quadform_cdf <- function(q, lambda, delta = rep(0, length(lambda))) {
  canonical <- mvnormal_quadform_canonicalize(q, lambda, delta)
  probability <- vapply(canonical$q, function(threshold) {
    if (threshold <= 0) {
      0
    } else if (length(canonical$lambda) == 1L) {
      pchisq(threshold / canonical$lambda, df = canonical$h,
                    ncp = canonical$delta)
    } else {
      mvnormal_quadform_one_auto(threshold, canonical)
    }
  }, numeric(1))
  need_mc <- which(!is.finite(probability))
  if (length(need_mc)) {
    probability[need_mc] <- mvnormal_quadform_mc_cdf(canonical$q[need_mc],
                                                     canonical)
  }
  probability
}
# Evaluate the profiles at the centers given by the rows of shift_matrix (mean
# minus center), one row of thresholds per center, under the Gaussian g of
# normalize_mvnormal_theta()
evaluate_mvnorm_profile <- function(shift_matrix, t_matrix, g) {
  nu <- shift_matrix %*% g$eigenvectors_full
  lambda <- g$eigenvalues_full
  output <- matrix(0, nrow(t_matrix), ncol(t_matrix))
  for (i in seq_len(nrow(t_matrix))) {
    output[i, ] <- mvnormal_quadform_cdf(t_matrix[i, ]^2, lambda, nu[i, ]^2 / lambda)
  }
  pmin(pmax(output, 0), 1)
}

# Normal profile at the scalar center omega
profile_normal <- function(omega, mu, sigma, t_values) {
  result <- numeric(length(t_values))
  valid_t <- t_values > 0
  result[valid_t] <- pnorm((omega + t_values[valid_t] - mu) / sigma) -
    pnorm((omega - t_values[valid_t] - mu) / sigma)
  result
}
