# Gauss-Legendre rules are the Gauss-Jacobi rules with alpha = beta = 0. They
# are cached because the profiles reuse a few orders many times.
gauss_legendre_cache <- new.env(parent = emptyenv())
gauss_legendre <- function(n) {
  key <- as.character(n)
  if (is.null(gauss_legendre_cache[[key]])) {
    rule <- beta_mixture2_gauss_jacobi(n, 0, 0)
    rule$weights <- 2 * rule$weights
    gauss_legendre_cache[[key]] <- rule
  }
  gauss_legendre_cache[[key]]
}
softplus <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))
inverse_softplus <- function(x) x + log(-expm1(-x))
rotational_logsumexp2 <- function(log_x, log_y) {
  m <- pmax(log_x, log_y)
  out <- m + log(exp(log_x - m) + exp(log_y - m))
  infinite <- is.infinite(m)
  out[infinite] <- m[infinite]
  out
}
rotational_clamp_unit_interval <- function(x, eps = 1e-12) {
  pmin(pmax(as.numeric(x), eps), 1 - eps)
}
rotational_bounded_weight <- function(eta, weight_eps = 1e-6) {
  pmin(pmax(plogis(eta), weight_eps), 1 - weight_eps)
}
rotational_positive_parameter <- function(log_value,
                                          lower = 1e-6,
                                          upper = 1e6) {
  pmin(pmax(exp(log_value), lower), upper)
}
# Data of the rotational S^2 models (cardioid, small circle, uniform-beta
# mixture, and the spatial part of the time mixture) as unit rows
normalize_s2_data <- function(data, control = list(), common_radius = TRUE) {
  x <- jp_normalize_unit_matrix(data, "data", min_ncol = 2L,
                                common_radius = common_radius)
  if (ncol(x) != 3L) {
    stop("data must be a non-empty S^2 sample with three columns.")
  }
  x
}
rotational_weighted_quantile <- function(x, weights, prob) {
  x <- as.numeric(x)
  weights <- as.numeric(weights)
  prob <- as.numeric(prob)

  if (length(prob) != 1L || !is.finite(prob) || prob < 0 || prob > 1) {
    stop("prob must be a finite scalar in [0, 1].")
  }

  ord <- order(x)
  x_sorted <- x[ord]
  w_sorted <- weights[ord]
  cum_weights <- cumsum(w_sorted)
  total <- cum_weights[[length(cum_weights)]]
  x_sorted[[which(cum_weights >= prob * total)[[1L]]]]
}
rotational_weighted_covariance_matrix <- function(x, weights) {
  x <- as.matrix(x)
  weights <- as.numeric(weights)
  center <- colSums(x * weights)
  centered <- sweep(x, 2L, center, FUN = "-")
  crossprod(sweep(centered, 1L, sqrt(weights), FUN = "*"))
}
rotational_unit_vector_fallback <- function(
  x,
  fallback = c(0, 0, 1),
  tol = 1e-12
) {
  x <- as.numeric(x)
  norm_x <- sqrt(sum(x^2))
  if (!is.finite(norm_x) || norm_x <= tol) {
    fallback <- as.numeric(fallback)
    fallback / sqrt(sum(fallback^2))
  } else {
    x / norm_x
  }
}
rotational_unique_mu_candidates <- function(
  mu_candidates,
  tol = 1e-8
) {
  out <- list()
  for (mu in mu_candidates) {
    mu_vec <- rotational_unit_vector_fallback(mu)
    keep <- TRUE
    if (length(out) > 0L) {
      for (existing in out) {
        if (max(abs(mu_vec - existing)) <= tol ||
            max(abs(mu_vec + existing)) <= tol) {
          keep <- FALSE
          break
        }
      }
    }
    if (keep) {
      out[[length(out) + 1L]] <- mu_vec
    }
  }
  out
}
