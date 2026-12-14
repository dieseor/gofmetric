# Fast multiplier bootstrap: within each ball, sum (W_i - 1), subtract the
# estimation correction (W - 1)' S_obs Vhat^(-1) D and divide by sqrt(n). The
# profile derivative D is either computed at the sorted distances of each
# center or estimated by score Monte Carlo from the auxiliary scores in each
# ball.

# Correction rows of center k at its sorted radii: from the profile derivative
# or, by score Monte Carlo, from the auxiliary scores accumulated up to each
# radius
fast_sample_correction <- function(stream_prep, k) {
  if (!is.null(stream_prep$derivative)) {
    rows <- (k - 1L) * stream_prep$n + seq_len(stream_prep$n)
    return(stream_prep$derivative[rows, , drop = FALSE] %*%
             stream_prep$vhat_inverse_t)
  }
  ordered <- stream_prep$Psi_aux_solved[stream_prep$aux_order_matrix[k, ], ,
                                        drop = FALSE]
  aux_cumpsi_solved <- matrix(apply(ordered, 2L, cumsum), nrow = nrow(ordered),
                              ncol = ncol(ordered)) / stream_prep$n_aux
  selected_counts <- findInterval(stream_prep$obs_sorted_distance_matrix[k, ],
                                  stream_prep$aux_sorted_distance_matrix[k, ])
  rbind(0, aux_cumpsi_solved)[selected_counts + 1L, , drop = FALSE]
}
# Compute the corrections of all centers at once when they fit in memory (at
# most 500 centers and 128 MiB); otherwise return NULL
build_fast_sample_correction_cache <- function(stream_prep) {
  dims <- dim(stream_prep$obs_order_matrix)
  if (dims[1L] > 500L ||
      8 * prod(dims) * ncol(stream_prep$S_obs) > 128 * 2^20) {
    return(NULL)
  }
  if (!is.null(stream_prep$derivative)) {
    return(stream_prep$derivative %*% stream_prep$vhat_inverse_t)
  }
  do.call(rbind, lapply(seq_len(dims[1L]), fast_sample_correction,
                        stream_prep = stream_prep))
}
# Precompute what the fast bootstrap needs for every center: the sorted sample,
# the scores and the estimation corrections (cached if they fit in memory)
prep_fast_sample_stream <- function(fast_prep, prep, spec, data, control) {
  n <- nrow(prep$order_matrix)
  condition <- check_fast_vhat(fast_prep$Vhat, "fast multiplier preparation")
  vhat_inverse_t <- t(solve(fast_prep$Vhat, diag(ncol(fast_prep$Vhat))))
  stream_prep <- list(S_obs = fast_prep$S_obs,
                      obs_order_matrix = prep$order_matrix,
                      tie_end_matrix = prep$tie_end_matrix, n = n,
                      Vhat_rcond = condition)
  if (is.null(fast_prep$aux_sample)) {
    derivative <- do.call(rbind, lapply(seq_len(n), function(i) {
      fast_prep$derivative(i, prep$sorted_distance_matrix[i, ])
    }))
    correction_prep <- list(derivative = derivative, vhat_inverse_t = vhat_inverse_t)
  } else {
    # Sorted distances from each center to the auxiliary sample
    aux <- sort_distance_matrix_rows(
      t(spec$distance_matrix(fast_prep$aux_sample, data, control)), ties = FALSE)
    correction_prep <- list(
      Psi_aux_solved = fast_prep$Psi_aux %*% vhat_inverse_t,
      aux_order_matrix = aux$order_matrix,
      aux_sorted_distance_matrix = aux$sorted_distance_matrix,
      obs_sorted_distance_matrix = prep$sorted_distance_matrix,
      n_aux = nrow(fast_prep$Psi_aux)
    )
  }
  cache <- build_fast_sample_correction_cache(c(stream_prep, correction_prep))
  c(stream_prep, if (is.null(cache)) correction_prep else
    list(correction_cache = cache))
}
# Compute KS and CvM for a block of replicates: one kernel call with the cached
# corrections, otherwise one call per center
fast_sample_ks_cvm_stats_cpp <- function(centered_weight_block, stream_prep,
                                        scale_factor = 1) {
  weighted_scores <- centered_weight_block %*% stream_prep$S_obs
  cache <- stream_prep$correction_cache
  centers <- seq_len(nrow(stream_prep$obs_order_matrix))
  ks <- cvm_sum <- 0
  for (rows in if (is.null(cache)) centers else list(centers)) {
    value <- cpp_fast_sample_ks_cvm_stats_contiguous_double(
      centered_weights = centered_weight_block,
      weighted_scores = weighted_scores,
      obs_order_matrix = stream_prep$obs_order_matrix[rows, , drop = FALSE],
      tie_end_matrix = stream_prep$tie_end_matrix[rows, , drop = FALSE],
      correction_matrix = cache %||% fast_sample_correction(stream_prep, rows),
      scale_factor = scale_factor
    )
    ks <- pmax(ks, value$ks)
    cvm_sum <- cvm_sum + value$cvm_sum
  }
  list(ks = ks, cvm = cvm_sum / (stream_prep$n * stream_prep$n))
}

# Draw the auxiliary sample for score Monte Carlo (control$derivative_mc_size
# points, by default `size`). With control$derivative_mc_seed, the draw is
# reproducible and the caller's RNG state is restored afterwards.
draw_derivative_sample <- function(control, size, draw) {
  size <- as.integer(control$derivative_mc_size %||% size)
  seed <- control$derivative_mc_seed
  if (!is.null(seed)) {
    seed <- as.integer(seed)
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
    set.seed(seed)
  }
  list(aux_sample = draw(size), derivative_mc_size = size,
       derivative_mc_seed = seed)
}
# Stop unless Vhat is finite, positive definite and well conditioned: its
# reciprocal condition number must exceed 1e-12, to retain about four
# significant digits in double precision
check_fast_vhat <- function(Vhat, label) {
  if (any(!is.finite(Vhat))) {
    stop("The ", label, " produced a non-finite Vhat.", call. = FALSE)
  }
  min_eigenvalue <- min(eigen((Vhat + t(Vhat)) / 2, symmetric = TRUE,
                              only.values = TRUE)$values)
  rcond_value <- rcond(Vhat)
  if (min_eigenvalue <= 0 || rcond_value <= 1e-12) {
    stop(sprintf(paste("The %s produced a singular, indefinite or",
                       "ill-conditioned Vhat: min_eigenvalue = %.6e,",
                       "rcond = %.6e."),
                 label, min_eigenvalue, rcond_value), call. = FALSE)
  }
  rcond_value
}
# Prepare score Monte Carlo: estimate the profile derivative
# E[1{d(omega, X) <= t} psi(X)] under the fitted model with an auxiliary
# sample, which also estimates Vhat = E[psi psi'] when it is not given
prep_fast_score_model <- function(data, control, score_matrix_fn, sample_fn,
                                  Vhat = NULL,
                                  vhat_method = "score_outer_product",
                                  default_mc_size = 1000L) {
  S_obs <- as.matrix(score_matrix_fn(data))
  aux <- draw_derivative_sample(control, default_mc_size, sample_fn)
  Psi_aux <- as.matrix(score_matrix_fn(aux$aux_sample))
  Vhat <- Vhat %||% (crossprod(Psi_aux) / nrow(Psi_aux))
  c(aux, list(S_obs = S_obs, Vhat = Vhat, Psi_aux = Psi_aux,
              vhat_method = vhat_method))
}

# Integrate the columns of `integrands` over `grid` by the trapezoidal rule,
# from its start to each point of `xout` (constant beyond the grid)
profile_deriv_moments <- function(grid, integrands, xout) {
  increments <- 0.5 * diff(grid) *
    (integrands[-1L, , drop = FALSE] +
       integrands[-nrow(integrands), , drop = FALSE])
  cumulative <- rbind(0, apply(increments, 2L, cumsum))
  matrix(apply(cumulative, 2L, function(y) {
    approx(grid, y, xout, rule = 2L, ties = "ordered")$y
  }), nrow = length(xout))
}
# Set the profile to 0 at the radii `zero` and to 1 at the radii `full`, with
# null derivative at both, and clamp it to [0, 1]
profile_deriv_finish <- function(F_value, derivative, zero, full) {
  F_value[zero] <- 0
  F_value[full] <- 1
  derivative[zero | full, ] <- 0
  list(F = pmin(pmax(F_value, 0), 1), derivative = derivative)
}

# Set to zero a computed square that is negative only by roundoff; stop if it
# is clearly negative
profile_deriv_nonnegative_square <- function(value, scale, label) {
  if (!is.finite(value)) {
    stop(sprintf("The computed %s is not finite.", label))
  }
  if (value < -1e-10 * max(1, abs(scale))) {
    stop(sprintf(paste("The computed %s = %.17g is substantially negative;",
                       "the supplied parameters are incompatible."),
                 label, value))
  }
  max(value, 0)
}
