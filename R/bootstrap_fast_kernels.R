# In the fast process, sum (W_i - 1) within each ball and subtract the
# derivative correction (W - 1)' S_obs Vhat^(-1) D. Then divide by
# sqrt(n). The deterministic routes give D at the sorted distances of each
# center; score Monte Carlo estimates it by the auxiliary scores in each ball.
# Correction rows of center k by score Monte Carlo: the solved auxiliary
# scores accumulated up to each observed radius
fast_sample_correction <- function(stream_prep, k) {
  ordered <- stream_prep$Psi_aux_solved[stream_prep$aux_order_matrix[k, ], ,
                                        drop = FALSE]
  aux_cumpsi_solved <- matrix(apply(ordered, 2L, cumsum), nrow = nrow(ordered),
                              ncol = ncol(ordered)) / stream_prep$n_aux
  selected_counts <- findInterval(stream_prep$obs_sorted_distance_matrix[k, ],
                                  stream_prep$aux_sorted_distance_matrix[k, ])
  rbind(0, aux_cumpsi_solved)[selected_counts + 1L, , drop = FALSE]
}
# Score Monte Carlo corrections of all centers at once when they fit in memory
# (at most 500 centers and 128 MiB); NULL otherwise
build_fast_sample_correction_cache <- function(stream_prep) {
  dims <- dim(stream_prep$obs_sorted_distance_matrix)
  if (dims[1L] > 500L ||
      8 * prod(dims) * ncol(stream_prep$Psi_aux_solved) > 128 * 2^20) {
    return(NULL)
  }
  do.call(rbind, lapply(seq_len(dims[1L]), fast_sample_correction,
                        stream_prep = stream_prep))
}
prep_fast_sample_stream <- function(fast_prep, prep, spec, data, control) {
  n <- nrow(prep$order_matrix)
  vhat_inverse <- solve(fast_prep$Vhat, diag(ncol(fast_prep$Vhat)))
  stream_prep <- list(S_obs = as.matrix(fast_prep$S_obs),
                      obs_order_matrix = prep$order_matrix,
                      tie_end_matrix = prep$tie_end_matrix, n = n)
  if (is.null(fast_prep$aux_sample)) {
    derivative <- do.call(rbind, lapply(seq_len(n), function(i) {
      fast_prep$derivative(i, prep$sorted_distance_matrix[i, ])
    }))
    stream_prep$correction_cache <- derivative %*% t(vhat_inverse)
    return(stream_prep)
  }
  # Sorted distances from each center to the auxiliary sample
  aux <- sort_distance_matrix_rows(
    t(spec$distance_matrix(fast_prep$aux_sample, data, control)))
  stream_prep <- c(stream_prep, list(
    Psi_aux_solved = as.matrix(fast_prep$Psi_aux) %*% t(vhat_inverse),
    aux_order_matrix = aux$order_matrix,
    aux_sorted_distance_matrix = aux$sorted_distance_matrix,
    obs_sorted_distance_matrix = prep$sorted_distance_matrix,
    n_aux = nrow(fast_prep$Psi_aux)
  ))
  stream_prep["correction_cache"] <-
    list(build_fast_sample_correction_cache(stream_prep))
  stream_prep
}
# KS and CvM of a block of replicates: one kernel call with the cached
# corrections, otherwise one per center
fast_sample_ks_cvm_stats_cpp <- function(centered_weight_block, stream_prep) {
  weighted_scores <- centered_weight_block %*% stream_prep$S_obs
  cache <- stream_prep$correction_cache
  centers <- seq_len(nrow(stream_prep$obs_order_matrix))
  ks <- cvm_sum <- 0
  for (rows in if (is.null(cache)) centers else list(centers)) {
    value <- cpp_fast_sample_ks_cvm_stats_contiguous_double(
      centered_weights = centered_weight_block,
      score_block = weighted_scores,
      obs_order_matrix = stream_prep$obs_order_matrix[rows, , drop = FALSE],
      tie_end_matrix = stream_prep$tie_end_matrix[rows, , drop = FALSE],
      correction_matrix = cache %||% fast_sample_correction(stream_prep, rows)
    )
    ks <- pmax(ks, value$ks)
    cvm_sum <- cvm_sum + value$cvm_sum
  }
  list(ks = ks, cvm = cvm_sum / (stream_prep$n * stream_prep$n))
}
