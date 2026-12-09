build_fast_ks_indicator_matrix <- function(ks_prep) {
  n <- nrow(ks_prep$distance_matrix)
  threshold_matrix <- matrix(
    rep(as.numeric(ks_prep$t_grid), each = n),
    nrow = n,
    ncol = length(ks_prep$t_grid)
  )
  indicator_blocks <- lapply(seq_len(ncol(ks_prep$distance_matrix)), function(k) {
    distance_block <- matrix(
      rep.int(ks_prep$distance_matrix[, k], length(ks_prep$t_grid)),
      nrow = n,
      ncol = length(ks_prep$t_grid),
      byrow = FALSE
    )
    distance_block <= threshold_matrix
  })

  do.call(cbind, indicator_blocks) * 1
}
# Correction rows of center k: the solved derivative on the deterministic
# routes, otherwise the solved auxiliary scores accumulated up to each
# observed radius
# In the fast process, sum (W_i - 1) within each ball and subtract the
# derivative correction (W - 1)' S_obs Vhat^(-1) D. Then scale by
# m / (tau sqrt(n)).
fast_sample_correction <- function(stream_prep, k) {
  if (!is.null(stream_prep$derivative_sorted)) {
    n_thresholds <- ncol(stream_prep$obs_sorted_distance_matrix)
    rows <- (k - 1L) * n_thresholds + seq_len(n_thresholds)
    return(stream_prep$derivative_sorted[rows, , drop = FALSE] %*%
             t(stream_prep$vhat_inverse))
  }
  aux_cumpsi_solved <- col_cumsums_base(
    stream_prep$Psi_aux_solved[stream_prep$aux_order_matrix[k, ], , drop = FALSE]
  ) / stream_prep$n_aux
  selected_counts <- findInterval(stream_prep$obs_sorted_distance_matrix[k, ],
                                  stream_prep$aux_sorted_distance_matrix[k, ])
  rbind(0, aux_cumpsi_solved)[selected_counts + 1L, , drop = FALSE]
}
# Corrections of all centers at once when they fit in memory (at most 500
# centers and 128 MiB); NULL otherwise
build_fast_sample_correction_cache <- function(stream_prep) {
  dims <- dim(stream_prep$obs_sorted_distance_matrix)
  if (dims[1L] > 500L ||
      8 * prod(dims) * ncol(stream_prep$vhat_inverse) > 128 * 2^20) {
    return(NULL)
  }
  if (!is.null(stream_prep$derivative_sorted)) {
    return(stream_prep$derivative_sorted %*% t(stream_prep$vhat_inverse))
  }
  do.call(rbind, lapply(seq_len(dims[1L]), fast_sample_correction,
                        stream_prep = stream_prep))
}
prep_fast_sample_stream <- function(
  S_obs,
  Vhat,
  Psi_aux,
  sample_grid,
  derivative_prep,
  stat
) {
  label <- if (stat == "ks") "sample-KS" else "CvM"
  vhat_inverse <- fast_solve_vhat(
    Vhat, diag(ncol(Vhat)), label = paste("the fast", label, "inverse")
  )
  sorted_distances <- sample_grid$sorted_distance_matrix
  # Deterministic routes carry the derivative; score MC the auxiliary scores
  deterministic <- !is.null(derivative_prep$derivative_sorted)
  stream_prep <- list(
    mode = if (stat == "ks") "sample_points_unique_distances_streamed" else
      "sample_points_unique_distances_sorted_rows",
    S_obs = as.matrix(S_obs),
    vhat_inverse = vhat_inverse,
    derivative_sorted = if (deterministic)
      as.matrix(derivative_prep$derivative_sorted),
    Psi_aux_solved = if (!deterministic)
      as.matrix(Psi_aux) %*% t(vhat_inverse),
    aux_order_matrix = derivative_prep$aux_order_matrix,
    aux_sorted_distance_matrix = derivative_prep$aux_sorted_distance_matrix,
    obs_order_matrix = sample_grid$order_matrix,
    obs_sorted_distance_matrix = sorted_distances,
    tie_end_matrix = build_sorted_tie_end_matrix(sorted_distances),
    n = nrow(S_obs),
    n_aux = if (deterministic) 0L else nrow(Psi_aux)
  )
  stream_prep["correction_cache"] <-
    list(build_fast_sample_correction_cache(stream_prep))
  stream_prep
}
fast_sample_ks_cvm_stats_cpp <- function(
  centered_weight_block,
  stream_prep,
  scale_factor,
  compute_ks = TRUE,
  compute_cvm = TRUE
) {
  weighted_scores <- centered_weight_block %*% stream_prep$S_obs
  n_reps <- nrow(centered_weight_block)
  ks <- if (compute_ks) rep.int(0, n_reps)
  cvm_sum <- if (compute_cvm) rep.int(0, n_reps)
  add <- function(obs_order_matrix, tie_end_matrix, correction_matrix) {
    value <- cpp_fast_sample_ks_cvm_stats_contiguous_double(
      centered_weights = centered_weight_block,
      score_block = weighted_scores,
      obs_order_matrix = obs_order_matrix,
      tie_end_matrix = tie_end_matrix,
      correction_matrix = correction_matrix,
      scale_factor = scale_factor,
      compute_ks = compute_ks,
      compute_cvm = compute_cvm
    )
    if (compute_ks) ks <<- pmax(ks, value$ks)
    if (compute_cvm) cvm_sum <<- cvm_sum + value$cvm_sum
  }
  # With the correction cache, one call covers all the centers
  if (!is.null(stream_prep$correction_cache)) {
    add(stream_prep$obs_order_matrix, stream_prep$tie_end_matrix,
        stream_prep$correction_cache)
  } else {
    for (i in seq_len(nrow(stream_prep$obs_order_matrix))) {
      add(stream_prep$obs_order_matrix[i, , drop = FALSE],
          stream_prep$tie_end_matrix[i, , drop = FALSE],
          fast_sample_correction(stream_prep, i))
    }
  }
  list(ks = ks,
       cvm = if (compute_cvm) cvm_sum / (stream_prep$n * stream_prep$n))
}
