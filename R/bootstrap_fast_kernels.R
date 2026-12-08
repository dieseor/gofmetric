build_fast_ks_indicator_matrix <- function(ks_prep) {
  n <- nrow(ks_prep$distance_matrix)
  threshold_matrix <- matrix(rep(as.numeric(ks_prep$t_grid), each = n),
                             nrow = n, ncol = length(ks_prep$t_grid))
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
resolve_fast_sample_correction_cache <- function(n_centers,
                                                 n_thresholds,
                                                 n_parameters,
                                                 control = list()) {
  n_centers <- as.integer(n_centers)
  n_thresholds <- as.integer(n_thresholds)
  n_parameters <- as.integer(n_parameters)

  requested <- normalize_fast_cache(
    control$fast_multiplier_cache_corrections %||% "auto"
  )
  n_max <- 500L
  max_bytes <- 128 * 1024^2

  bytes <- as.double(n_centers) * as.double(n_thresholds) *
    as.double(n_parameters) * 8
  enabled <- if (identical(requested, "true")) {
    TRUE
  } else if (identical(requested, "false")) {
    FALSE
  } else {
    n_centers <= n_max && bytes <= max_bytes
  }

  list(enabled = enabled, bytes = bytes, requested = requested,
       max_bytes = max_bytes, n_max = n_max)
}
build_fast_sample_correction_cache <- function(Psi_aux_solved, aux_order_matrix,
                                               aux_sorted_distance_matrix,
                                               obs_sorted_distance_matrix,
                                               control = list()) {
  Psi_aux_solved <- as.matrix(Psi_aux_solved)
  aux_order_matrix <- as.matrix(aux_order_matrix)
  aux_sorted_distance_matrix <- as.matrix(aux_sorted_distance_matrix)
  obs_sorted_distance_matrix <- as.matrix(obs_sorted_distance_matrix)
  n_centers <- nrow(obs_sorted_distance_matrix)
  n_thresholds <- ncol(obs_sorted_distance_matrix)
  n_aux <- nrow(Psi_aux_solved)
  n_parameters <- ncol(Psi_aux_solved)


  decision <- resolve_fast_sample_correction_cache(n_centers = n_centers,
                                                   n_thresholds = n_thresholds,
                                                   n_parameters = n_parameters,
                                                   control = control)
  if (!isTRUE(decision$enabled)) {
    return(NULL)
  }

  values <- matrix(0, nrow = n_centers * n_thresholds, ncol = n_parameters)
  for (k in seq_len(n_centers)) {
    aux_cumpsi_solved <- col_cumsums_base(
      Psi_aux_solved[aux_order_matrix[k, ], , drop = FALSE]
    ) / n_aux
    aux_basis_full <- rbind(0, aux_cumpsi_solved)
    selected_counts <- findInterval(obs_sorted_distance_matrix[k, ],
                                    aux_sorted_distance_matrix[k, ])
    idx <- ((k - 1L) * n_thresholds + 1L):(k * n_thresholds)
    values[idx, ] <- aux_basis_full[selected_counts + 1L, , drop = FALSE]
  }

  list(values = values, bytes = decision$bytes, requested = decision$requested,
       n_max = decision$n_max)
}
get_fast_sample_correction <- function(stream_prep, center_idx) {
  correction_cache <- stream_prep$correction_cache
  n_thresholds <- ncol(stream_prep$obs_sorted_distance_matrix)
  if (!is.null(correction_cache)) {
    idx <- ((center_idx - 1L) * n_thresholds + 1L):(center_idx * n_thresholds)
    return(correction_cache$values[idx, , drop = FALSE])
  }

  aux_order <- stream_prep$aux_order_matrix[center_idx, ]
  aux_cumpsi_solved <- col_cumsums_base(
    stream_prep$Psi_aux_solved[aux_order, , drop = FALSE]
  ) / stream_prep$n_aux
  aux_basis_full <- rbind(0, aux_cumpsi_solved)
  selected_counts <- findInterval(
    stream_prep$obs_sorted_distance_matrix[center_idx, ],
    stream_prep$aux_sorted_distance_matrix[center_idx, ]
  )
  aux_basis_full[selected_counts + 1L, , drop = FALSE]
}
prep_fast_sample_stream <- function(S_obs, Vhat, Psi_aux, sample_grid,
                                        derivative_prep, stat, control = list()) {
  label <- if (stat == "ks") "sample-KS" else "CvM"
  if (stat == "cvm" &&
      (!is.list(derivative_prep) ||
       !identical(derivative_prep$mode,
                  "sample_points_unique_distances_sorted_rows") ||
       is.null(sample_grid))) {
    stop("Fast CvM requires sorted sample distances.")
  }
  vhat_inverse <- fast_solve_vhat(
    Vhat, diag(ncol(Vhat)), label = paste("the fast", label, "inverse")
  )
  sorted_distances <- sample_grid$sorted_distance_matrix
  if (!is.null(derivative_prep$derivative_sorted)) {
    derivative_sorted <- as.matrix(derivative_prep$derivative_sorted)
    n_centers <- nrow(sorted_distances)
    correction_values <- derivative_sorted %*% t(vhat_inverse)
    correction_cache <- list(
      values = correction_values,
      bytes = as.double(length(correction_values)) * 8,
      requested = "deterministic", n_max = n_centers
    )
    Psi_aux_solved <- NULL
    n_aux <- 0L
  } else {
    Psi_aux_solved <- as.matrix(Psi_aux) %*% t(vhat_inverse)
    n_aux <- nrow(Psi_aux)
    correction_cache <- build_fast_sample_correction_cache(
      Psi_aux_solved = Psi_aux_solved,
      aux_order_matrix = derivative_prep$aux_order_matrix,
      aux_sorted_distance_matrix = derivative_prep$aux_sorted_distance_matrix,
      obs_sorted_distance_matrix = sorted_distances,
      control = control
    )
  }
  list(
    mode = if (stat == "ks") "sample_points_unique_distances_streamed" else
      "sample_points_unique_distances_sorted_rows",
    S_obs = as.matrix(S_obs),
    Psi_aux_solved = Psi_aux_solved,
    aux_order_matrix = derivative_prep$aux_order_matrix,
    aux_sorted_distance_matrix = derivative_prep$aux_sorted_distance_matrix,
    obs_order_matrix = sample_grid$order_matrix,
    obs_sorted_distance_matrix = sorted_distances,
    tie_end_matrix = build_sorted_tie_end_matrix(sorted_distances),
    n = nrow(S_obs),
    n_aux = n_aux,
    correction_cache = correction_cache
  )
}
fast_sample_ks_cvm_stats_cpp <- function(centered_weight_block, stream_prep,
                                         scale_factor, compute_ks = TRUE,
                                         compute_cvm = TRUE) {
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
        stream_prep$correction_cache$values)
  } else {
    for (i in seq_len(nrow(stream_prep$obs_order_matrix))) {
      add(stream_prep$obs_order_matrix[i, , drop = FALSE],
          stream_prep$tie_end_matrix[i, , drop = FALSE],
          get_fast_sample_correction(stream_prep, i))
    }
  }
  list(ks = ks,
       cvm = if (compute_cvm) cvm_sum / (stream_prep$n * stream_prep$n))
}
