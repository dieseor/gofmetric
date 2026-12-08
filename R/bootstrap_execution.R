run_fast_bootstrap <- function(
  weight_matrix,
  spec,
  data,
  fast_options,
  control,
  scale_factor,
  ks_prep = NULL,
  cvm_prep = NULL,
  want_ks = FALSE,
  want_cvm = FALSE,
  theta_hat,
  keep_bootstrap_thetas = FALSE,
  n_cores = 1L
) {
  fast_prep <- spec$fast_multiplier_prepare(
    data = data,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control
  )
  S_obs <- as.matrix(fast_prep$S_obs)
  Vhat <- as.matrix(fast_prep$Vhat)

  # KS on a fixed grid: indicator processes minus their linear correction.
  # Otherwise KS and CvM share one stream of sorted sample distances.
  H_ks <- NULL
  stream_prep <- NULL
  if (want_ks && identical(ks_prep$ks_grid_mode, "fixed")) {
    H_ks <- build_fast_ks_indicator_matrix(ks_prep) - S_obs %*% fast_solve_vhat(
      Vhat,
      t(as.matrix(fast_prep$D_ks)),
      label = "the fast KS correction"
    )
  } else if (want_ks) {
    stream_prep <- prep_fast_sample_stream(
      S_obs, Vhat, as.matrix(fast_prep$Psi_aux), ks_prep,
      fast_prep$D_ks, stat = "ks", control = control
    )
  } else {
    stream_prep <- prep_fast_sample_stream(
      S_obs, Vhat, fast_prep$Psi_aux, cvm_prep,
      fast_prep$D_cvm, stat = "cvm", control = control
    )
  }
  if (isTRUE(control$.gof_explicit_cache) &&
      is.null(stream_prep$correction_cache) ==
        (fast_options$cache_corrections == "true")) {
    stop("control$fast_multiplier_cache_corrections cannot be honored on ",
         "this fast route. Use 'auto'.", call. = FALSE)
  }

  n_reps <- nrow(weight_matrix)
  ks_values <- if (want_ks) rep(NA_real_, n_reps) else NULL
  cvm_values <- if (want_cvm) rep(NA_real_, n_reps) else NULL
  chunk_size <- control$fast_bootstrap_chunk_size %||% NULL
  if (is.null(chunk_size) && !is.null(stream_prep)) {
    chunk_size <- 100L
  }
  if (!is.null(chunk_size)) {
    chunk_size <- as.integer(chunk_size)
  }
  n_cores <- max(1L, as.integer(n_cores))
  replicate_blocks <- if (is.null(chunk_size)) {
    split(seq_len(n_reps),
          rep(seq_len(min(n_cores, n_reps)), length.out = n_reps))
  } else {
    split(seq_len(n_reps), ceiling(seq_len(n_reps) / chunk_size))
  }
  fast_state <- list(   # references to the prepared objects, not copies
    want_ks = want_ks, want_cvm = want_cvm, scale_factor = scale_factor,
    n_obs = nrow(S_obs), stream_prep = stream_prep, H_ks = H_ks)
  fast_payload <- function(i) list(
    indices = replicate_blocks[[i]],
    weights = weight_matrix[replicate_blocks[[i]], , drop = FALSE])
  run_fast_block <- function(i) run_fast_bootstrap_block(fast_state,
                                                         fast_payload(i))
  show_progress <- isTRUE(control$progress_bar %||% FALSE)
  progress_label <- "bootstrap"
  block_results <- map_checked_blocks(
    replicate_blocks, run_fast_block, n_cores, "Fast bootstrap", show_progress, progress_label,
    psock = list(fun = run_fast_bootstrap_block,
                 state = prune_fast_state(fast_state), payload = fast_payload)
  )
  for (i in seq_along(replicate_blocks)) {
    block_result <- block_results[[i]]
    idx <- replicate_blocks[[i]]
    if (want_ks) {
      ks_values[idx] <- block_result$ks
    }
    if (want_cvm) {
      cvm_values[idx] <- block_result$cvm
    }
  }

  list(
    ks = ks_values,
    cvm = cvm_values,
    theta = if (keep_bootstrap_thetas) vector("list", 0L) else NULL,
    derivative_mc_size = fast_prep$derivative_mc_size,
    derivative_mc_seed = fast_prep$derivative_mc_seed,
    vhat_method = fast_prep$vhat_method %||% NA_character_,
    Vhat_rcond = fast_prep$vhat_diagnostics$Vhat_rcond %||% NA_real_
  )
}
run_fast_bootstrap_block <- function(state, payload) {
  centered_weight_block <- payload$weights - 1
  if (!is.null(state$stream_prep)) {
    stats <- fast_sample_ks_cvm_stats_cpp(
      centered_weight_block = centered_weight_block,
      stream_prep = state$stream_prep,
      scale_factor = state$scale_factor,
      compute_ks = state$want_ks,
      compute_cvm = state$want_cvm
    )
    return(list(indices = payload$indices, ks = stats$ks, cvm = stats$cvm))
  }
  # Evaluate KS on the fixed grid by a matrix product
  out_ks <- numeric(length(payload$indices))
  for (j in seq_along(payload$indices)) {
    centered_weights <- as.numeric(centered_weight_block[j, ])
    process_ks <-
      state$scale_factor * drop(crossprod(centered_weights, state$H_ks)) /
      sqrt(state$n_obs)
    out_ks[[j]] <- max(abs(process_ks))
  }
  list(indices = payload$indices, ks = out_ks, cvm = NULL)
}
# Omit unused matrices before serializing the PSOCK worker state.
prune_fast_state <- function(state) {
  # The correction cache already contains the auxiliary contribution
  if (!is.null(state$stream_prep$correction_cache)) {
    state$stream_prep[c("Psi_aux_solved", "aux_order_matrix",
                        "aux_sorted_distance_matrix")] <- list(NULL)
  }
  state
}
run_reestimated_bootstrap_chunks <- function(
  weight_matrix,
  spec,
  data,
  null,
  control,
  scale_factor,
  ks_prep,
  cvm_prep,
  want_ks,
  want_cvm,
  fuse_sample_ks_cvm = FALSE,
  keep_bootstrap_thetas,
  theta_hat,
  n_cores = 1L,
  zero_multiplier_rows = integer()
) {
  n_reps <- nrow(weight_matrix)
  n_cores_effective <- min(max(1L, as.integer(n_cores)), n_reps)
  show_progress <- isTRUE(control$progress_bar %||% FALSE)
  progress_label <- "bootstrap"
  chunk_size <- control$reestimated_bootstrap_chunk_size %||% NULL
  if (is.null(chunk_size)) {
    if (show_progress) {
      target_chunks <- max(n_cores_effective, 8L * n_cores_effective)
      chunk_size <- max(1L, ceiling(n_reps / target_chunks))
    } else {
      chunk_size <- ceiling(n_reps / n_cores_effective)
    }
  }
  chunk_size <- as.integer(chunk_size)
  chunk_starts <- seq.int(1L, n_reps, by = chunk_size)
  chunk_ids <- lapply(chunk_starts, function(start_idx) {
    seq.int(start_idx, min(start_idx + chunk_size - 1L, n_reps))
  })
  weight_chunks <- lapply(chunk_ids, function(indices) {
    weight_matrix[indices, , drop = FALSE]
  })
  replicate_index_chunks <- unname(chunk_ids)
  reest_state <- list(
    spec = spec,
    data = data,
    null = null,
    control = control,
    scale_factor = scale_factor,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    want_ks = want_ks,
    want_cvm = want_cvm,
    fuse_sample_ks_cvm = fuse_sample_ks_cvm,
    keep_bootstrap_thetas = keep_bootstrap_thetas,
    theta_hat = theta_hat,
    zero_multiplier_rows = zero_multiplier_rows
  )
  reest_payload <- function(i) list(weights = weight_chunks[[i]],
                                    indices = replicate_index_chunks[[i]])
  task_fun <- function(i) run_reestimated_bootstrap_block(reest_state,
                                                          reest_payload(i))
  map_checked_blocks(chunk_ids, task_fun, n_cores_effective, "Reestimated bootstrap",
                     show_progress, progress_label,
                     psock = list(fun = run_reestimated_bootstrap_block,
                                  state = reest_state, payload = reest_payload))
}
run_reestimated_bootstrap_block <- function(state, payload) {
  run_bootstrap_chunk(
    weight_chunk = payload$weights,
    spec = state$spec,
    data = state$data,
    null = state$null,
    control = state$control,
    scale_factor = state$scale_factor,
    ks_prep = state$ks_prep,
    cvm_prep = state$cvm_prep,
    want_ks = state$want_ks,
    want_cvm = state$want_cvm,
    fuse_sample_ks_cvm = state$fuse_sample_ks_cvm,
    keep_bootstrap_thetas = state$keep_bootstrap_thetas,
    theta_start = state$theta_hat,
    replicate_indices = payload$indices,
    zero_multiplier_rows = state$zero_multiplier_rows
  )
}
