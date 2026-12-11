run_fast_bootstrap <- function(
  weight_matrix,
  spec,
  data,
  control,
  ks_prep = NULL,
  cvm_prep = NULL,
  want_ks = FALSE,
  want_cvm = FALSE,
  theta_hat,
  n_cores = 1L
) {
  fast_prep <- spec$fast_multiplier_prepare(
    spec = spec,
    data = data,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control
  )
  # KS and CvM share one stream of sorted sample distances
  stream_prep <- prep_fast_sample_stream(
    as.matrix(fast_prep$S_obs), as.matrix(fast_prep$Vhat), fast_prep$Psi_aux,
    ks_prep %||% cvm_prep, fast_prep$D
  )

  n_reps <- nrow(weight_matrix)
  # Option gofmetric.chunk_size: lets the tests force several blocks
  chunk_size <- getOption("gofmetric.chunk_size") %||% 100L
  replicate_blocks <- split(seq_len(n_reps),
                            ceiling(seq_len(n_reps) / chunk_size))
  block_results <- map_checked_blocks(
    replicate_blocks,
    function(i) {
      fast_sample_ks_cvm_stats_cpp(
        centered_weight_block =
          weight_matrix[replicate_blocks[[i]], , drop = FALSE] - 1,
        stream_prep = stream_prep,
        compute_ks = want_ks,
        compute_cvm = want_cvm
      )
    },
    n_cores, "Fast bootstrap", isTRUE(control$progress_bar)
  )

  list(
    ks = if (want_ks) unlist(lapply(block_results, `[[`, "ks")),
    cvm = if (want_cvm) unlist(lapply(block_results, `[[`, "cvm")),
    derivative_mc_size = fast_prep$derivative_mc_size,
    derivative_mc_seed = fast_prep$derivative_mc_seed,
    vhat_method = fast_prep$vhat_method %||% NA_character_,
    Vhat_rcond = fast_prep$vhat_diagnostics$Vhat_rcond %||% NA_real_
  )
}
run_reestimated_bootstrap_chunks <- function(
  weight_matrix,
  spec,
  data,
  null,
  control,
  prep,
  want_ks,
  want_cvm,
  keep_bootstrap_thetas,
  theta_hat,
  n_cores = 1L
) {
  n_reps <- nrow(weight_matrix)
  show_progress <- isTRUE(control$progress_bar)
  # Option gofmetric.chunk_size: lets the tests force several blocks. With a
  # progress bar, about eight blocks per worker so that the bar moves.
  chunk_size <- getOption("gofmetric.chunk_size") %||%
    ceiling(n_reps / if (show_progress) 8L * n_cores else n_cores)
  chunk_ids <- split(seq_len(n_reps), ceiling(seq_len(n_reps) / chunk_size))
  map_checked_blocks(
    chunk_ids,
    function(i) {
      run_bootstrap_chunk(
        weight_chunk = weight_matrix[chunk_ids[[i]], , drop = FALSE],
        replicate_indices = chunk_ids[[i]],
        spec = spec,
        data = data,
        null = null,
        control = control,
        prep = prep,
        want_ks = want_ks,
        want_cvm = want_cvm,
        keep_bootstrap_thetas = keep_bootstrap_thetas,
        theta_start = theta_hat
      )
    },
    n_cores, "Reestimated bootstrap", show_progress
  )
}
