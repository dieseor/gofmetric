multiplier_bootstrap_gof <- function(data, spec, null, statistics, B, alpha,
                                     n_cores, seed, bootstrap_method, keep,
                                     control) {
  # Arguments are validated by gof_test()
  # Restore the caller's RNG state when a seed is supplied
  if (!is.null(seed)) {
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
  }
  B <- as.integer(B)
  statistics <- intersect(c("ks", "cvm"), statistics)
  progress <- isTRUE(control$progress_bar)
  # optim options of the observed fit; run_bootstrap_chunk sets the refit ones.
  # Fits read control[["optim"]], as control$optim partially matches
  # optim_control.
  control$optim <- control$optim_control$observed
  data <- spec$normalize_data(data, control)

  ## Observed statistics
  # Use the specified parameter under a simple null, or fit under a composite null
  theta_hat <- spec$fit_theta(data = data, weights = NULL, null = null,
                              control = control)
  # Refit when the fitted parameter makes the fast correction nonregular
  fallback_reason <- if (bootstrap_method == "fast") {
    spec$fast_multiplier_fallback(theta_hat)
  }
  fallback <- !is.null(fallback_reason)
  use_fast <- bootstrap_method == "fast" && !fallback
  # KS takes balls centered at the sample points with the observed distances
  # as radii; CvM averages over the same balls
  prep <- prep_sample_obs(data, spec, theta_hat, control, light = use_fast,
                          keep_profiles = keep$observed_profiles,
                          n_cores = n_cores)
  n <- nrow(prep$order_matrix)

  ## Bootstrap
  # Auxiliary draws without their own seed continue the multiplier RNG stream
  if (!is.null(seed)) {
    set.seed(seed)
  }
  # Exp(1) multipliers zeta_1, ..., zeta_n of the paper, one bootstrap
  # replicate per row, drawn row by row, and the weights zeta_i / zeta_bar of
  # the bootstrap measure P_n^*. The length is a double: B * n can overflow an
  # integer.
  W <- matrix(rexp(as.double(B) * n), nrow = B, ncol = n, byrow = TRUE)
  W <- W / rowMeans(W)

  # Bootstrap statistics: fast (one fit, blocks of 100 replicates) or
  # reestimated (one fit per replicate, one block per worker, or about eight
  # with a progress bar so that it moves). Option gofmetric.chunk_size lets
  # the tests force several blocks.
  if (use_fast) {
    fast_prep <- spec$fast_multiplier_prepare(data, theta_hat, control)
    # KS and CvM share one stream of sorted sample distances
    stream_prep <- prep_fast_sample_stream(fast_prep, prep, spec, data,
                                           control)
    chunk_size <- 100L
    worker <- function(i) {
      fast_sample_ks_cvm_stats_cpp(W[blocks[[i]], , drop = FALSE] - 1,
                                   stream_prep)
    }
  } else {
    fast_prep <- NULL
    chunk_size <- ceiling(B / if (progress) 8L * n_cores else n_cores)
    worker <- function(i) {
      run_bootstrap_chunk(W[blocks[[i]], , drop = FALSE], blocks[[i]], spec,
                          data, null, control, prep, keep$bootstrap_thetas,
                          theta_hat)
    }
  }
  chunk_size <- getOption("gofmetric.chunk_size") %||% chunk_size
  blocks <- split(seq_len(B), ceiling(seq_len(B) / chunk_size))
  results <- map_checked_blocks(
    blocks, worker, n_cores,
    if (use_fast) "Fast bootstrap" else "Reestimated bootstrap", progress)

  ## Inference
  # Gather the replicates of all workers
  bootstrap_statistics <- setNames(lapply(statistics, function(stat) {
    unlist(lapply(results, `[[`, stat), use.names = FALSE)
  }), statistics)
  observed <- list(theta_hat = theta_hat)
  if (keep$observed_profiles) {
    observed[statistics] <- list(prep[c("empirical_profile",
                                        "theoretical_profile")])
  }

  ## Result
  result <- list(
    observed = observed,
    bootstrap = list(
      statistics = if (keep$bootstrap_statistics) bootstrap_statistics,
      theta_star = unlist(lapply(results, `[[`, "theta"), recursive = FALSE,
                          use.names = FALSE),
      B = B,
      requested = bootstrap_method,
      used = if (use_fast) "fast" else "reestimated",
      fallback = fallback,
      fallback_reason = fallback_reason %||% NA_character_
    ),
    inference = inference_summary(prep[statistics], bootstrap_statistics,
                                  alpha, spec$name),
    # Fields that do not apply are omitted
    diagnostics = Filter(Negate(is.null), list(
      n = n,
      alpha = alpha,
      null_type = null$type,
      spec_name = spec$name,
      vhat_method = fast_prep$vhat_method,
      Vhat_rcond = if (use_fast) rcond(fast_prep$Vhat),
      derivative_mc_size = fast_prep$derivative_mc_size,
      derivative_mc_seed = fast_prep$derivative_mc_seed
    ))
  )

  # One warning for all refits; diagnostics keep every replicate and message
  issues <- do.call(rbind, lapply(results, `[[`, "fit_warnings"))
  fallback_note <- if (fallback) {
    sprintf("The fast bootstrap could not be used (%s); ", fallback_reason)
  } else ""
  if (NROW(issues)) {
    result$diagnostics$bootstrap_fit_warnings <- issues
    warning(sprintf(
      "%s%d/%d refits warned; first: %s; see diagnostics$bootstrap_fit_warnings",
      fallback_note, length(unique(issues$replicate)), B, issues$message[[1L]]
    ), call. = FALSE)
  } else if (fallback) {
    warning(fallback_note, "the re-estimated bootstrap was used instead.",
            call. = FALSE)
  }
  result
}
