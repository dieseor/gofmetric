multiplier_bootstrap_gof <- function(data, spec, null, statistics, B, alpha,
                                     n_cores, seed, bootstrap_method, keep,
                                     control) {
  # Arguments are validated by gof_test()
  # Restore the caller's RNG state when a seed is supplied
  if (!is.null(seed)) {
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
  }
  keep_profiles <- keep$observed_profiles
  B <- as.integer(B)
  n_cores <- as.integer(n_cores)
  # optim options of the observed fit; run_bootstrap_chunk sets the refit ones.
  # Fits read control[["optim"]], as control$optim partially matches
  # optim_control.
  control$optim <- control$optim_control$observed
  want_ks <- "ks" %in% statistics
  want_cvm <- "cvm" %in% statistics
  data_normalized <- spec$normalize_data(data, control)
  n <- spec$n_obs(data_normalized)

  ## Observed statistics
  # Use the specified parameter under a simple null, or fit under a composite null
  theta_hat <- spec$fit_theta(
    data = data_normalized,
    weights = NULL,
    null = null,
    control = control
  )

  # Refit when the fitted parameter makes the fast correction nonregular
  requested_fast <- bootstrap_method == "fast"
  fallback_reason <- NA_character_
  if (requested_fast && null$type == "composite" &&
      is.function(spec$fast_multiplier_fallback)) {
    fallback_reason <-
      spec$fast_multiplier_fallback(data_normalized, theta_hat, control) %||%
      NA_character_
  }
  fallback <- !is.na(fallback_reason)
  use_fast <- requested_fast && !fallback

  # KS takes balls centered at the sample points with the observed distances
  # as radii; CvM averages over the same balls. The KS centers are the
  # observations as numeric rows; CvM alone uses the data object.
  prep <- prep_sample_obs(
    data = data_normalized,
    centers = if (want_ks) {
      build_sample_omega_grid(spec, data_normalized)
    } else {
      data_normalized
    },
    spec = spec,
    theta_hat = theta_hat,
    control = control,
    light = use_fast,
    keep_profiles = keep_profiles,
    n_cores = n_cores
  )
  ks_prep <- if (want_ks) prep
  cvm_prep <- if (want_cvm) prep

  ## Bootstrap
  # Auxiliary draws without their own seed continue the multiplier RNG stream
  if (!is.null(seed)) {
    set.seed(seed)
  }
  # Exp(1) multipliers zeta_1, ..., zeta_n of the paper, one bootstrap
  # replicate per row, drawn row by row
  # The length is a double: B * n can overflow an integer
  zeta <- matrix(rexp(as.double(B) * n), nrow = B, ncol = n, byrow = TRUE)
  # Weights zeta_i / zeta_bar of the bootstrap measure P_n^*
  W <- zeta / rowMeans(zeta)

  # No more workers than replicates
  n_cores_effective <- min(n_cores, B)

  # Bootstrap statistics: fast (one fit) or reestimated (one fit per replicate)
  if (use_fast) {
    chunk_results <- list(run_fast_bootstrap(
      weight_matrix = W,
      spec = spec,
      data = data_normalized,
      control = control,
      ks_prep = ks_prep,
      cvm_prep = cvm_prep,
      want_ks = want_ks,
      want_cvm = want_cvm,
      theta_hat = theta_hat,
      n_cores = n_cores_effective
    ))
  } else {
    chunk_results <- run_reestimated_bootstrap_chunks(
      weight_matrix = W,
      spec = spec,
      data = data_normalized,
      null = null,
      control = control,
      prep = prep,
      want_ks = want_ks,
      want_cvm = want_cvm,
      keep_bootstrap_thetas = keep$bootstrap_thetas,
      theta_hat = theta_hat,
      n_cores = n_cores_effective
    )
  }

  ## Inference
  # Gather the replicates of all workers
  bootstrap_statistics_internal <- list()
  if (want_ks) {
    bootstrap_statistics_internal$ks <- unlist(
      lapply(chunk_results, `[[`, "ks"), use.names = FALSE)
  }
  if (want_cvm) {
    bootstrap_statistics_internal$cvm <- unlist(
      lapply(chunk_results, `[[`, "cvm"), use.names = FALSE)
  }
  bootstrap_theta_internal <- if (keep$bootstrap_thetas &&
    null$type == "composite" && !use_fast) {
    unlist(lapply(chunk_results, `[[`, "theta"), recursive = FALSE,
           use.names = FALSE)
  } else {
    NULL
  }

  # Observed statistics
  observed_statistics <- prep[intersect(c("ks", "cvm"), statistics)]

  # Stop if a replicate is missing or not finite, as the p-value would be wrong
  for (stat in statistics) {
    values <- bootstrap_statistics_internal[[stat]]
    invalid <- which(!is.finite(values))
    if (length(invalid)) {
      stop(sprintf("%s bootstrap replicate %d (%s statistic): non-finite value.",
                   spec$name, invalid[[1L]], stat), call. = FALSE)
    }
  }
  # p-values and critical values
  inference <- inference_summary(
    observed_statistics = observed_statistics,
    bootstrap_statistics = bootstrap_statistics_internal,
    alpha = alpha
  )

  ## Result
  result <- list(
    observed = build_observed_output(
      theta_hat = theta_hat,
      ks_prep = ks_prep,
      cvm_prep = cvm_prep,
      keep_profiles = keep_profiles
    ),
    bootstrap = list(
      statistics = if (keep$bootstrap_statistics) bootstrap_statistics_internal else NULL,
      theta_star = bootstrap_theta_internal,
      B = B,
      requested = bootstrap_method,
      used = if (use_fast) "fast" else "reestimated",
      fallback = fallback,
      fallback_reason = fallback_reason
    ),
    inference = inference,
    diagnostics = list(
      n = n,
      alpha = alpha,
      null_type = null$type,
      spec_name = spec$name,
      derivative_mc_size = chunk_results[[1L]]$derivative_mc_size %||%
        NA_integer_,
      derivative_mc_seed = chunk_results[[1L]]$derivative_mc_seed %||%
        NA_integer_,
      vhat_method = chunk_results[[1L]]$vhat_method %||% NA_character_,
      Vhat_rcond = chunk_results[[1L]]$Vhat_rcond %||% NA_real_
    )
  )

  # One warning for all refits; diagnostics keep every replicate and message
  issues <- do.call(rbind, lapply(chunk_results, `[[`, "fit_warnings"))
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
