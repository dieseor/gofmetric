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

save_rng_state <- function() {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  function() {
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }
}
# Order of the distances in each row, the sorted distances and, for each
# sorted distance, the position of the last distance tied with it: the number
# of distances in the row that do not exceed it
sort_distance_matrix_rows <- function(distance_matrix) {
  order_matrix <- t(apply(distance_matrix, 1L, order))
  sorted <- matrix(distance_matrix[cbind(c(row(order_matrix)),
                                         c(order_matrix))],
                   nrow = nrow(order_matrix))
  list(order_matrix = order_matrix, sorted_distance_matrix = sorted,
       tie_end_matrix = t(apply(sorted, 1L, function(x) findInterval(x, x))))
}

# Workers never draw from the global RNG stream: forked workers keep the
# caller's state (mc.set.seed = FALSE)
map_checked_blocks <- function(blocks, worker, n_cores, label,
                               progress = FALSE) {
  ids <- seq_along(blocks)
  sizes <- lengths(blocks)
  cores <- min(n_cores, length(ids))
  # Windows cannot fork: socket workers with the caller's library paths,
  # normal generator (Monte Carlo rescue) and matrix product. A user-supplied
  # generator lives in the caller's DLL, so it runs serially.
  cl <- NULL
  if (cores > 1L && .Platform$OS.type != "unix") {
    if (RNGkind()[[2L]] == "user-supplied") {
      cores <- 1L
    } else {
      cl <- parallel::makeCluster(cores)
      on.exit(parallel::stopCluster(cl), add = TRUE)
      # .libPaths would be sent as a copy of its closure; eval() runs the
      # worker's own
      parallel::clusterCall(cl, eval, call(".libPaths", .libPaths()))
      parallel::clusterCall(cl, RNGkind, normal.kind = RNGkind()[[2L]])
      parallel::clusterCall(cl, options, matprod = getOption("matprod"))
      parallel::clusterCall(cl, loadNamespace, "gofmetric")
    }
  }
  if (progress) {
    pb <- txtProgressBar(min = 0, max = sum(sizes), style = 3,
                                file = stderr())
    on.exit(close(pb), add = TRUE)
    cat("\n[bootstrap] ", file = stderr())
  }
  run <- function(i) tryCatch(list(index = i, value = worker(i)),
                              error = identity)
  results <- vector("list", length(ids))
  completed <- 0L
  store <- function(i, item) {
    if (inherits(item, "error") || inherits(item, "try-error")) {
      cause <- if (inherits(item, "error")) conditionMessage(item) else
        as.character(item)
      stop(sprintf("%s block %d failed: %s", label, i, cause), call. = FALSE)
    }
    # mclapply returns NULL for a child process that died
    if (!is.list(item)) {
      stop(sprintf("%s block %d: missing result.", label, i), call. = FALSE)
    }
    results[[i]] <<- item$value
    if (progress) {
      completed <<- completed + sizes[[i]]
      setTxtProgressBar(pb, completed)
    }
  }

  if (cores <= 1L) {
    for (i in ids) store(i, run(i))
  } else {
    # With a progress bar, forks run `cores` blocks at a time so that the bar
    # moves. Socket workers take all blocks in one call, so the bootstrap state
    # is sent to each worker once, not once per wave.
    waves <- if (progress && is.null(cl)) {
      split(ids, ceiling(seq_along(ids) / cores))
    } else {
      list(ids)
    }
    for (wave in waves) {
      batch <- if (is.null(cl)) {
        parallel::mclapply(wave, run, mc.cores = cores, mc.set.seed = FALSE)
      } else {
        parallel::parLapply(cl, wave, run)
      }
      for (k in seq_along(wave)) store(wave[[k]], batch[[k]])
    }
  }
  results
}

# Observed KS and CvM statistics on the sample grid: balls centered at the
# sample points with the observed distances as radii. The light preparation
# of the fast bootstrap works by blocks of 64 centers (in parallel with
# n_cores), so the n x n profiles are only stored with keep_profiles. The full
# preparation keeps the ranks and profiles used by re-estimation.
prep_sample_obs <- function(data, spec, theta_hat, control, light,
                            keep_profiles, n_cores) {
  distance_matrix <- spec$distance_matrix(data, data, control)
  prep <- sort_distance_matrix_rows(distance_matrix)
  n <- nrow(distance_matrix)
  # Back from the sorted to the original order of each row
  unsorted <- c(row(distance_matrix) + (prep$order_matrix - 1L) * n)
  unsort <- function(x) replace(x, unsorted, x)

  if (!light) {
    rank_matrix <- unsort(prep$tie_end_matrix)
    empirical_profile <- rank_matrix / n
    theoretical_profile <- spec$sample_profile_matrix_eval(
      data, distance_matrix, theta_hat, control)
    process_matrix <- sqrt(n) * (empirical_profile - theoretical_profile)
    return(c(prep, list(
      distance_matrix = distance_matrix,
      rank_matrix = rank_matrix,
      empirical_profile = empirical_profile,
      theoretical_profile = theoretical_profile,
      ks = max(abs(process_matrix)),
      cvm = mean(process_matrix^2)
    )))
  }

  evaluate <- spec$sample_profile_sorted_block(data, theta_hat, control)
  row_blocks <- split(seq_len(n), ceiling(seq_len(n) / 64L))
  observed_block <- function(i) {
    rows <- row_blocks[[i]]
    theoretical <- evaluate(prep$sorted_distance_matrix, rows)
    process <- sqrt(n) * (prep$tie_end_matrix[rows, , drop = FALSE] / n -
                            theoretical)
    list(ks = max(abs(process)), cvm_sum = sum(process^2),
         theoretical = if (keep_profiles) theoretical)
  }
  blocks <- map_checked_blocks(row_blocks, observed_block, n_cores,
                               "Observed-profile")
  prep$ks <- max(vapply(blocks, `[[`, numeric(1L), "ks"))
  prep$cvm <- sum(vapply(blocks, `[[`, numeric(1L), "cvm_sum")) / (n * n)
  if (keep_profiles) {
    prep$empirical_profile <- unsort(prep$tie_end_matrix / n)
    prep$theoretical_profile <- unsort(do.call(rbind, lapply(
      blocks, `[[`, "theoretical")))
  }
  prep
}
# Weighted empirical profiles at the sample points: running sums of `weights`
# along the distance order of each row, read at the ranks. The running sum
# goes column by column, as cumsum would accumulate in long double.
weighted_sample_profile_rows <- function(order_matrix, rank_matrix, weights) {
  n <- ncol(order_matrix)
  cumulative <- matrix(weights[order_matrix], nrow = nrow(order_matrix))
  for (j in seq_len(n - 1L)) {
    cumulative[, j + 1L] <- cumulative[, j + 1L] + cumulative[, j]
  }
  rows <- nrow(rank_matrix)
  matrix(cumulative[c(row(rank_matrix) + (rank_matrix - 1L) * rows)] / n,
         nrow = rows)
}

run_bootstrap_chunk <- function(weight_chunk, replicate_indices, spec, data,
                                null, control, prep, keep_thetas,
                                theta_start) {
  n_reps <- nrow(weight_chunk)
  n <- ncol(weight_chunk)
  composite_null <- null$type == "composite"
  ks_values <- cvm_values <- numeric(n_reps)
  theta_values <- if (keep_thetas && composite_null) vector("list", n_reps)
  # Refits read their start and optim options from optim_control$refit.
  # Some models start them from the observed estimate by default.
  bootstrap_control <- control
  bootstrap_control$theta_start <-
    control$optim_control$refit$theta_start %||%
      if (isTRUE(spec$refit_from_estimate)) theta_start
  bootstrap_control$optim <- control$optim_control$refit$optim
  # Re-estimated process at the sample points: the centered difference
  # (F_n^* - F_{theta_hat^*}) - (F_n - F_{theta_hat}) scaled by sqrt(n). A
  # simple null subtracts no null profiles.
  observed_difference <- prep$empirical_profile -
    if (composite_null) prep$theoretical_profile else 0

  fit_warnings <- list()
  tryCatch(for (b in seq_len(n_reps)) {
    replicate_index <- replicate_indices[[b]]
    normalized_weights <- weight_chunk[b, ]

    stage <- "reestimation"
    if (composite_null) {
      bootstrap_fit_warnings <- character()
      theta_star <- withCallingHandlers({
        fit <- spec$fit_theta(data = data, weights = normalized_weights,
                              null = null, control = bootstrap_control)
        warn_bootstrap_optim(fit$opt)
        fit
      }, warning = function(w) {
        bootstrap_fit_warnings <<- c(
          bootstrap_fit_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
      if (length(bootstrap_fit_warnings)) {
        fit_warnings[[length(fit_warnings) + 1L]] <- data.frame(
          replicate = replicate_index, message = bootstrap_fit_warnings,
          stringsAsFactors = FALSE)
      }
      if (!is.null(theta_values)) {
        theta_values[[b]] <- theta_star
      }
    }

    stage <- "profile/statistic evaluation"
    f_star_sample <- weighted_sample_profile_rows(
      prep$order_matrix, prep$rank_matrix, normalized_weights)
    f_theta_star_sample <- if (composite_null) {
      spec$sample_profile_matrix_eval(data, prep$distance_matrix, theta_star,
                                      control)
    } else 0
    process_star_sample <- sqrt(n) *
      ((f_star_sample - f_theta_star_sample) - observed_difference)
    ks_values[b] <- max(abs(process_star_sample))
    cvm_values[b] <- mean(process_star_sample^2)
  }, error = function(e) {
    stop(sprintf("%s bootstrap replicate %d (%s): %s", spec$name, replicate_index,
                 stage, conditionMessage(e)), call. = FALSE)
  })

  list(
    fit_warnings = do.call(rbind, fit_warnings),
    ks = ks_values,
    cvm = cvm_values,
    theta = theta_values
  )
}
# p-values and critical values. Stop if a replicate is not finite, as the
# p-value would be wrong.
inference_summary <- function(observed, bootstrap, alpha, label) {
  Map(function(stat, value, replicates) {
    invalid <- which(!is.finite(replicates))
    if (length(invalid)) {
      stop(sprintf("%s bootstrap replicate %d (%s statistic): %s", label,
                   invalid[[1L]], stat, "non-finite value."), call. = FALSE)
    }
    # Include the observed statistic in the Monte Carlo rank
    p_value <- (1 + sum(replicates >= value)) / (length(replicates) + 1)
    list(observed = value,
         critical_value = quantile(replicates, probs = 1 - alpha,
                                   names = FALSE, type = 8),
         p_value = p_value,
         reject = p_value <= alpha)
  }, names(observed), observed, bootstrap[names(observed)])
}
