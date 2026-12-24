# Distance-profile tests calibrated by multiplier bootstrap.
#
# Each observation is the center of n balls, whose radii are its distances to
# the sample. The engine goes over the centers and evaluates, at the balls of
# each one, the observed process and all its bootstrap replicates:
#   sqrt(n) {F_n(t) - F_theta_hat(t)} and
#   sqrt(n) (mean / sd) {F_n^*(t) - F_n(t) - C(t)},
# where mean and sd are those of the multipliers and C(t) is the change of the
# null profile in the replicate: zero under a simple null, F_theta^*(t) -
# F_theta_hat(t) if the model is fitted again, and its first-order approximation
# in the fast bootstrap.
#
# Each model is a list with its name and these functions:
#   normalize_data(data, control): checked data, one observation per row
#   fit_theta(data, weights, null, control): specified parameter (simple null)
#     or fitted model (composite null, optionally weighted)
#   distance(data, omega): distances from the observations to omega
#   profile(theta, control): null distance profile, as a function of the center
#     omega and its sorted radii t
#   fast_multiplier_prepare(data, theta_hat, control): score rows S_obs and
#     positive information Vhat (-V in the paper's notation), plus either the
#     auxiliary sample and its scores Psi_aux (score Monte Carlo) or the profile
#     derivative, a function of omega and t. If it supplies influence rows
#     instead of scores, they already incorporate the inverse information and
#     there is no Vhat
# and, optionally:
#   fast_multiplier_fallback(theta_hat): reason to refit instead of using the
#     fast bootstrap, or NULL
#   refit_from_estimate: TRUE to start the refits from the observed estimate
#   profiles(thetas, control): profiles of several parameters at once, as a
#     function of omega, t and the indices of the parameters, one per column

# Run the test: compute the observed statistics, the multiplier bootstrap
# replicates and the p-values
multiplier_bootstrap_gof <- function(data, spec, null, statistics, B, alpha,
                                     n_cores, seed, bootstrap_method, keep,
                                     control, multipliers = NULL) {
  # Arguments are validated by gof_test()
  # Restore the caller's RNG state when a seed is supplied
  if (!is.null(seed)) {
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
  }
  B <- as.integer(B)
  statistics <- intersect(c("ks", "cvm"), statistics)
  progress <- isTRUE(control$progress_bar)
  # Use the optim options of the observed fit (the refit options are set
  # below). Use control[["optim"]] in the fits to avoid accidentally reading
  # optim_control when optim is absent.
  control$optim <- control$optim_control$observed
  data <- spec$normalize_data(data, control)
  n <- nrow(data)

  ## Null distribution
  # Use the specified parameter under a simple null, or fit the model under a
  # composite null
  theta_hat <- spec$fit_theta(data = data, weights = NULL, null = null,
                              control = control)
  # Fall back to refitting when the fitted parameter makes the fast correction
  # nonregular
  fallback_reason <- if (bootstrap_method == "fast" &&
                         !is.null(spec$fast_multiplier_fallback)) {
    spec$fast_multiplier_fallback(theta_hat)
  }
  fallback <- !is.null(fallback_reason)
  used <- if (fallback) "reestimated" else bootstrap_method
  profile <- spec$profile(theta_hat, control)

  ## Bootstrap
  # Unless a separate seed is supplied, draw the auxiliary sample after the
  # multipliers using the same random number sequence
  if (!is.null(seed)) {
    set.seed(seed)
  }
  # Draw the Exp(1) multipliers zeta_1, ..., zeta_n of the paper row by row,
  # one bootstrap replicate per row, and turn them into the weights
  # zeta_i / zeta_bar of the bootstrap measure P_n^*. The length is a double
  # because B * n can overflow an integer.
  if (is.null(multipliers)) {
    W <- matrix(rexp(as.double(B) * n), nrow = B, ncol = n, byrow = TRUE)
    means <- rowMeans(W)
    multiplier <- list(name = "Exp(1)", mean = 1, sd = 1)
  } else {
    W <- matrix(0, nrow = B, ncol = n)
    for (b in seq_len(B)) {
      draw <- multipliers$generator(n)
      if ((!is.numeric(draw) && !is.logical(draw)) || !is.null(dim(draw)) ||
          length(draw) != n || any(!is.finite(draw)) || any(draw < 0)) {
        stop("multipliers$generator(n) must return n finite nonnegative numbers.",
             call. = FALSE)
      }
      W[b, ] <- draw
    }
    means <- rowMeans(W)
    zero <- which(means == 0)
    means[zero[rowSums(W[zero, , drop = FALSE] != 0) == 0]] <- 1
    if (any(!is.finite(means) | means <= 0)) {
      stop("The multiplier means are not positive and finite; rescale the generator.",
           call. = FALSE)
    }
    multiplier <- list(name = multipliers[["name"]] %||% "custom",
                       mean = as.numeric(multipliers$mean),
                       sd = as.numeric(multipliers$sd))
  }
  W <- W / means
  scale_factor <- multiplier$mean / multiplier$sd
  # Masses of P_n^* - P_n
  mass <- (W - 1) / n

  # Replicates at the balls of a center, from one fit (fast) or one per
  # replicate (re-estimated). A simple null has no estimated parameters.
  fast_prep <- issues <- condition <- NULL
  if (used == "reestimated") {
    control$theta_start <- if (isTRUE(spec$refit_from_estimate)) theta_hat
    control$optim <- control$optim_control$refit$optim
    refits <- unlist(map_checked_blocks(
      split_blocks(B), run_refit_block, n_cores, "Reestimated bootstrap",
      progress, state = list(spec = spec, data = data, null = null,
                             control = control, weights = W,
                             theta_hat = theta_hat)), recursive = FALSE)
    issues <- do.call(rbind, lapply(refits, `[[`, "warnings"))
    thetas <- lapply(refits, `[[`, "theta")
    profiles <- if (is.null(spec$profiles)) {
      separate_profiles(thetas, spec, control)
    } else {
      spec$profiles(thetas, control)
    }
    replicates <- refit_replicates(mass, profiles)
  } else if (used == "fast") {
    fast_prep <- spec$fast_multiplier_prepare(data, theta_hat, control)
    # Influence rows have no Vhat: it would be the identity
    condition <- if (is.null(fast_prep$Vhat)) 1 else
      check_fast_vhat(fast_prep$Vhat, "fast multiplier preparation")
    replicates <- fast_replicates(mass, fast_prep, spec$distance)
  } else {
    no_change <- list(theta = matrix(0, B, 0L), derivative = matrix(0, n, 0L))
    replicates <- function(omega, t, nearest, inside, null_profile) {
      cpp_ball_statistics(mass, nearest, inside, no_change$theta,
                          no_change$derivative)
    }
  }
  # From here on, only the masses are needed
  rm(W)

  ## Statistics
  blocks <- map_checked_blocks(
    split_blocks(n), run_center_block, n_cores, "Center", progress,
    state = list(data = data, distance = spec$distance, profile = profile,
                 replicates = replicates,
                 keep_profiles = keep$observed_profiles))
  # KS uses balls centered at the sample points, with the observed distances as
  # radii; CvM averages over the same balls
  values <- list(
    ks = sqrt(n) * do.call(pmax, lapply(blocks, `[[`, "ks")),
    cvm = Reduce(`+`, lapply(blocks, `[[`, "cvm")) / n
  )[statistics]
  scales <- c(ks = scale_factor, cvm = scale_factor^2)[statistics]
  bootstrap_statistics <- Map(function(value, scale) scale * value[-1L], values,
                              scales)

  ## Inference
  observed <- list(theta_hat = theta_hat)
  if (keep$observed_profiles) {
    observed[statistics] <- list(sapply(
      c("empirical_profile", "theoretical_profile"), function(name) {
        do.call(rbind, lapply(blocks, `[[`, name))
      }, simplify = FALSE))
  }

  ## Result
  result <- list(
    observed = observed,
    bootstrap = list(
      statistics = if (keep$bootstrap_statistics) bootstrap_statistics,
      B = B,
      multiplier = multiplier,
      requested = bootstrap_method,
      used = used,
      fallback = fallback,
      fallback_reason = fallback_reason %||% NA_character_
    ),
    inference = inference_summary(vapply(values, `[[`, numeric(1L), 1L),
                                  bootstrap_statistics, alpha, spec$name),
    # Omit the fields that do not apply
    diagnostics = Filter(Negate(is.null), list(
      n = n,
      alpha = alpha,
      null_type = null$type,
      spec_name = spec$name,
      vhat_method = fast_prep$vhat_method,
      Vhat_rcond = condition,
      derivative_mc_size = fast_prep$derivative_mc_size,
      derivative_mc_seed = fast_prep$derivative_mc_seed
    ))
  )

  # Report all refit warnings in a single warning; the diagnostics keep every
  # replicate and message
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

# Split 1, ..., size in at most 200 blocks. They do not depend on the number of
# cores, and neither does the order of the sums.
split_blocks <- function(size) {
  split(seq_len(size), ceiling(seq_len(size) / ceiling(size / 200)))
}

# Evaluate the observed process and its replicates at the balls centered at the
# observations `rows`. Return the maximum and sum of squares of each process.
run_center_block <- function(rows, state) {
  data <- state$data
  n <- nrow(data)
  ks <- cvm <- 0
  empirical <- theoretical <- if (state$keep_profiles) {
    matrix(0, length(rows), n)
  }
  for (i in rows) {
    omega <- data[i, ]
    radii <- state$distance(data, omega)
    nearest <- order(radii)
    radii <- radii[nearest]
    # Observations in each ball, including all those tied at its radius
    inside <- findInterval(radii, radii)
    null_profile <- state$profile(omega, radii)
    process <- inside / n - null_profile
    replicates <- state$replicates(omega, radii, nearest, inside, null_profile)
    ks <- pmax(ks, c(max(abs(process)), replicates$ks))
    cvm <- cvm + c(sum(process^2), replicates$cvm)
    if (state$keep_profiles) {
      # Back from the sorted to the original order of the row
      empirical[match(i, rows), nearest] <- inside / n
      theoretical[match(i, rows), nearest] <- null_profile
    }
  }
  list(ks = ks, cvm = cvm, empirical_profile = empirical,
       theoretical_profile = theoretical)
}

# Refit the model in the replicates `rows`, collecting the warnings
run_refit_block <- function(rows, state) {
  spec <- state$spec
  lapply(rows, function(b) {
    weights <- state$weights[b, ]
    # The zero measure keeps the observed estimate
    if (!any(weights > 0)) return(list(theta = state$theta_hat))
    messages <- character()
    theta <- withCallingHandlers(
      tryCatch(spec$fit_theta(data = state$data, weights = weights,
                              null = state$null, control = state$control),
               error = stop_replicate(spec$name, b, "reestimation")),
      warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    list(theta = theta, warnings = if (length(messages)) {
      data.frame(replicate = b, message = messages, stringsAsFactors = FALSE)
    })
  })
}
# Error handler that identifies the replicate and the stage
stop_replicate <- function(name, b, stage) {
  function(e) stop(sprintf("%s bootstrap replicate %d (%s): %s", name, b, stage,
                           conditionMessage(e)), call. = FALSE)
}
# Apply `prepare` to the parameter of each refit, naming the replicate if it
# fails
prepare_refits <- function(thetas, prepare, name, control) {
  lapply(seq_along(thetas), function(b) {
    tryCatch(prepare(thetas[[b]], control),
             error = stop_replicate(name, b, "profile preparation"))
  })
}
# Null profiles of the refits, evaluated one by one
separate_profiles <- function(thetas, spec, control) {
  profiles <- prepare_refits(thetas, spec$profile, spec$name, control)
  function(omega, t, rows) {
    matrix(vapply(rows, function(b) {
      tryCatch(profiles[[b]](omega, t),
               error = stop_replicate(spec$name, b, "profile evaluation"))
    }, numeric(length(t))), nrow = length(t))
  }
}
# Replicates of the re-estimated bootstrap at the balls of a center: the null
# profile changes from `null_profile` to the one of each refit. Blocks of 100
# refits keep the matrices of profiles small. The compiled routine adds the
# weights in double precision, as cumsum would accumulate in long double.
refit_replicates <- function(mass, profiles) {
  blocks <- split(seq_len(nrow(mass)), ceiling(seq_len(nrow(mass)) / 100))
  one <- matrix(1)
  function(omega, t, nearest, inside, null_profile) {
    ks <- cvm <- numeric(nrow(mass))
    for (rows in blocks) {
      change <- profiles(omega, t, rows) - null_profile
      for (k in seq_along(rows)) {
        replicate <- cpp_ball_statistics(mass[rows[k], , drop = FALSE], nearest,
                                         inside, theta_change = one,
                                         derivative = change[, k, drop = FALSE])
        ks[rows[k]] <- replicate$ks
        cvm[rows[k]] <- replicate$cvm
      }
    }
    list(ks = ks, cvm = cvm)
  }
}

# Run one block and capture any errors for reporting
run_checked_block <- function(job, worker, state) {
  tryCatch(list(value = worker(job, state)), error = identity)
}

# Workers never draw from the global RNG stream: forked workers keep the
# caller's state (mc.set.seed = FALSE)
map_checked_blocks <- function(blocks, worker, n_cores, label,
                               progress = FALSE, state = NULL) {
  ids <- seq_along(blocks)
  sizes <- lengths(blocks)
  cores <- min(n_cores, length(ids))
  # Windows cannot fork: socket workers with the caller's library paths,
  # normal generator (Monte Carlo rescue) and matrix product. A user-supplied
  # generator lives in the caller's DLL, so it runs serially.
  cl <- NULL
  if (cores > 1L && (.Platform$OS.type != "unix" ||
                     isTRUE(getOption("gofmetric.psock")))) {
    if (RNGkind()[[2L]] == "user-supplied") {
      cores <- 1L
    } else {
      cl <- parallel::makeCluster(cores)
      on.exit({
        # A lost connection must not mask the original error nor prevent
        # closing the other workers
        for (i in seq_along(cl)) {
          if (inherits(try(parallel::stopCluster(cl[i]), silent = TRUE),
                       "try-error")) {
            try(close(cl[[i]]$con), silent = TRUE)
          }
        }
      }, add = TRUE)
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
  run <- function(i) run_checked_block(blocks[[i]], worker, state)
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
        parallel::parLapply(cl, blocks[wave], run_checked_block,
                            worker = worker, state = state)
      }
      for (k in seq_along(wave)) store(wave[[k]], batch[[k]])
    }
  }
  results
}

# Compute the p-values and critical values. Stop if a replicate is not finite,
# as the p-value would be wrong.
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
