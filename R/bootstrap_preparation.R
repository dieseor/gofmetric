
check_selector <- function(value, name, choices) {
  if (!is.character(value) || length(value) != 1L || !is.null(dim(value)) ||
      !value %in% choices) {
    stop(name, " must be one of: ", paste(choices, collapse = ", "), ".",
         call. = FALSE)
  }
}
check_flag <- function(x, name) {
  if (!isTRUE(x) && !isFALSE(x)) {
    stop(name, " must be TRUE or FALSE.", call. = FALSE)
  }
}
is_finite_numeric_scalar <- function(x) {
  is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
}

check_integer_argument <- function(x, name, lower = 1L) {
  if (!is_finite_numeric_scalar(x) || x < lower || x > .Machine$integer.max ||
      x != trunc(x)) {
    stop(name, " must be a single integer between ", lower, " and ",
         .Machine$integer.max, ".", call. = FALSE)
  }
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
    # With a progress bar, run `cores` blocks at a time so that the bar moves
    waves <- if (progress) split(ids, ceiling(seq_along(ids) / cores)) else list(ids)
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
