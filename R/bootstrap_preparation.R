
normalize_requested_statistics <- function(statistics) {
  statistics <- unique(as.character(statistics))
  valid_statistics <- c("ks", "cvm")

  if (length(statistics) == 0) {
    stop("statistics cannot be empty.")
  }
  if (!all(statistics %in% valid_statistics)) {
    stop("statistics must be a subset of c('ks', 'cvm').")
  }

  statistics
}
check_selector <- function(value, name, choices) {
  if (!is.character(value) || length(value) != 1L || !is.null(dim(value)) ||
      !value %in% choices) {
    stop(name, " must be one of: ", paste(choices, collapse = ", "), ".",
         call. = FALSE)
  }
}

validate_null_object <- function(null) {
  if (!is.list(null) || is.null(null[["type"]])) {
    stop("null must be a list with a field type.", call. = FALSE)
  }

  if (!is.character(null$type) || length(null$type) != 1L ||
      !null$type %in% c("simple", "composite")) {
    stop("null$type must be either simple or composite.", call. = FALSE)
  }
  if (identical(null$type, "simple") && is.null(null[["theta"]])) {
    stop("Simple nulls require null$theta.", call. = FALSE)
  }

  null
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
build_sample_omega_grid <- function(spec, data) {
  if (is.matrix(data)) return(data)
  do.call(rbind, lapply(seq_len(spec$n_obs(data)), function(i) {
    as.numeric(spec$observation_at(data, i))
  }))
}
sorted_tie_end_positions <- function(sorted_values) {
  sorted_values <- as.numeric(sorted_values)
  as.integer(findInterval(sorted_values, sorted_values))
}
build_sorted_tie_end_matrix <- function(sorted_distance_matrix) {
  sorted_distance_matrix <- as.matrix(sorted_distance_matrix)
  t(vapply(seq_len(nrow(sorted_distance_matrix)), function(i) {
    sorted_tie_end_positions(sorted_distance_matrix[i, ])
  }, integer(ncol(sorted_distance_matrix))))
}
sort_distance_matrix_rows <- function(distance_matrix) {
  distance_matrix <- as.matrix(distance_matrix)
  n_rows <- nrow(distance_matrix)
  n_cols <- ncol(distance_matrix)

  order_matrix <- t(vapply(seq_len(n_rows), function(i) {
    as.integer(order(distance_matrix[i, ]))
  }, integer(n_cols)))

  sorted_distance_matrix <- matrix(0, nrow = n_rows, ncol = n_cols)
  for (i in seq_len(n_rows)) {
    sorted_distance_matrix[i, ] <- distance_matrix[i, order_matrix[i, ]]
  }

  list(
    order_matrix = order_matrix,
    sorted_distance_matrix = sorted_distance_matrix
  )
}
sorted_empirical_profile_block <- function(sorted_distance_matrix,
                                                   row_indices) {
  sorted_block <- sorted_distance_matrix[row_indices, , drop = FALSE]
  n_total <- ncol(sorted_block)
  output <- matrix(
    0,
    nrow = nrow(sorted_block),
    ncol = n_total
  )

  for (k in seq_len(nrow(sorted_block))) {
    output[k, ] <- sorted_tie_end_positions(sorted_block[k, ]) / n_total
  }

  output
}
# Null profiles at the sample points in `rows`, each with the radii in its row
# of `radii`, by profile_eval; models with a faster route supply a hook
profile_rows <- function(spec, data, radii, theta, control,
                         rows = seq_len(nrow(radii))) {
  output <- matrix(0, nrow = length(rows), ncol = ncol(radii))
  for (k in seq_along(rows)) {
    i <- rows[[k]]
    output[k, ] <- as.numeric(spec$profile_eval(
      spec$observation_at(data, i), radii[i, ], theta, control))
  }
  output
}

map_checked_blocks <- function(blocks, worker, n_cores, label, progress = FALSE,
                               mc_set_seed = TRUE) {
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
        parallel::mclapply(wave, run, mc.cores = cores,
                           mc.set.seed = mc_set_seed)
      } else {
        parallel::parLapply(cl, wave, run)
      }
      for (k in seq_along(wave)) store(wave[[k]], batch[[k]])
    }
  }
  results
}

# Observed KS and CvM statistics on the sample grid: balls centered at the
# rows of `centers` (the sample points) with the observed distances as radii.
# The light preparation of the fast bootstrap works by blocks of 64 centers
# (in parallel with n_cores), so the n x n profiles are only stored with
# keep_profiles. The full preparation keeps the ranks and profiles used by
# re-estimation.
prep_sample_obs <- function(data, centers, spec, theta_hat, control, light,
                            keep_profiles, n_cores) {
  distance_matrix <- spec$distance_matrix(data, centers, control)
  sorted_rows <- sort_distance_matrix_rows(distance_matrix)
  order_matrix <- sorted_rows$order_matrix
  sorted_distance_matrix <- sorted_rows$sorted_distance_matrix
  n <- nrow(distance_matrix)
  prep <- list(omega_grid = centers, order_matrix = order_matrix,
               sorted_distance_matrix = sorted_distance_matrix)

  if (!light) {
    rank_matrix <- t(vapply(seq_len(n), function(i) {
      as.integer(rank(distance_matrix[i, ], ties.method = "max"))
    }, integer(n)))
    empirical_profile <- rank_matrix / n
    theoretical_profile <- if (is.function(spec$sample_profile_matrix_eval)) {
      spec$sample_profile_matrix_eval(data, distance_matrix, theta_hat, control)
    } else {
      profile_rows(spec, data, distance_matrix, theta_hat, control)
    }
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

  prepared <- if (is.function(spec$sample_profile_sorted_prepare)) {
    spec$sample_profile_sorted_prepare(
      data = data,
      theta = theta_hat,
      control = control
    )
  }
  row_blocks <- split(seq_len(n), ceiling(seq_len(n) / 64L))
  observed_block <- function(i) {
    rows <- row_blocks[[i]]
    empirical <- sorted_empirical_profile_block(sorted_distance_matrix, rows)
    theoretical <- if (is.function(spec$sample_profile_sorted_block_eval)) {
      spec$sample_profile_sorted_block_eval(
        sorted_distance_matrix = sorted_distance_matrix,
        row_indices = rows,
        prepared = prepared
      )
    } else {
      profile_rows(spec, data, sorted_distance_matrix, theta_hat, control,
                   rows = rows)
    }
    process <- sqrt(n) * (empirical - theoretical)
    list(ks = max(abs(process)), cvm_sum = sum(process^2),
         empirical = if (keep_profiles) empirical,
         theoretical = if (keep_profiles) theoretical)
  }
  blocks <- map_checked_blocks(row_blocks, observed_block, n_cores,
                               "Observed-profile", mc_set_seed = FALSE)
  prep$ks <- max(vapply(blocks, `[[`, numeric(1L), "ks"))
  prep$cvm <- sum(vapply(blocks, `[[`, numeric(1L), "cvm_sum")) / (n * n)
  if (!keep_profiles) return(prep)

  empirical_profile <- theoretical_profile <- matrix(0, n, n)
  for (i in seq_along(row_blocks)) {
    rows <- row_blocks[[i]]
    for (j in seq_along(rows)) {
      columns <- order_matrix[rows[[j]], ]
      empirical_profile[rows[[j]], columns] <- blocks[[i]]$empirical[j, ]
      theoretical_profile[rows[[j]], columns] <- blocks[[i]]$theoretical[j, ]
    }
  }
  c(prep, list(empirical_profile = empirical_profile,
               theoretical_profile = theoretical_profile))
}
weighted_sample_profile_rows <- function(
  order_matrix,
  rank_matrix,
  normalized_weights
) {
  n_rows <- nrow(order_matrix)
  n_total <- ncol(order_matrix)

  cumulative_weights_matrix <- matrix(
    normalized_weights[order_matrix],
    nrow = n_rows,
    ncol = n_total
  )
  if (n_total >= 2L) {
    for (j in 2:n_total) {
      cumulative_weights_matrix[, j] <- cumulative_weights_matrix[, j] +
        cumulative_weights_matrix[, j - 1L]
    }
  }

  row_index <- matrix(rep.int(seq_len(n_rows), n_total), nrow = n_rows,
                      ncol = n_total)
  linear_index <- row_index + (rank_matrix - 1L) * n_rows
  matrix(
    cumulative_weights_matrix[linear_index] / n_total,
    nrow = n_rows,
    ncol = n_total
  )
}
