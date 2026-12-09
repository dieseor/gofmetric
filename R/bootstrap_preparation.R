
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

resolve_multiplier_spec <- function(multipliers = NULL) {
  if (is.null(multipliers)) {
    return(list(
      name = "Exp(1)",
      generator = function(n) stats::rexp(n, rate = 1),
      mean = 1,
      sd = 1
    ))
  }
  list(
    name = multipliers$name %||% "custom",
    generator = multipliers$generator,
    mean = as.numeric(multipliers$mean),
    sd = as.numeric(multipliers$sd)
  )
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
generate_multiplier_matrix <- function(B, n, multiplier_spec) {
  output <- matrix(
    0,
    nrow = B,
    ncol = n
  )
  for (b in seq_len(B)) {
    raw_draw <- multiplier_spec$generator(n)
    if ((!is.numeric(raw_draw) && !is.logical(raw_draw)) ||
        !is.null(dim(raw_draw)) || length(raw_draw) != n ||
        any(!is.finite(raw_draw)) || any(raw_draw < 0)) {
      stop("multipliers$generator(n) must return n finite nonnegative ",
           "numbers.", call. = FALSE)
    }
    output[b, ] <- as.numeric(raw_draw)
  }

  output
}
grid_n_points <- function(omega_grid) {
  if (inherits(omega_grid, "logistic_gaussian_simplex_data")) {
    return(nrow(omega_grid$simplex))
  }
  if (is.matrix(omega_grid) || is.data.frame(omega_grid)) {
    return(nrow(omega_grid))
  }
  length(omega_grid)
}
grid_point_at <- function(omega_grid, idx) {
  if (is.matrix(omega_grid) || is.data.frame(omega_grid)) {
    return(as.numeric(omega_grid[idx, , drop = TRUE]))
  }
  omega_grid[[idx]]
}
make_sample_unique_distance_ks_grid <- function() {
  list(mode = "sample_points_unique_distances")
}
is_sample_unique_distance_ks_grid <- function(ks_grid) {
  is.list(ks_grid) &&
    identical(ks_grid[["mode"]], "sample_points_unique_distances")
}
check_ks_grid <- function(ks_grid) {
  radii <- ks_grid[["t_grid"]]
  if (!is.numeric(radii) || !is.null(dim(radii)) || !length(radii) ||
      anyNA(radii) || any(radii < 0)) {
    stop("ks_grid$t_grid must be a non-empty numeric vector of nonnegative ",
         "radii without missing values.", call. = FALSE)
  }
  centers <- ks_grid[["omega_grid"]]
  # A data frame is checked column by column
  finite_coordinates <- function(x) {
    is.numeric(x) && length(x) > 0L && all(is.finite(x))
  }
  valid_centers <- if (is.data.frame(centers)) {
    length(centers) > 0L && all(vapply(centers, finite_coordinates, logical(1L)))
  } else {
    !is.list(centers) && (is.null(dim(centers)) || is.matrix(centers)) &&
      finite_coordinates(centers)
  }
  if (!valid_centers) {
    stop("ks_grid$omega_grid must contain non-empty centers with finite ",
         "numeric coordinates.", call. = FALSE)
  }
}
build_sample_omega_grid <- function(spec, data) {
  if (is.matrix(data)) return(data)
  do.call(rbind, lapply(seq_len(spec$n_obs(data)), function(i) {
    as.numeric(spec$observation_at(data, i))
  }))
}
derive_sample_ks_grid_components <- function(data, spec, control = list()) {
  omega_grid <- build_sample_omega_grid(spec, data)
  distance_matrix <- spec$distance_matrix(data, omega_grid, control)

  list(
    omega_grid = omega_grid,
    distance_matrix = distance_matrix,
    normalized_data = data
  )
}
col_cumsums_base <- function(mat) {
  if (!is.matrix(mat)) {
    mat <- as.matrix(mat)
  }
  matrix(
    as.numeric(apply(mat, 2L, cumsum)),
    nrow = nrow(mat),
    ncol = ncol(mat)
  )
}
sorted_tie_end_positions <- function(sorted_values) {
  sorted_values <- as.numeric(sorted_values)
  if (length(sorted_values) == 0L) {
    integer(0)
  } else {
    as.integer(findInterval(sorted_values, sorted_values))
  }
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
# Fixed-grid profiles from the cached orders and threshold counts of
# ks_grid_cache(): one row per center, one column per radius
grid_empirical_profile <- function(n, threshold_index_matrix) {
  threshold_index_matrix / n
}
grid_weighted_profile <- function(t_grid, normalized_weights, order_matrix,
                                  threshold_index_matrix) {
  n <- length(normalized_weights)
  profile_values <- matrix(0, nrow = nrow(order_matrix), ncol = length(t_grid))
  for (j in seq_len(nrow(order_matrix))) {
    cumulative_weights <- cumsum(normalized_weights[order_matrix[j, ]])
    threshold_indices <- threshold_index_matrix[j, ]
    positive <- threshold_indices > 0L
    profile_values[j, positive] <-
      cumulative_weights[threshold_indices[positive]] / n
  }
  profile_values
}
ks_grid_cache <- function(distance_matrix, t_grid) {
  n <- nrow(distance_matrix)
  n_omega <- ncol(distance_matrix)

  order_matrix <- matrix(0L, nrow = n_omega, ncol = n)
  sorted_distance_matrix <- matrix(0, nrow = n_omega, ncol = n)
  threshold_index_matrix <- matrix(0L, nrow = n_omega, ncol = length(t_grid))
  for (j in seq_len(n_omega)) {
    order_matrix[j, ] <- order(distance_matrix[, j])
    sorted_distance_matrix[j, ] <- distance_matrix[order_matrix[j, ], j]
    threshold_index_matrix[j, ] <- findInterval(t_grid,
                                                sorted_distance_matrix[j, ])
  }

  list(
    order_matrix = order_matrix,
    sorted_distance_matrix = sorted_distance_matrix,
    threshold_index_matrix = threshold_index_matrix
  )
}
theoretical_profile_matrix <- function(
  spec,
  omega_grid,
  t_grid,
  theta,
  control = list()
) {
  fast_output <- if (is.function(spec$profile_matrix_eval)) {
    spec$profile_matrix_eval(omega_grid, t_grid, theta, control)
  }
  if (!is.null(fast_output)) {
    return(fast_output)
  }

  n_omega <- grid_n_points(omega_grid)
  n_t <- length(t_grid)

  output <- matrix(
    0,
    nrow = n_omega,
    ncol = n_t
  )
  for (i in seq_len(n_omega)) {
    omega_i <- grid_point_at(omega_grid, i)
    output[i, ] <- as.numeric(spec$profile_eval(
      omega_i,
      t_grid,
      theta,
      control
    ))
  }

  output
}
fixed_ks_distance_matrix <- function(data, spec, omega_grid, control,
                                     omega_input = NULL) {
  # Preserve zero self-distances when the fixed grid equals the closed sample.
  if (inherits(data, "logistic_gaussian_simplex_data") &&
      identical(omega_input, data$simplex)) {
    omega_grid <- data
  }
  distances <- spec$distance_matrix(data, omega_grid, control)
  if (ncol(distances) != grid_n_points(omega_grid)) {
    stop("ks_grid$omega_grid must specify each center separately.",
         call. = FALSE)
  }
  distances
}

# The sample-grid KS evaluates the distinct observed radii. Light preparation
# aggregates over center blocks. Full preparation keeps the ranks and profiles
# used by re-estimation.
prep_ks_obs <- function(
  data,
  spec,
  theta_hat,
  ks_grid,
  control = list(),
  light = FALSE,
  fixed_distances = NULL,
  keep_profiles = FALSE,
  n_cores = 1L
) {
  if (is_sample_unique_distance_ks_grid(ks_grid)) {
    derived_grid <- derive_sample_ks_grid_components(data = data, spec = spec,
                                                     control = control)
    omega_grid <- derived_grid$omega_grid
    distance_matrix <- derived_grid$distance_matrix
    ks_grid_mode <- "sample_points_unique_distances"
    sorted_rows <- sort_distance_matrix_rows(distance_matrix)
    order_matrix <- sorted_rows$order_matrix
    sorted_distance_matrix <- sorted_rows$sorted_distance_matrix
    n <- nrow(sorted_distance_matrix)

    if (light) {
      statistics <- observed_stats_light(
        spec = spec,
        normalized_data = derived_grid$normalized_data,
        sorted_distance_matrix = sorted_distance_matrix,
        theta = theta_hat,
        control = control,
        order_matrix = if (keep_profiles) order_matrix,
        n_cores = n_cores
      )
      prep <- list(
        ks_grid_mode = ks_grid_mode,
        omega_grid = omega_grid,
        t_grid = NULL,
        order_matrix = order_matrix,
        sorted_distance_matrix = sorted_distance_matrix,
        statistic = statistics$ks,
        shared_cvm_statistic = statistics$cvm,
        light = TRUE
      )
      return(c(prep, statistics[setdiff(names(statistics), c("ks", "cvm"))]))
    }

    rank_matrix <- t(vapply(seq_len(n), function(i) {
      as.integer(rank(distance_matrix[i, ], ties.method = "max"))
    }, integer(n)))
    empirical_profile <- rank_matrix / n
    theoretical_profile <- theoretical_sample_profile_matrix(
      spec = spec,
      data = data,
      distance_matrix = distance_matrix,
      theta = theta_hat,
      control = control
    )
    process_matrix <- sqrt(n) * (empirical_profile - theoretical_profile)

    return(list(
      ks_grid_mode = ks_grid_mode,
      omega_grid = omega_grid,
      t_grid = NULL,
      distance_matrix = distance_matrix,
      rank_matrix = rank_matrix,
      order_matrix = order_matrix,
      sorted_distance_matrix = sorted_distance_matrix,
      empirical_profile = empirical_profile,
      theoretical_profile = theoretical_profile,
      process_matrix = process_matrix,
      statistic = max(abs(process_matrix)),
      light = FALSE
    ))
  } else {
    omega_grid <- ks_grid$omega_grid
    t_grid <- as.numeric(ks_grid$t_grid)
    distance_matrix <- fixed_distances %||% fixed_ks_distance_matrix(data, spec,
                                                                     omega_grid,
                                                                     control)
    ks_grid_mode <- "fixed"
  }

  ks_cache <- ks_grid_cache(distance_matrix, t_grid)
  n <- spec$n_obs(data)
  empirical_profile <- grid_empirical_profile(n, ks_cache$threshold_index_matrix)
  theoretical_profile <- theoretical_profile_matrix(
    spec = spec,
    omega_grid = omega_grid,
    t_grid = t_grid,
    theta = theta_hat,
    control = control
  )

  process_matrix <- sqrt(n) * (empirical_profile - theoretical_profile)

  list(
    ks_grid_mode = ks_grid_mode,
    omega_grid = omega_grid,
    t_grid = t_grid,
    distance_matrix = distance_matrix,
    order_matrix = ks_cache$order_matrix,
    sorted_distance_matrix = ks_cache$sorted_distance_matrix,
    threshold_index_matrix = ks_cache$threshold_index_matrix,
    empirical_profile = empirical_profile,
    theoretical_profile = theoretical_profile,
    process_matrix = process_matrix,
    statistic = max(abs(process_matrix)),
    light = FALSE
  )
}
theoretical_sample_profile_matrix <- function(
  spec,
  data,
  distance_matrix,
  theta,
  control = list()
) {
  fast_output <- if (is.function(spec$sample_profile_matrix_eval)) {
    spec$sample_profile_matrix_eval(data, distance_matrix, theta, control)
  }
  if (!is.null(fast_output)) {
    return(fast_output)
  }

  n <- nrow(distance_matrix)
  output <- matrix(
    0,
    nrow = n,
    ncol = n
  )
  for (i in seq_len(n)) {
    omega_i <- spec$observation_at(data, i)
    output[i, ] <- as.numeric(spec$profile_eval(
      omega_i,
      distance_matrix[i, ],
      theta,
      control
    ))
  }

  output
}
theoretical_sample_profile_sorted_block <- function(
  spec,
  normalized_data,
  sorted_distance_matrix,
  theta,
  row_indices,
  prepared = NULL,
  control = list()
) {
  fast_output <- if (is.function(spec$sample_profile_sorted_block_eval)) {
    spec$sample_profile_sorted_block_eval(
      data = normalized_data,
      sorted_distance_matrix = sorted_distance_matrix,
      theta = theta,
      row_indices = row_indices,
      prepared = prepared,
      control = control
    )
  }
  if (!is.null(fast_output)) {
    return(fast_output)
  }

  output <- matrix(
    0,
    nrow = length(row_indices),
    ncol = ncol(sorted_distance_matrix)
  )

  for (k in seq_along(row_indices)) {
    i <- row_indices[[k]]
    omega_i <- spec$observation_at(normalized_data, i)
    output[k, ] <- as.numeric(
      spec$profile_eval(
        omega_i,
        sorted_distance_matrix[i, ],
        theta,
        control
      )
    )
  }

  output
}

.psock_block_state <- new.env(parent = emptyenv())
psock_set_block_state <- function(state) {
  .psock_block_state$value <- state
  invisible(NULL)
}
psock_run_block <- function(item, fun) {
  tryCatch(list(index = item$index,
                value = fun(.psock_block_state$value, item$payload)),
           error = identity)
}
# On Windows, stopCluster() fails on a lost worker and skips the rest: stop
# each node on its own.
stop_psock_cluster <- function(cl) {
  for (i in seq_along(cl)) {
    if (inherits(
      try(parallel::stopCluster(cl[i]), silent = TRUE), "try-error")) {
      try(close(cl[[i]]$con), silent = TRUE)
    }
  }
}

map_checked_blocks <- function(blocks, worker, n_cores, label, progress = FALSE,
                               progress_label = label, mc_set_seed = TRUE,
                               psock = NULL) {
  ids <- seq_along(blocks)
  sizes <- lengths(blocks)
  cores <- if (.Platform$OS.type == "unix") min(n_cores, length(ids)) else 1L
  # `psock` (list(fun, state, payload)) is only forced on this condition, so
  # the Unix routes never build it.
  workers <- min(n_cores, length(ids))
  # A user-supplied normal generator needs the caller's DLL, which PSOCK
  # workers lack: run locally.
  # Option gofmetric.psock: lets the tests run the Windows socket route on Unix
  use_psock <- workers > 1L &&
    (.Platform$OS.type != "unix" || isTRUE(getOption("gofmetric.psock"))) &&
      !is.null(psock) &&
    RNGkind()[[2L]] != "user-supplied"
  if (progress) {
    pb <- utils::txtProgressBar(min = 0, max = sum(sizes), style = 3,
                                file = stderr())
    on.exit(close(pb), add = TRUE)
    cat(sprintf("\n[%s] ", progress_label), file = stderr())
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
      utils::setTxtProgressBar(pb, completed)
    }
  }

  if (use_psock) {
    cl <- parallel::makeCluster(workers, useXDR = FALSE)
    on.exit(stop_psock_cluster(cl), add = TRUE)
    # .libPaths would be sent as a copy of its closure; eval() runs the worker's own
    parallel::clusterCall(cl, eval, call(".libPaths", .libPaths()))
    parallel::clusterCall(cl, loadNamespace, "gofmetric")
    # Settings that forked workers inherit: the normal generator (Monte Carlo
    # rescue) and the matrix product.
    parallel::clusterCall(cl, RNGkind, normal.kind = RNGkind()[[2L]])
    parallel::clusterCall(cl, options, matprod = getOption("matprod"))
    # once per process
    parallel::clusterCall(cl, psock_set_block_state, psock$state)
    for (wave in split(ids, ceiling(seq_along(ids) / workers))) {
      items <- lapply(wave,
                      function(i) list(index = i, payload = psock$payload(i)))
      done <- tryCatch(
        parallel::clusterApply(cl, items, psock_run_block, psock$fun),
        error = function(e) stop(sprintf("%s: PSOCK worker failed: %s", label,
                                         conditionMessage(e)), call. = FALSE))
      for (k in seq_along(wave)) store(wave[[k]], done[[k]])
    }
  } else if (cores <= 1L) {
    for (i in ids) store(i, run(i))
  } else {
    # With a progress bar, run `cores` blocks at a time so that the bar moves
    waves <- if (progress) split(ids, ceiling(seq_along(ids) / cores)) else list(ids)
    for (wave in waves) {
      batch <- parallel::mclapply(wave, run, mc.cores = cores,
                                  mc.set.seed = mc_set_seed)
      for (k in seq_along(wave)) store(wave[[k]], batch[[k]])
    }
  }
  results
}

observed_profile_block <- function(state, row_indices) {
  empirical <- sorted_empirical_profile_block(
    sorted_distance_matrix = state$sorted_distance_matrix,
    row_indices = row_indices
  )
  theoretical <- theoretical_sample_profile_sorted_block(
    spec = state$spec,
    normalized_data = state$normalized_data,
    sorted_distance_matrix = state$sorted_distance_matrix,
    theta = state$theta,
    row_indices = row_indices,
    prepared = state$prepared,
    control = state$control
  )
  process <- sqrt(state$n) * (empirical - theoretical)
  summary <- c(ks = max(abs(process)), cvm_sum = sum(process^2))
  if (!state$keep_profiles) return(summary)
  list(summary = summary, empirical = empirical, theoretical = theoretical)
}
# Observed KS and CvM statistics on the sample grid, computed by blocks of 64
# rows (in parallel with n_cores), so the n x n profiles are only stored when
# order_matrix is given (keep = "observed_profiles").
observed_stats_light <- function(
  spec,
  normalized_data,
  sorted_distance_matrix,
  theta,
  control = list(),
  order_matrix = NULL,
  n_cores = 1L
) {
  n <- nrow(sorted_distance_matrix)
  keep_profiles <- !is.null(order_matrix)
  prepared <- if (is.function(spec$sample_profile_sorted_prepare)) {
    spec$sample_profile_sorted_prepare(
      data = normalized_data,
      sorted_distance_matrix = sorted_distance_matrix,
      theta = theta,
      control = control
    )
  }
  row_blocks <- split(seq_len(n), ceiling(seq_len(n) / 64L))
  state <- list(spec = spec, normalized_data = normalized_data,
                sorted_distance_matrix = sorted_distance_matrix, theta = theta,
                prepared = prepared, control = control, n = n,
                keep_profiles = keep_profiles)
  blocks <- map_checked_blocks(
    row_blocks, function(i) observed_profile_block(state, row_blocks[[i]]),
    n_cores, "Observed-profile", mc_set_seed = FALSE,
    psock = list(fun = observed_profile_block, state = state,
                 payload = function(i) row_blocks[[i]])
  )
  summaries <- if (keep_profiles) lapply(blocks, `[[`, "summary") else blocks
  statistics <- list(
    ks = max(vapply(summaries, `[[`, numeric(1L), "ks")),
    cvm = sum(vapply(summaries, `[[`, numeric(1L), "cvm_sum")) / (n * n)
  )
  if (!keep_profiles) return(statistics)

  empirical_profile <- theoretical_profile <- matrix(0, n, n)
  for (i in seq_along(row_blocks)) {
    rows <- row_blocks[[i]]
    for (j in seq_along(rows)) {
      columns <- order_matrix[rows[[j]], ]
      empirical_profile[rows[[j]], columns] <- blocks[[i]]$empirical[j, ]
      theoretical_profile[rows[[j]], columns] <- blocks[[i]]$theoretical[j, ]
    }
  }
  c(statistics, list(empirical_profile = empirical_profile,
                     theoretical_profile = theoretical_profile))
}
prep_cvm_obs <- function(
  data,
  spec,
  theta_hat,
  control = list(),
  light = FALSE,
  keep_profiles = FALSE,
  n_cores = 1L
) {
  distance_matrix <- spec$distance_matrix(data, data, control)
  sorted_rows <- sort_distance_matrix_rows(distance_matrix)
  order_matrix <- sorted_rows$order_matrix
  sorted_distance_matrix <- sorted_rows$sorted_distance_matrix
  n <- nrow(distance_matrix)

  if (light) {
    statistics <- observed_stats_light(
      spec = spec,
      normalized_data = data,
      sorted_distance_matrix = sorted_distance_matrix,
      theta = theta_hat,
      control = control,
      order_matrix = if (keep_profiles) order_matrix,
      n_cores = n_cores
    )
    return(c(list(order_matrix = order_matrix,
                  sorted_distance_matrix = sorted_distance_matrix,
                  statistic = statistics$cvm),
             statistics[setdiff(names(statistics), c("ks", "cvm"))],
             list(light = TRUE)))
  }

  rank_matrix <- t(vapply(seq_len(n), function(i) {
    as.integer(rank(distance_matrix[i, ], ties.method = "max"))
  }, integer(n)))

  empirical_profile <- rank_matrix / n
  theoretical_profile <- theoretical_sample_profile_matrix(
    spec = spec,
    data = data,
    distance_matrix = distance_matrix,
    theta = theta_hat,
    control = control
  )

  process_matrix <- sqrt(n) * (empirical_profile - theoretical_profile)

  list(
    distance_matrix = distance_matrix,
    rank_matrix = rank_matrix,
    order_matrix = order_matrix,
    sorted_distance_matrix = sorted_distance_matrix,
    empirical_profile = empirical_profile,
    theoretical_profile = theoretical_profile,
    process_matrix = process_matrix,
    statistic = mean(process_matrix^2),
    light = FALSE
  )
}
# The light KS preparation already computed the CvM statistic and profiles
prep_cvm_obs_from_sample_ks <- function(ks_prep) {
  c(list(
    order_matrix = ks_prep$order_matrix,
    sorted_distance_matrix = ks_prep$sorted_distance_matrix,
    statistic = ks_prep$shared_cvm_statistic,
    light = TRUE,
    shared_with_ks = TRUE
  ), ks_prep[intersect(c("empirical_profile", "theoretical_profile"),
                       names(ks_prep))])
}
prep_cvm_obs_from_full_sample_ks <- function(ks_prep) {
  list(
    distance_matrix = ks_prep$distance_matrix,
    rank_matrix = ks_prep$rank_matrix,
    order_matrix = ks_prep$order_matrix,
    sorted_distance_matrix = ks_prep$sorted_distance_matrix,
    empirical_profile = ks_prep$empirical_profile,
    theoretical_profile = ks_prep$theoretical_profile,
    process_matrix = ks_prep$process_matrix,
    statistic = mean(ks_prep$process_matrix^2),
    light = FALSE,
    shared_with_ks = TRUE
  )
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
