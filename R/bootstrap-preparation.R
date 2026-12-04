
normalize_requested_statistics <- function(statistics) {
  statistics <- unique(tolower(as.character(statistics)))
  valid_statistics <- c("ks", "cvm")

  if (length(statistics) == 0) {
    stop("`statistics` cannot be empty.")
  }
  if (!all(statistics %in% valid_statistics)) {
    stop("`statistics` must be a subset of c('ks', 'cvm').")
  }

  statistics
}
check_selector <- function(value, name, choices) {
  if (!is.character(value) || length(value) != 1L || !is.null(dim(value)) ||
      is.na(value) || !tolower(value) %in% choices) {
    stop("`", name, "` must be one of: ", paste(choices, collapse = ", "), ".", call. = FALSE)
  }
}

check_derivative_selector <- function(value, replacement = NULL) {
  if (is.character(value) && length(value) == 1L &&
      identical(tolower(value), "deterministic")) {
    advice <- if (is.null(replacement)) {
      "Omit `control$derivative_method` to use the model default."
    } else {
      paste0("Use '", replacement, "'.")
    }
    stop("Invalid value 'deterministic' for `control$derivative_method`. ",
         advice, call. = FALSE)
  }
  if (!is.null(value)) {
    check_selector(value, "control$derivative_method", c("auto", "score_mc", "quadrature"))
  }
}

normalize_fast_multiplier_backend <- function(backend = c("cpp", "r")) {
  backend <- tolower(as.character(backend))
  if (length(backend) > 1L) {
    backend <- backend[[1L]]
  }
  if (length(backend) != 1L || is.na(backend) ||
      !backend %in% c("cpp", "r")) {
    stop("`fast_multiplier_backend` must be either 'cpp' or 'r'.")
  }
  backend
}
normalize_fast_multiplier_cpp_kernel <- function(kernel = c(
                                                "contiguous_double",
                                                "legacy")) {
  kernel <- tolower(as.character(kernel))
  if (length(kernel) > 1L) {
    kernel <- kernel[[1L]]
  }
  if (length(kernel) != 1L || is.na(kernel) ||
      !kernel %in% c("legacy", "contiguous_double")) {
    stop(
      "`fast_multiplier_cpp_kernel` must be either 'legacy' or 'contiguous_double'."
    )
  }
  kernel
}
normalize_fast_multiplier_fusion <- function(fuse_ks_cvm = TRUE) {
  if (length(fuse_ks_cvm) != 1L || is.na(fuse_ks_cvm) ||
      !is.logical(fuse_ks_cvm)) {
    stop("`fuse_ks_cvm` must be TRUE or FALSE.")
  }
  isTRUE(fuse_ks_cvm)
}
normalize_fast_multiplier_cache <- function(cache_block_corrections = c(
                                               "auto", "true", "false")) {
  cache_block_corrections <- tolower(as.character(cache_block_corrections))
  if (length(cache_block_corrections) > 1L) {
    cache_block_corrections <- cache_block_corrections[[1L]]
  }
  if (length(cache_block_corrections) != 1L ||
      is.na(cache_block_corrections) ||
      !cache_block_corrections %in% c("auto", "true", "false")) {
    stop(
      "`cache_block_corrections` must be TRUE, FALSE, or one of 'auto', 'true', and 'false'."
    )
  }
  cache_block_corrections
}
normalize_keep_options <- function(keep) {
  defaults <- list(
    observed_process = TRUE,
    bootstrap_statistics = TRUE,
    bootstrap_thetas = FALSE
  )

  if (is.null(keep)) {
    return(defaults)
  }

  keep <- utils::modifyList(defaults, keep)
  keep$observed_process <- isTRUE(keep$observed_process)
  keep$bootstrap_statistics <- isTRUE(keep$bootstrap_statistics)
  keep$bootstrap_thetas <- isTRUE(keep$bootstrap_thetas)
  keep
}
default_fast_multiplier_cvm_block_size <- function(n) {
  n <- as.integer(n)
  if (!is.finite(n) || n <= 0L) {
    stop("`n` must be a strictly positive integer.")
  }

  max(1L, floor(n / 20L))
}
validate_null_object <- function(null) {
  if (!is.list(null) || is.null(null[["type"]])) {
    stop("`null` must be a list with a field `type`.", call. = FALSE)
  }

  null$type <- tolower(as.character(null[["type"]]))
  if (length(null$type) != 1L || !null$type %in% c("simple", "composite")) {
    stop("`null$type` must be either `simple` or `composite`.", call. = FALSE)
  }
  if (identical(null$type, "simple") && is.null(null[["theta"]])) {
    stop("Simple nulls require `null$theta`.", call. = FALSE)
  }

  null
}
is_finite_numeric_scalar <- function(x) {
  is.numeric(x) && !is.complex(x) && is.null(dim(x)) &&
    length(x) == 1L && is.finite(x)
}

check_integer_argument <- function(x, name, lower = 1L) {
  if (!is_finite_numeric_scalar(x) || x < lower || x > .Machine$integer.max ||
      x != trunc(x)) {
    stop("`", name, "` must be a single integer between ", lower, " and ",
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

  if (!is.list(multipliers) || !is.function(multipliers$generator)) {
    stop("`multipliers` must be NULL or a list with a `generator` function.")
  }

  mean_value <- multipliers$mean
  sd_value <- multipliers$sd

  if (!is_finite_numeric_scalar(mean_value) || mean_value <= 0) {
    stop("`multipliers$mean` must be a strictly positive finite scalar.")
  }
  if (!is_finite_numeric_scalar(sd_value) || sd_value <= 0) {
    stop("`multipliers$sd` must be a strictly positive finite scalar.")
  }

  scale <- mean_value / sd_value
  if (!is.finite(scale) || scale <= 0) {
    stop("`multipliers$mean / multipliers$sd` must be positive and finite.", call. = FALSE)
  }

  list(
    name = multipliers$name %||% "custom",
    generator = multipliers$generator,
    mean = as.numeric(mean_value),
    sd = as.numeric(sd_value)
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
generate_multiplier_matrix <- function(B, n, multiplier_spec, seed = NULL) {
  if (!is.null(seed)) {
    restore_rng <- save_rng_state()
    on.exit(restore_rng(), add = TRUE)
    set.seed(seed)
  }

  output <- matrix(0, nrow = B, ncol = n)
  for (b in seq_len(B)) {
    raw_draw <- multiplier_spec$generator(n)
    if ((!is.numeric(raw_draw) && !is.logical(raw_draw)) ||
        is.complex(raw_draw) || !is.null(dim(raw_draw))) {
      stop("Multiplier generator must return a real numeric or logical vector.", call. = FALSE)
    }
    if (length(raw_draw) != n) {
      stop("Multiplier generator returned an object of incompatible length.")
    }
    if (any(!is.finite(raw_draw))) {
      stop("Multiplier generator returned non-finite values.")
    }
    if (any(raw_draw < 0)) {
      stop("Multiplier generator returned negative values.")
    }
    output[b, ] <- as.numeric(raw_draw)
  }

  output
}
normalize_multiplier_weights <- function(raw_multipliers) {
  raw_multipliers <- as.numeric(raw_multipliers)
  if (length(raw_multipliers) == 0) {
    stop("`raw_multipliers` cannot be empty.")
  }
  if (any(!is.finite(raw_multipliers))) {
    stop("`raw_multipliers` must be finite.")
  }
  if (any(raw_multipliers < 0)) {
    stop("`raw_multipliers` must be nonnegative.")
  }

  multiplier_mean <- mean(raw_multipliers)
  if (multiplier_mean <= 0) {
    stop("The sampled multiplier mean must be strictly positive.")
  }

  raw_multipliers / multiplier_mean
}
ensure_profile_matrix <- function(values, n_rows, n_cols) {
  matrix(as.numeric(values), nrow = n_rows, ncol = n_cols)
}
grid_n_points <- function(omega_grid) {
  if (inherits(omega_grid, "logistic_gaussian_simplex_data")) {
    return(nrow(omega_grid$simplex))
  }
  if (is.matrix(omega_grid) || is.data.frame(omega_grid)) {
    return(nrow(omega_grid))
  }
  if (is.list(omega_grid) && is.null(dim(omega_grid))) {
    return(length(omega_grid))
  }
  length(omega_grid)
}
grid_point_at <- function(omega_grid, idx) {
  if (is.matrix(omega_grid) || is.data.frame(omega_grid)) {
    return(as.numeric(omega_grid[idx, , drop = TRUE]))
  }
  if (is.list(omega_grid) && is.null(dim(omega_grid))) {
    return(omega_grid[[idx]])
  }
  omega_grid[[idx]]
}
make_sample_unique_distance_ks_grid <- function() {
  list(mode = "sample_points_unique_distances")
}
is_sample_unique_distance_ks_grid <- function(ks_grid) {
  is.list(ks_grid) &&
    identical(
      tolower(as.character(ks_grid[["mode"]] %||% "")),
      "sample_points_unique_distances"
    )
}
check_ks_grid <- function(ks_grid) {
  if (is.null(ks_grid)) return(invisible(NULL))
  if (!is.list(ks_grid) || is.data.frame(ks_grid)) {
    stop("`ks_grid` must be a list with `omega_grid` and `t_grid`.", call. = FALSE)
  }
  if (!is.null(ks_grid[["mode"]])) {
    check_selector(ks_grid[["mode"]], "ks_grid$mode",
                   c("fixed", "sample_points_unique_distances"))
  }
  if (is_sample_unique_distance_ks_grid(ks_grid)) return(invisible(NULL))

  radii <- ks_grid[["t_grid"]]
  if (!is.numeric(radii) || is.complex(radii) || !is.null(dim(radii)) ||
      !length(radii) || anyNA(radii) || any(radii < 0)) {
    stop("`ks_grid$t_grid` must be a non-empty numeric vector of nonnegative radii without missing values.",
         call. = FALSE)
  }
  centers <- ks_grid[["omega_grid"]]
  # In a data frame, check columns individually. A list can hold one vector per center.
  finite_coordinates <- function(x) {
    is.numeric(x) && !is.complex(x) && length(x) > 0L && all(is.finite(x))
  }
  valid_centers <- if (is.list(centers)) {
    length(centers) > 0L && all(vapply(centers, finite_coordinates, logical(1L))) &&
      (is.data.frame(centers) || length(unique(lengths(centers))) == 1L)
  } else {
    (is.null(dim(centers)) || is.matrix(centers)) && finite_coordinates(centers)
  }
  if (!valid_centers) {
    stop("`ks_grid$omega_grid` must contain non-empty centers with finite numeric coordinates.",
         call. = FALSE)
  }
}
build_sample_omega_grid <- function(spec, data, control = list()) {
  normalized_data <- spec_admitted_data(spec, data, control)

  if (is.matrix(normalized_data) || is.data.frame(normalized_data)) {
    return(as.matrix(normalized_data))
  }

  n <- spec_n_obs_normalized(spec, normalized_data, control)
  do.call(rbind, lapply(seq_len(n), function(i) {
    as.numeric(spec_observation_at_normalized(spec, normalized_data, i, control))
  }))
}
derive_sample_ks_grid_components <- function(data, spec, control = list()) {
  normalized_data <- spec_admitted_data(spec, data, control)
  omega_grid <- build_sample_omega_grid(spec, data = normalized_data, control = control)
  distance_matrix <- spec$distance_matrix(normalized_data, omega_grid, control)

  list(
    omega_grid = omega_grid,
    distance_matrix = distance_matrix,
    normalized_data = normalized_data
  )
}
row_cumsums_base <- function(mat) {
  if (!is.matrix(mat)) {
    mat <- as.matrix(mat)
  }
  t(apply(mat, 1L, cumsum))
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
compute_sorted_empirical_profile_block <- function(sorted_distance_matrix,
                                                   row_indices) {
  sorted_block <- sorted_distance_matrix[row_indices, , drop = FALSE]
  n_total <- ncol(sorted_block)
  output <- matrix(0, nrow = nrow(sorted_block), ncol = n_total)

  for (k in seq_len(nrow(sorted_block))) {
    output[k, ] <- sorted_tie_end_positions(sorted_block[k, ]) / n_total
  }

  output
}
compute_grid_empirical_profile <- function(distance_matrix,
                                           t_grid,
                                           sorted_distance_matrix = NULL,
                                           threshold_index_matrix = NULL) {
  n <- nrow(distance_matrix)
  n_omega <- ncol(distance_matrix)

  if (!is.null(threshold_index_matrix)) {
    profile_values <- threshold_index_matrix / n
    return(ensure_profile_matrix(profile_values, n_rows = n_omega, n_cols = length(t_grid)))
  }

  profile_values <- vapply(t_grid, function(t_value) {
    colMeans(distance_matrix <= t_value)
  }, numeric(n_omega))

  ensure_profile_matrix(profile_values, n_rows = n_omega, n_cols = length(t_grid))
}
compute_grid_weighted_profile <- function(distance_matrix,
                                          t_grid,
                                          normalized_weights,
                                          sorted_distance_matrix = NULL,
                                          order_matrix = NULL,
                                          threshold_index_matrix = NULL) {
  n <- nrow(distance_matrix)
  n_omega <- ncol(distance_matrix)

  if (is.null(sorted_distance_matrix) || is.null(order_matrix) || is.null(threshold_index_matrix)) {
    profile_values <- vapply(t_grid, function(t_value) {
      colSums((distance_matrix <= t_value) * normalized_weights) / n
    }, numeric(n_omega))

    return(ensure_profile_matrix(profile_values, n_rows = n_omega, n_cols = length(t_grid)))
  }

  profile_values <- matrix(0, nrow = n_omega, ncol = length(t_grid))

  for (j in seq_len(n_omega)) {
    ordered_weights <- normalized_weights[order_matrix[j, ]]
    cumulative_weights <- cumsum(ordered_weights)
    threshold_indices <- threshold_index_matrix[j, ]
    row_values <- numeric(length(threshold_indices))
    positive <- threshold_indices > 0L
    if (any(positive)) {
      row_values[positive] <- cumulative_weights[threshold_indices[positive]] / n
    }
    profile_values[j, ] <- row_values
  }

  ensure_profile_matrix(profile_values, n_rows = n_omega, n_cols = length(t_grid))
}
precompute_ks_grid_cache <- function(distance_matrix, t_grid) {
  n <- nrow(distance_matrix)
  n_omega <- ncol(distance_matrix)

  order_matrix <- matrix(0L, nrow = n_omega, ncol = n)
  sorted_distance_matrix <- matrix(0, nrow = n_omega, ncol = n)
  threshold_index_matrix <- matrix(0L, nrow = n_omega, ncol = length(t_grid))
  for (j in seq_len(n_omega)) {
    order_matrix[j, ] <- order(distance_matrix[, j])
    sorted_distance_matrix[j, ] <- distance_matrix[order_matrix[j, ], j]
    threshold_index_matrix[j, ] <- findInterval(t_grid, sorted_distance_matrix[j, ])
  }

  list(
    order_matrix = order_matrix,
    sorted_distance_matrix = sorted_distance_matrix,
    threshold_index_matrix = threshold_index_matrix
  )
}
compute_theoretical_profile_matrix <- function(spec, omega_grid, t_grid, theta, control = list()) {
  fast_output <- spec_profile_matrix_eval(
    spec = spec,
    omega_grid = omega_grid,
    t_grid = t_grid,
    theta = theta,
    control = control
  )
  if (!is.null(fast_output)) {
    return(ensure_profile_matrix(
      fast_output,
      n_rows = grid_n_points(omega_grid),
      n_cols = length(t_grid)
    ))
  }

  n_omega <- grid_n_points(omega_grid)
  n_t <- length(t_grid)

  output <- matrix(0, nrow = n_omega, ncol = n_t)
  for (i in seq_len(n_omega)) {
    omega_i <- grid_point_at(omega_grid, i)
    output[i, ] <- as.numeric(spec$profile_eval(omega_i, t_grid, theta, control))
  }

  output
}
fixed_ks_distance_matrix <- function(data, spec, omega_grid, control, omega_input = NULL) {
  # Preserve zero self-distances when the fixed grid equals the closed sample.
  if (inherits(data, "logistic_gaussian_simplex_data") &&
      identical(omega_input, data$simplex)) {
    omega_grid <- data
  }
  distances <- tryCatch(
    spec$distance_matrix(data, omega_grid, control),
    error = function(e) stop("Could not compute distances for the fixed KS grid: ",
                             conditionMessage(e), call. = FALSE)
  )
  if (ncol(distances) != grid_n_points(omega_grid)) {
    stop("`ks_grid$omega_grid` must specify each center separately.", call. = FALSE)
  }
  distances
}

prepare_ks_observed_data <- function(data,
                                     spec,
                                     theta_hat,
                                     ks_grid,
                                     control = list(),
                                     light = FALSE,
                                     share_cvm_statistic = FALSE,
                                     fixed_distances = NULL,
                                     keep_profiles = FALSE) {
  if (!is.list(ks_grid)) {
    stop("KS requires `ks_grid = list(omega_grid = ..., t_grid = ...)`.")
  }

  if (is_sample_unique_distance_ks_grid(ks_grid)) {
    derived_grid <- derive_sample_ks_grid_components(data = data, spec = spec, control = control)
    omega_grid <- derived_grid$omega_grid
    distance_matrix <- derived_grid$distance_matrix
    ks_grid_mode <- "sample_points_unique_distances"
    sorted_rows <- sort_distance_matrix_rows(distance_matrix)
    order_matrix <- sorted_rows$order_matrix
    sorted_distance_matrix <- sorted_rows$sorted_distance_matrix
    n <- nrow(sorted_distance_matrix)

    if (isTRUE(light)) {
      profile_order <- if (keep_profiles) order_matrix
      shared_statistics <- if (isTRUE(share_cvm_statistic)) {
        compute_sample_ks_cvm_observed_stats_light(
          spec = spec,
          normalized_data = derived_grid$normalized_data,
          sorted_distance_matrix = sorted_distance_matrix,
          theta = theta_hat,
          control = control,
          order_matrix = profile_order
        )
      } else {
        statistic <- compute_sample_ks_observed_stat_light(
          spec = spec,
          normalized_data = derived_grid$normalized_data,
          sorted_distance_matrix = sorted_distance_matrix,
          theta = theta_hat,
          control = control,
          order_matrix = profile_order
        )
        if (keep_profiles) statistic else list(ks = statistic)
      }

      prep <- list(
        ks_grid_mode = ks_grid_mode,
        omega_grid = omega_grid,
        t_grid = NULL,
        order_matrix = order_matrix,
        sorted_distance_matrix = sorted_distance_matrix,
        statistic = shared_statistics$ks,
        shared_cvm_statistic = shared_statistics$cvm,
        light = TRUE
      )
      return(c(prep, shared_statistics[setdiff(names(shared_statistics), c("ks", "cvm"))]))
    }

    rank_matrix <- t(vapply(seq_len(n), function(i) {
      as.integer(rank(distance_matrix[i, ], ties.method = "max"))
    }, integer(n)))
    row_index_matrix <- matrix(rep.int(seq_len(n), n), nrow = n, ncol = n)
    rank_linear_index <- row_index_matrix + (rank_matrix - 1L) * n
    empirical_profile <- rank_matrix / n
    theoretical_profile <- compute_theoretical_sample_profile_matrix(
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
      rank_linear_index = rank_linear_index,
      empirical_profile = empirical_profile,
      theoretical_profile = theoretical_profile,
      process_matrix = process_matrix,
      statistic = max(abs(process_matrix)),
      light = FALSE
    ))
  } else {
    if (is.null(ks_grid$omega_grid) || is.null(ks_grid$t_grid)) {
      stop("KS requires `ks_grid = list(omega_grid = ..., t_grid = ...)`.")
    }
    omega_grid <- ks_grid$omega_grid
    t_grid <- as.numeric(ks_grid$t_grid)
    if (length(t_grid) == 0) {
      stop("`ks_grid$t_grid` cannot be empty.")
    }
    distance_matrix <- fixed_distances %||% fixed_ks_distance_matrix(data, spec, omega_grid, control)
    ks_grid_mode <- "fixed"
  }

  ks_cache <- precompute_ks_grid_cache(distance_matrix, t_grid)
  empirical_profile <- compute_grid_empirical_profile(
    distance_matrix,
    t_grid,
    sorted_distance_matrix = ks_cache$sorted_distance_matrix,
    threshold_index_matrix = ks_cache$threshold_index_matrix
  )
  theoretical_profile <- compute_theoretical_profile_matrix(
    spec = spec,
    omega_grid = omega_grid,
    t_grid = t_grid,
    theta = theta_hat,
    control = control
  )

  n <- spec_n_obs(spec, data, control)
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
compute_theoretical_sample_profile_matrix <- function(spec,
                                                     data,
                                                     distance_matrix,
                                                     theta,
                                                     control = list()) {
  debug_memory_log(
    control,
    sprintf("compute_theoretical_sample_profile_matrix: enter spec=%s", spec$name),
    list(distance_matrix = distance_matrix)
  )
  fast_output <- spec_sample_profile_matrix_eval(
    spec = spec,
    data = data,
    distance_matrix = distance_matrix,
    theta = theta,
    control = control
  )
  if (!is.null(fast_output)) {
    n <- nrow(distance_matrix)
    debug_memory_log(control, "compute_theoretical_sample_profile_matrix: fast_output", list(fast_output = fast_output))
    return(ensure_profile_matrix(fast_output, n_rows = n, n_cols = n))
  }

  n <- nrow(distance_matrix)
  output <- matrix(0, nrow = n, ncol = n)
  normalized_data <- spec_admitted_data(spec, data, control)

  for (i in seq_len(n)) {
    omega_i <- spec_observation_at_normalized(spec, normalized_data, i, control)
    output[i, ] <- as.numeric(spec$profile_eval(omega_i, distance_matrix[i, ], theta, control))
  }

  output
}
compute_theoretical_sample_profile_sorted_block <- function(spec,
                                                            normalized_data,
                                                            sorted_distance_matrix,
                                                            theta,
                                                            row_indices,
                                                            prepared = NULL,
                                                            control = list()) {
  fast_output <- spec_sample_profile_sorted_block_eval(
    spec = spec,
    data = normalized_data,
    sorted_distance_matrix = sorted_distance_matrix,
    theta = theta,
    row_indices = row_indices,
    prepared = prepared,
    control = control
  )
  if (!is.null(fast_output)) {
    return(ensure_profile_matrix(
      fast_output,
      n_rows = length(row_indices),
      n_cols = ncol(sorted_distance_matrix)
    ))
  }

  output <- matrix(
    0,
    nrow = length(row_indices),
    ncol = ncol(sorted_distance_matrix)
  )

  for (k in seq_along(row_indices)) {
    i <- row_indices[[k]]
    omega_i <- spec_observation_at_normalized(
      spec,
      normalized_data,
      i,
      control
    )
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
normalize_observed_profile_n_cores <- function(n_cores = 1L,
                                               n_blocks = 1L) {
  n_cores <- as.integer(n_cores)
  n_blocks <- as.integer(n_blocks)

  if (length(n_cores) != 1L ||
      !is.finite(n_cores) ||
      n_cores < 1L) {
    stop(
      "`control$observed_profile_n_cores` must be a positive integer."
    )
  }
  if (length(n_blocks) != 1L ||
      !is.finite(n_blocks) ||
      n_blocks < 1L) {
    stop("`n_blocks` must be a positive integer.")
  }

  min(n_cores, n_blocks)
}
make_observed_profile_row_blocks <- function(n_rows, block_size) {
  starts <- seq.int(1L, n_rows, by = block_size)
  lapply(starts, function(block_start) {
    block_end <- min(block_start + block_size - 1L, n_rows)
    block_start:block_end
  })
}
is_block_vector <- function(x, n) {
  is.numeric(x) && is.null(dim(x)) && length(x) == n
}

.psock_block_state <- new.env(parent = emptyenv())
psock_set_block_state <- function(state) {
  .psock_block_state$value <- state
  invisible(NULL)
}
psock_run_block <- function(item, fun) {
  tryCatch(list(index = item$index, value = fun(.psock_block_state$value, item$payload)),
           error = identity)
}
# On Windows, stopCluster() fails on a lost worker and skips the rest: stop each node on its own.
stop_psock_cluster <- function(cl) {
  for (i in seq_along(cl)) {
    if (inherits(try(parallel::stopCluster(cl[i]), silent = TRUE), "try-error")) {
      try(close(cl[[i]]$con), silent = TRUE)
    }
  }
}

map_checked_blocks <- function(blocks, worker, n_cores, label, progress = FALSE,
                               progress_label = label, mc_set_seed = TRUE, psock = NULL) {
  ids <- seq_along(blocks)
  sizes <- lengths(blocks)
  cores <- if (.Platform$OS.type == "unix") min(n_cores, length(ids)) else 1L
  # `psock` (list(fun, state, payload)) is only forced on this condition, so the Unix routes never build it.
  workers <- min(n_cores, length(ids))
  # A user-supplied normal generator needs the caller's DLL, which PSOCK workers lack: run locally.
  use_psock <- workers > 1L &&
    (.Platform$OS.type != "unix" || isTRUE(getOption("gofmetric.psock"))) && !is.null(psock) &&
    RNGkind()[[2L]] != "user-supplied"
  if (progress) {
    pb <- utils::txtProgressBar(min = 0, max = sum(sizes), style = 3, file = stderr())
    on.exit(close(pb), add = TRUE)
    cat(sprintf("\n[%s] ", progress_label), file = stderr())
  }
  run <- function(i) tryCatch(list(index = i, value = worker(i)), error = identity)
  results <- vector("list", length(ids))
  completed <- 0L
  store <- function(i, item) {
    if (inherits(item, "error") || inherits(item, "try-error")) {
      cause <- if (inherits(item, "error")) conditionMessage(item) else as.character(item)
      stop(sprintf("%s block %d failed: %s", label, i, cause), call. = FALSE)
    }
    if (!is.list(item) || !identical(item$index, i) || is.null(item$value)) {
      stop(sprintf("%s block %d: missing or misindexed result.", label, i), call. = FALSE)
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
    parallel::clusterCall(cl, .libPaths, .libPaths())
    parallel::clusterCall(cl, loadNamespace, "gofmetric")
    # Settings that forked workers inherit: the normal generator (Monte Carlo rescue) and the matrix product.
    parallel::clusterCall(cl, RNGkind, normal.kind = RNGkind()[[2L]])
    parallel::clusterCall(cl, options, matprod = getOption("matprod"))
    parallel::clusterCall(cl, psock_set_block_state, psock$state)   # once per process
    for (wave in split(ids, ceiling(seq_along(ids) / workers))) {
      items <- lapply(wave, function(i) list(index = i, payload = psock$payload(i)))
      done <- tryCatch(
        parallel::clusterApply(cl, items, psock_run_block, psock$fun),
        error = function(e) stop(sprintf("%s: PSOCK worker failed: %s", label,
                                         conditionMessage(e)), call. = FALSE))
      for (k in seq_along(wave)) store(wave[[k]], done[[k]])
    }
  } else if (cores <= 1L) {
    for (i in ids) store(i, run(i))
  } else if (!progress) {
    batch <- parallel::mclapply(ids, run, mc.cores = cores, mc.set.seed = mc_set_seed)
    if (length(batch) > length(ids)) {
      stop(sprintf("%s: unexpected extra result after block %d.", label, length(ids)),
           call. = FALSE)
    }
    for (i in ids) store(i, if (i <= length(batch)) batch[[i]])
  } else {
    # Collect ready jobs only. Cleanup is restricted to this call's active children.
    active <- list()
    on.exit(suspendInterrupts({
      if (length(active)) {
        tools::pskill(as.integer(names(active)), signal = tools::SIGKILL)
        suppressWarnings(parallel::mccollect(lapply(active, `[[`, "job")))
      }
    }), add = TRUE)
    if (mc_set_seed) parallel::mc.reset.stream()
    launch <- function(i) suspendInterrupts({
      job <- parallel::mcparallel(run(i), mc.set.seed = mc_set_seed, silent = TRUE)
      active[[as.character(job$pid)]] <<- list(job = job, index = i)
    })
    for (i in seq_len(cores)) launch(i)
    next_index <- cores + 1L
    while (length(active)) {
      # Defer interrupts until collected jobs have been removed from the cleanup set.
      suspendInterrupts({
        ready <- suppressWarnings(parallel::mccollect(lapply(active, `[[`, "job"),
                                                     wait = FALSE, timeout = 0.5))
        finished <- active[names(ready)]
        active[names(ready)] <- NULL
      })
      for (pid in names(ready)) {
        store(finished[[pid]]$index, ready[[pid]])
        if (next_index <= length(ids)) {
          launch(next_index)
          next_index <- next_index + 1L
        }
      }
    }
  }
  results
}

map_observed_profile_blocks <- function(row_blocks,
                                        worker,
                                        n_cores = 1L, joint = FALSE, keep_profiles = FALSE,
                                        psock = NULL) {
  if (!is.list(row_blocks) || length(row_blocks) == 0L) {
    stop("`row_blocks` must be a non-empty list.")
  }
  if (!is.function(worker)) {
    stop("`worker` must be a function.")
  }

  n_cores <- normalize_observed_profile_n_cores(
    n_cores = n_cores,
    n_blocks = length(row_blocks)
  )

  map_checked_blocks(row_blocks, function(i) {
    check_observed_profile_block(worker(row_blocks[[i]]), joint, keep_profiles)
  }, n_cores, "Observed-profile", mc_set_seed = FALSE, psock = psock)
}
check_observed_profile_block <- function(value, joint, keep_profiles) {
  summary <- if (keep_profiles && is.list(value)) value$summary else value
  valid <- if (joint) {
    is.list(summary) && identical(names(summary), c("ks", "cvm_sum")) &&
      is_block_vector(summary$ks, 1L) && is_block_vector(summary$cvm_sum, 1L)
  } else {
    is_block_vector(summary, 1L)
  }
  if (!valid) stop("missing or incompatible observed-profile summary.")
  value
}
observed_profile_block <- function(state, row_indices) {
  empirical <- compute_sorted_empirical_profile_block(
    sorted_distance_matrix = state$sorted_distance_matrix,
    row_indices = row_indices
  )
  theoretical <- compute_theoretical_sample_profile_sorted_block(
    spec = state$spec,
    normalized_data = state$normalized_data,
    sorted_distance_matrix = state$sorted_distance_matrix,
    theta = state$theta,
    row_indices = row_indices,
    prepared = state$prepared,
    control = state$control
  )
  summary <- state$summarize(sqrt(state$n) * (empirical - theoretical))
  if (!state$keep_profiles) return(summary)
  list(summary = summary, empirical = empirical, theoretical = theoretical)
}
# PSOCK only: set the caller's profile backend, which forked workers inherit.
observed_profile_psock_block <- function(state, row_indices) {
  with_distance_profile_backend(state$backend, check_observed_profile_block(
    observed_profile_block(state, row_indices), state$joint, state$keep_profiles))
}
# Named summaries are serialized by reference.
observed_profile_summary_ks <- function(process) max(abs(process))
observed_profile_summary_ks_cvm <- function(process) list(ks = max(abs(process)), cvm_sum = sum(process^2))
observed_profile_summary_cvm <- function(process) sum(process^2)
compute_sample_observed_profile_blocks <- function(
    spec, normalized_data, sorted_distance_matrix, theta, control, block_size,
    summarize, order_matrix, joint = FALSE) {
  n <- nrow(sorted_distance_matrix)
  keep_profiles <- !is.null(order_matrix)
  prepared <- spec_sample_profile_sorted_prepare(
    spec = spec,
    data = normalized_data,
    sorted_distance_matrix = sorted_distance_matrix,
    theta = theta,
    control = control
  )
  row_blocks <- make_observed_profile_row_blocks(n, block_size)

  obs_state <- list(spec = spec, normalized_data = normalized_data,
                    sorted_distance_matrix = sorted_distance_matrix, theta = theta,
                    prepared = prepared, control = control, n = n, summarize = summarize,
                    keep_profiles = keep_profiles, joint = joint)
  blocks <- map_observed_profile_blocks(
    row_blocks = row_blocks,
    joint = joint, keep_profiles = keep_profiles,
    n_cores = control$observed_profile_n_cores %||% 1L,
    worker = function(row_indices) observed_profile_block(obs_state, row_indices),
    # Only forced in the PSOCK branch.
    psock = list(fun = observed_profile_psock_block,
                 state = c(obs_state, list(backend = distance_profile_backend_current())),
                 payload = function(i) row_blocks[[i]])
  )
  if (!keep_profiles) return(list(summaries = blocks))

  empirical_profile <- theoretical_profile <- matrix(0, n, n)
  for (i in seq_along(row_blocks)) {
    rows <- row_blocks[[i]]
    block <- blocks[[i]]
    expected <- c(length(rows), n)
    if (!identical(dim(block$empirical), expected) ||
        !identical(dim(block$theoretical), expected)) {
      stop(sprintf("Invalid observed profiles in block %d.", i), call. = FALSE)
    }
    for (j in seq_along(rows)) {
      row <- rows[[j]]
      columns <- order_matrix[row, ]
      empirical_profile[row, columns] <- block$empirical[j, ]
      theoretical_profile[row, columns] <- block$theoretical[j, ]
    }
  }
  list(
    summaries = lapply(blocks, `[[`, "summary"),
    profiles = list(empirical_profile = empirical_profile, theoretical_profile = theoretical_profile)
  )
}
compute_sample_ks_observed_stat_light <- function(spec,
                                                  normalized_data,
                                                  sorted_distance_matrix,
                                                  theta,
                                                  control = list(),
                                                  order_matrix = NULL) {
  n <- nrow(sorted_distance_matrix)
  block_size <- normalize_ks_block_size(
    block_size = control$ks_block_size %||% NULL,
    n_rows = n
  )
  blocks <- compute_sample_observed_profile_blocks(
    spec, normalized_data, sorted_distance_matrix, theta, control, block_size,
    summarize = observed_profile_summary_ks,
    order_matrix = order_matrix
  )
  statistic <- max(unlist(blocks$summaries, use.names = FALSE))
  if (is.null(order_matrix)) statistic else c(list(ks = statistic), blocks$profiles)
}
compute_sample_ks_cvm_observed_stats_light <- function(
    spec,
    normalized_data,
    sorted_distance_matrix,
    theta,
    control = list(),
    order_matrix = NULL) {
  n <- nrow(sorted_distance_matrix)
  ks_block_size <- normalize_ks_block_size(
    block_size = control$ks_block_size %||% NULL,
    n_rows = n
  )
  cvm_block_size <- normalize_ks_block_size(
    block_size = control$cvm_block_size %||% control$ks_block_size %||% NULL,
    n_rows = n,
    arg_name = "`control$cvm_block_size`"
  )
  block_size <- min(ks_block_size, cvm_block_size)
  blocks <- compute_sample_observed_profile_blocks(
    spec, normalized_data, sorted_distance_matrix, theta, control, block_size,
    summarize = observed_profile_summary_ks_cvm,
    order_matrix = order_matrix, joint = TRUE
  )
  statistics <- list(
    ks = max(vapply(blocks$summaries, `[[`, numeric(1L), "ks")),
    cvm = sum(vapply(blocks$summaries, `[[`, numeric(1L), "cvm_sum")) / (n * n)
  )
  c(statistics, blocks$profiles)
}
compute_cvm_observed_stat_light <- function(spec,
                                            normalized_data,
                                            sorted_distance_matrix,
                                            theta,
                                            control = list(),
                                            order_matrix = NULL) {
  n <- nrow(sorted_distance_matrix)
  block_size <- normalize_ks_block_size(
    block_size = control$cvm_block_size %||% control$ks_block_size %||% NULL,
    n_rows = n,
    arg_name = "`control$cvm_block_size`"
  )
  blocks <- compute_sample_observed_profile_blocks(
    spec, normalized_data, sorted_distance_matrix, theta, control, block_size,
    summarize = observed_profile_summary_cvm,
    order_matrix = order_matrix
  )
  statistic <- sum(unlist(blocks$summaries, use.names = FALSE)) / (n * n)
  if (is.null(order_matrix)) statistic else c(list(statistic = statistic), blocks$profiles)
}
prepare_cvm_observed_data <- function(data,
                                      spec,
                                      theta_hat,
                                      control = list(),
                                      light = FALSE,
                                      keep_profiles = FALSE) {
  # A specialised prep may discard the ordering data required by the streamed
  # fast multiplier path.  When only the statistic is requested, use the
  # generic lightweight representation instead.
  fast_prep <- if (isTRUE(light)) NULL else {
    spec_cvm_prepare(spec, data = data, theta_hat = theta_hat, control = control)
  }
  if (!is.null(fast_prep)) {
    return(fast_prep)
  }

  debug_memory_log(control, "prepare_cvm_observed_data: before distance_matrix")
  distance_matrix <- spec$distance_matrix(data, data, control)
  debug_memory_log(control, "prepare_cvm_observed_data: after distance_matrix", list(distance_matrix = distance_matrix))
  sorted_rows <- sort_distance_matrix_rows(distance_matrix)
  order_matrix <- sorted_rows$order_matrix
  sorted_distance_matrix <- sorted_rows$sorted_distance_matrix
  n <- nrow(distance_matrix)

  if (isTRUE(light)) {
    statistic <- compute_cvm_observed_stat_light(
      spec = spec,
      normalized_data = spec_admitted_data(spec, data, control),
      sorted_distance_matrix = sorted_distance_matrix,
      theta = theta_hat,
      control = control,
      order_matrix = if (keep_profiles) order_matrix
    )

    if (!keep_profiles) statistic <- list(statistic = statistic)
    return(c(list(
      order_matrix = order_matrix,
      sorted_distance_matrix = sorted_distance_matrix
    ), statistic, list(light = TRUE)))
  }

  rank_matrix <- t(vapply(seq_len(n), function(i) {
    as.integer(rank(distance_matrix[i, ], ties.method = "max"))
  }, integer(n)))
  debug_memory_log(control, "prepare_cvm_observed_data: after rank_matrix", list(rank_matrix = rank_matrix))

  order_list <- lapply(seq_len(n), function(i) {
    order(distance_matrix[i, ])
  })
  row_index_matrix <- matrix(rep.int(seq_len(n), n), nrow = n, ncol = n)
  rank_linear_index <- row_index_matrix + (rank_matrix - 1L) * n
  debug_memory_log(
    control,
    "prepare_cvm_observed_data: after ordering structures",
    list(
      order_matrix = order_matrix,
      rank_linear_index = rank_linear_index
    )
  )

  empirical_profile <- rank_matrix / n
  debug_memory_log(control, "prepare_cvm_observed_data: after empirical_profile", list(empirical_profile = empirical_profile))
  theoretical_profile <- compute_theoretical_sample_profile_matrix(
    spec = spec,
    data = data,
    distance_matrix = distance_matrix,
    theta = theta_hat,
    control = control
  )
  debug_memory_log(control, "prepare_cvm_observed_data: after theoretical_profile", list(theoretical_profile = theoretical_profile))

  process_matrix <- sqrt(n) * (empirical_profile - theoretical_profile)
  debug_memory_log(control, "prepare_cvm_observed_data: after process_matrix", list(process_matrix = process_matrix))

  list(
    distance_matrix = distance_matrix,
    rank_matrix = rank_matrix,
    order_list = order_list,
    order_matrix = order_matrix,
    sorted_distance_matrix = sorted_distance_matrix,
    rank_linear_index = rank_linear_index,
    empirical_profile = empirical_profile,
    theoretical_profile = theoretical_profile,
    process_matrix = process_matrix,
    statistic = mean(process_matrix^2),
    light = FALSE
  )
}
prepare_cvm_observed_data_from_sample_ks <- function(data,
                                                      spec,
                                                      theta_hat,
                                                      ks_prep,
                                                      control = list()) {
  if (!isTRUE(ks_prep$light) ||
      !identical(ks_prep$ks_grid_mode %||% "", "sample_points_unique_distances")) {
    stop("A lightweight sample-based KS preparation is required to share its CvM cache.")
  }

  normalized_data <- spec_admitted_data(spec, data, control)
  n <- spec_n_obs_normalized(spec, normalized_data, control)
  if (!identical(dim(ks_prep$order_matrix), c(n, n)) ||
      !identical(dim(ks_prep$sorted_distance_matrix), c(n, n))) {
    stop("The KS ordering cache has incompatible dimensions for the CvM statistic.")
  }

  c(list(
    order_matrix = ks_prep$order_matrix,
    sorted_distance_matrix = ks_prep$sorted_distance_matrix,
    statistic = if (!is.null(ks_prep$shared_cvm_statistic)) {
      ks_prep$shared_cvm_statistic
    } else {
      compute_cvm_observed_stat_light(
        spec = spec,
        normalized_data = normalized_data,
        sorted_distance_matrix = ks_prep$sorted_distance_matrix,
        theta = theta_hat,
        control = control
      )
    },
    light = TRUE,
    shared_with_ks = TRUE
  ), ks_prep[intersect(c("empirical_profile", "theoretical_profile"), names(ks_prep))])
}
prepare_cvm_observed_data_from_full_sample_ks <- function(ks_prep) {
  required <- c(
    "distance_matrix", "rank_matrix", "order_matrix", "sorted_distance_matrix",
    "rank_linear_index", "empirical_profile", "theoretical_profile",
    "process_matrix", "statistic", "ks_grid_mode", "light"
  )
  if (!all(required %in% names(ks_prep)) || isTRUE(ks_prep$light) ||
      !identical(ks_prep$ks_grid_mode %||% "", "sample_points_unique_distances")) {
    stop("A full sample-based KS preparation is required to share its CvM cache.")
  }

  list(
    distance_matrix = ks_prep$distance_matrix,
    rank_matrix = ks_prep$rank_matrix,
    order_matrix = ks_prep$order_matrix,
    sorted_distance_matrix = ks_prep$sorted_distance_matrix,
    rank_linear_index = ks_prep$rank_linear_index,
    empirical_profile = ks_prep$empirical_profile,
    theoretical_profile = ks_prep$theoretical_profile,
    process_matrix = ks_prep$process_matrix,
    statistic = mean(ks_prep$process_matrix^2),
    light = FALSE,
    shared_with_ks = TRUE
  )
}
reestimated_sample_ks_cvm_fusion_eligible <- function(spec,
                                                       ks_prep,
                                                       cvm_prep,
                                                       want_ks,
                                                       want_cvm,
                                                       control = list()) {
  requested <- control$reestimated_fuse_ks_cvm %||% TRUE
  if (length(requested) != 1L || is.na(requested) || !is.logical(requested)) {
    stop("`control$reestimated_fuse_ks_cvm` must be TRUE or FALSE when supplied.")
  }
  if (!isTRUE(requested) || !isTRUE(want_ks) || !isTRUE(want_cvm) ||
      is.null(ks_prep) || is.null(cvm_prep) ||
      !identical(ks_prep$ks_grid_mode %||% "", "sample_points_unique_distances") ||
      !isTRUE(cvm_prep$shared_with_ks) || isTRUE(ks_prep$light) ||
      isTRUE(cvm_prep$light) || is.function(spec$cvm_prepare) ||
      is.function(spec$cvm_bootstrap_stat)) {
    return(FALSE)
  }
  identical(ks_prep$distance_matrix, cvm_prep$distance_matrix) &&
    identical(ks_prep$rank_matrix, cvm_prep$rank_matrix) &&
    identical(ks_prep$rank_linear_index, cvm_prep$rank_linear_index) &&
    identical(ks_prep$empirical_profile, cvm_prep$empirical_profile) &&
    identical(ks_prep$theoretical_profile, cvm_prep$theoretical_profile)
}
compute_weighted_sample_profile_matrix <- function(order_matrix = NULL,
                                                   rank_linear_index = NULL,
                                                   normalized_weights,
                                                   order_list = NULL,
                                                   rank_matrix = NULL) {
  if (is.null(order_matrix) && !is.null(order_list)) {
    n_from_list <- length(order_list)
    order_matrix <- t(vapply(seq_len(n_from_list), function(i) {
      as.integer(order_list[[i]])
    }, integer(length(order_list[[1]]))))
  }
  if (is.null(rank_linear_index) && !is.null(rank_matrix)) {
    n_from_rank <- nrow(rank_matrix)
    row_index_matrix <- matrix(rep.int(seq_len(n_from_rank), n_from_rank), nrow = n_from_rank, ncol = n_from_rank)
    rank_linear_index <- row_index_matrix + (rank_matrix - 1L) * n_from_rank
  }
  if (is.null(order_matrix) || is.null(rank_linear_index)) {
    stop("Weighted sample profile requires either `(order_matrix, rank_linear_index)` or `(order_list, rank_matrix)`.")
  }

  if (identical(distance_profile_backend_current(), "cpp")) {
    return(distance_profile_cpp_call(
      "cpp_dp_weighted_sample_profile_linear",
      order_matrix,
      as.integer(rank_linear_index),
      normalized_weights
    ))
  }

  n <- nrow(order_matrix)
  ordered_weights_matrix <- matrix(
    normalized_weights[order_matrix],
    nrow = n,
    ncol = n
  )
  cumulative_weights_matrix <- ordered_weights_matrix

  if (n >= 2L) {
    for (j in 2:n) {
      cumulative_weights_matrix[, j] <- cumulative_weights_matrix[, j] +
        cumulative_weights_matrix[, j - 1L]
    }
  }

  matrix(cumulative_weights_matrix[rank_linear_index] / n, nrow = n, ncol = n)
}
normalize_ks_block_size <- function(block_size,
                                    n_rows,
                                    default = min(as.integer(n_rows), 64L),
                                    arg_name = "`control$ks_block_size`") {
  resolved <- block_size %||% default
  resolved <- as.integer(resolved)
  if (!is.finite(resolved) || resolved <= 0L) {
    stop(sprintf("%s must be a strictly positive integer.", arg_name))
  }
  min(resolved, as.integer(n_rows))
}
compute_weighted_sample_profile_rows <- function(order_matrix,
                                                 rank_matrix,
                                                 normalized_weights,
                                                 row_indices) {
  order_block <- order_matrix[row_indices, , drop = FALSE]
  rank_block <- rank_matrix[row_indices, , drop = FALSE]
  if (identical(distance_profile_backend_current(), "cpp")) {
    return(distance_profile_cpp_call(
      "cpp_dp_weighted_sample_profile_rows",
      order_block,
      rank_block,
      normalized_weights
    ))
  }
  block_n <- nrow(order_block)
  n_total <- ncol(order_block)

  ordered_weights_matrix <- matrix(
    normalized_weights[order_block],
    nrow = block_n,
    ncol = n_total
  )
  cumulative_weights_matrix <- ordered_weights_matrix
  if (n_total >= 2L) {
    for (j in 2:n_total) {
      cumulative_weights_matrix[, j] <- cumulative_weights_matrix[, j] +
        cumulative_weights_matrix[, j - 1L]
    }
  }

  block_row_index <- matrix(rep.int(seq_len(block_n), n_total), nrow = block_n, ncol = n_total)
  block_linear_index <- block_row_index + (rank_block - 1L) * block_n
  matrix(cumulative_weights_matrix[block_linear_index] / n_total, nrow = block_n, ncol = n_total)
}
compute_theoretical_sample_profile_block <- function(spec,
                                                     normalized_data,
                                                     distance_matrix,
                                                     theta,
                                                     row_indices,
                                                     control = list()) {
  output <- matrix(0, nrow = length(row_indices), ncol = ncol(distance_matrix))

  for (k in seq_along(row_indices)) {
    i <- row_indices[[k]]
    omega_i <- spec_observation_at_normalized(spec, normalized_data, i, control)
    output[k, ] <- as.numeric(spec$profile_eval(omega_i, distance_matrix[i, ], theta, control))
  }

  output
}
compute_ks_sample_stat_blocked <- function(spec,
                                           normalized_data,
                                           ks_prep,
                                           normalized_weights,
                                           scale_factor = 1,
                                           theta_star = NULL,
                                           null_type = c("simple", "composite"),
                                           control = list()) {
  null_type <- match.arg(null_type)
  n <- nrow(ks_prep$distance_matrix)
  block_size <- normalize_ks_block_size(
    block_size = control$ks_block_size %||% NULL,
    n_rows = n
  )
  block_max <- 0

  for (block_start in seq.int(1L, n, by = block_size)) {
    block_end <- min(block_start + block_size - 1L, n)
    row_indices <- block_start:block_end
    empirical_star_block <- compute_weighted_sample_profile_rows(
      order_matrix = ks_prep$order_matrix,
      rank_matrix = ks_prep$rank_matrix,
      normalized_weights = normalized_weights,
      row_indices = row_indices
    )

    if (identical(null_type, "simple")) {
      process_block <- scale_factor * sqrt(n) * (
        empirical_star_block - ks_prep$empirical_profile[row_indices, , drop = FALSE]
      )
    } else {
      theoretical_star_block <- compute_theoretical_sample_profile_block(
        spec = spec,
        normalized_data = normalized_data,
        distance_matrix = ks_prep$distance_matrix,
        theta = theta_star,
        row_indices = row_indices,
        control = control
      )
      process_block <- scale_factor * sqrt(n) * (
        (empirical_star_block - theoretical_star_block) -
          (ks_prep$empirical_profile[row_indices, , drop = FALSE] -
             ks_prep$theoretical_profile[row_indices, , drop = FALSE])
      )
    }

    block_max <- max(block_max, max(abs(process_block)))
  }

  block_max
}
