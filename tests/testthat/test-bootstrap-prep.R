test_that("weighted empirical profiles preserve ties bitwise", {
  set.seed(2026072208)
  for (case_index in seq_len(25L)) {
    n <- sample(3:40, 1L)
    distance_matrix <- matrix(
      sample(c(0, 0.25, 0.5, 1, 2), n * n, replace = TRUE),
      nrow = n,
      ncol = n
    )
    order_matrix <- t(vapply(seq_len(n), function(i) {
      as.integer(order(distance_matrix[i, ]))
    }, integer(n)))
    rank_matrix <- t(vapply(seq_len(n), function(i) {
      as.integer(rank(distance_matrix[i, ], ties.method = "max"))
    }, integer(n)))
    row_index_matrix <- matrix(rep.int(seq_len(n), n), nrow = n, ncol = n)
    rank_linear_index <- row_index_matrix + (rank_matrix - 1L) * n
    weights <- rexp(n)
    weights <- weights / mean(weights)

    r_value <- with_distance_profile_backend(
      "r",
      compute_weighted_sample_profile_matrix(
        order_matrix = order_matrix,
        rank_linear_index = rank_linear_index,
        normalized_weights = weights
      )
    )
    cpp_value <- with_distance_profile_backend(
      "cpp",
      compute_weighted_sample_profile_matrix(
        order_matrix = order_matrix,
        rank_linear_index = rank_linear_index,
        normalized_weights = weights
      )
    )
    expect_identical(cpp_value, r_value, info = paste("tie case", case_index))
  }
})

test_that("multiplier helpers normalize weights correctly", {
  normalized <- normalize_multiplier_weights(c(1, 2, 3))
  expect_equal(normalized, c(0.5, 1, 1.5), tolerance = 1e-12)
  expect_equal(sum(normalized), 3, tolerance = 1e-12)

  spec <- resolve_multiplier_spec(NULL)
  draws <- generate_multiplier_matrix(B = 3, n = 4, multiplier_spec = spec, seed = 123)
  expect_equal(dim(draws), c(3, 4))
  expect_true(all(draws >= 0))
})

test_that("KS cached grid profiles match the naive computation", {
  distance_matrix <- matrix(c(
    0.10, 0.40, 0.70,
    0.20, 0.50, 0.90
  ), nrow = 3, ncol = 2)
  t_grid <- c(0.25, 0.60)
  weights <- c(0.6, 0.9, 1.5)

  order_matrix <- t(vapply(seq_len(ncol(distance_matrix)), function(j) {
    as.integer(order(distance_matrix[, j]))
  }, integer(nrow(distance_matrix))))

  sorted_distance_matrix <- matrix(0, nrow = ncol(distance_matrix), ncol = nrow(distance_matrix))
  for (j in seq_len(ncol(distance_matrix))) {
    sorted_distance_matrix[j, ] <- distance_matrix[order_matrix[j, ], j]
  }

  threshold_index_matrix <- t(vapply(seq_len(ncol(distance_matrix)), function(j) {
    as.integer(findInterval(t_grid, sorted_distance_matrix[j, ]))
  }, integer(length(t_grid))))

  fast_empirical <- compute_grid_empirical_profile(
    distance_matrix,
    t_grid,
    sorted_distance_matrix = sorted_distance_matrix,
    threshold_index_matrix = threshold_index_matrix
  )
  slow_empirical <- compute_grid_empirical_profile(distance_matrix, t_grid)

  fast_weighted <- compute_grid_weighted_profile(
    distance_matrix,
    t_grid,
    weights,
    sorted_distance_matrix = sorted_distance_matrix,
    order_matrix = order_matrix,
    threshold_index_matrix = threshold_index_matrix
  )
  slow_weighted <- compute_grid_weighted_profile(distance_matrix, t_grid, weights)

  expect_equal(fast_empirical, slow_empirical, tolerance = 1e-12)
  expect_equal(fast_weighted, slow_weighted, tolerance = 1e-12)
})

test_that("KS defaults to the sample-based candidate set when no grid is supplied", {
  x <- c(-1.2, -0.5, 0.2, 0.9, 1.4, 2.1)
  null <- list(type = "simple", theta = list(mu = 0, sigma = 1))

  result_default <- multiplier_bootstrap_normal(
    data = x,
    null = null,
    statistics = "ks",
    ks_grid = NULL,
    B = 8,
    seed = 42,
    n_cores = 1
  )

  result_explicit <- multiplier_bootstrap_normal(
    data = x,
    null = null,
    statistics = "ks",
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 8,
    seed = 42,
    n_cores = 1
  )

  expect_identical(result_default$grid$mode, "sample_points_unique_distances")
  expect_equal(
    result_default$bootstrap$statistics$ks,
    result_explicit$bootstrap$statistics$ks,
    tolerance = 1e-12
  )
  expect_equal(
    result_default$observed$ks$statistic,
    result_explicit$observed$ks$statistic,
    tolerance = 1e-12
  )
})

test_that("sample-based KS preparation uses the Proposition 3.4 candidate set", {
  x <- c(-1, 0, 2)
  spec <- make_normal_spec(unknown_param = "both")
  theta_hat <- list(mu = 0, sigma = 1)

  ks_prep <- prepare_ks_observed_data(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    ks_grid = make_sample_unique_distance_ks_grid(),
    control = list()
  )

  n <- length(x)
  distance_matrix <- abs(outer(x, x, FUN = "-"))
  rank_matrix <- t(vapply(seq_len(n), function(i) {
    as.integer(rank(distance_matrix[i, ], ties.method = "max"))
  }, integer(n)))

  expect_identical(ks_prep$ks_grid_mode, "sample_points_unique_distances")
  expect_null(ks_prep$t_grid)
  expect_equal(dim(ks_prep$distance_matrix), c(n, n))
  expect_equal(dim(ks_prep$empirical_profile), c(n, n))
  expect_equal(ks_prep$empirical_profile, rank_matrix / n, tolerance = 1e-12)
})

test_that("sample-based KS block helpers agree with the full matrix computation", {
  x <- c(-1, 0, 2, 3)
  spec <- make_normal_spec(unknown_param = "both")
  theta_obs <- list(mu = 0, sigma = 1)
  theta_star <- list(mu = 0.25, sigma = 1.15)
  normalized_weights <- c(0.7, 1.1, 1.0, 1.2)

  ks_prep <- prepare_ks_observed_data(
    data = x,
    spec = spec,
    theta_hat = theta_obs,
    ks_grid = make_sample_unique_distance_ks_grid(),
    control = list()
  )

  full_weighted <- compute_weighted_sample_profile_matrix(
    order_matrix = ks_prep$order_matrix,
    rank_linear_index = ks_prep$rank_linear_index,
    normalized_weights = normalized_weights
  )
  block_weighted <- rbind(
    compute_weighted_sample_profile_rows(
      order_matrix = ks_prep$order_matrix,
      rank_matrix = ks_prep$rank_matrix,
      normalized_weights = normalized_weights,
      row_indices = 1:2
    ),
    compute_weighted_sample_profile_rows(
      order_matrix = ks_prep$order_matrix,
      rank_matrix = ks_prep$rank_matrix,
      normalized_weights = normalized_weights,
      row_indices = 3:4
    )
  )
  expect_equal(block_weighted, full_weighted, tolerance = 1e-12)

  full_theoretical <- compute_theoretical_sample_profile_matrix(
    spec = spec,
    data = x,
    distance_matrix = ks_prep$distance_matrix,
    theta = theta_star,
    control = list()
  )
  block_theoretical <- rbind(
    compute_theoretical_sample_profile_block(
      spec = spec,
      normalized_data = x,
      distance_matrix = ks_prep$distance_matrix,
      theta = theta_star,
      row_indices = 1:2,
      control = list()
    ),
    compute_theoretical_sample_profile_block(
      spec = spec,
      normalized_data = x,
      distance_matrix = ks_prep$distance_matrix,
      theta = theta_star,
      row_indices = 3:4,
      control = list()
    )
  )
  expect_equal(block_theoretical, full_theoretical, tolerance = 1e-12)
})

test_that("sample-based KS blocked statistic matches the full statistic", {
  x <- c(-1, 0, 2, 3)
  spec <- make_normal_spec(unknown_param = "both")
  theta_obs <- list(mu = 0, sigma = 1)
  theta_star <- list(mu = 0.25, sigma = 1.15)
  normalized_weights <- c(0.7, 1.1, 1.0, 1.2)
  scale_factor <- 1.3

  ks_prep <- prepare_ks_observed_data(
    data = x,
    spec = spec,
    theta_hat = theta_obs,
    ks_grid = make_sample_unique_distance_ks_grid(),
    control = list()
  )

  full_weighted <- compute_weighted_sample_profile_matrix(
    order_matrix = ks_prep$order_matrix,
    rank_linear_index = ks_prep$rank_linear_index,
    normalized_weights = normalized_weights
  )

  stat_simple_full <- max(abs(scale_factor * sqrt(length(x)) * (full_weighted - ks_prep$empirical_profile)))
  stat_simple_block <- compute_ks_sample_stat_blocked(
    spec = spec,
    normalized_data = x,
    ks_prep = ks_prep,
    normalized_weights = normalized_weights,
    scale_factor = scale_factor,
    theta_star = NULL,
    null_type = "simple",
    control = list(ks_block_size = 2L)
  )
  expect_equal(stat_simple_block, stat_simple_full, tolerance = 1e-12)

  full_theoretical_star <- compute_theoretical_sample_profile_matrix(
    spec = spec,
    data = x,
    distance_matrix = ks_prep$distance_matrix,
    theta = theta_star,
    control = list()
  )
  stat_comp_full <- max(abs(scale_factor * sqrt(length(x)) * (
    (full_weighted - full_theoretical_star) -
      (ks_prep$empirical_profile - ks_prep$theoretical_profile)
  )))
  stat_comp_block <- compute_ks_sample_stat_blocked(
    spec = spec,
    normalized_data = x,
    ks_prep = ks_prep,
    normalized_weights = normalized_weights,
    scale_factor = scale_factor,
    theta_star = theta_star,
    null_type = "composite",
    control = list(ks_block_size = 2L)
  )
  expect_equal(stat_comp_block, stat_comp_full, tolerance = 1e-12)
})

test_that("fast sample-based KS blocked evaluation matches the reference path", {
  set.seed(2201)
  x <- normalize_vmf_data(rotasym::r_vMF(10, mu = c(0, 0, 1), kappa = 2.5))
  spec <- make_vmf_spec(distance_type = "geodesic", unknown_param = "xi")
  theta_hat <- fit_vmf_theta(x, weights = NULL, null = list(type = "composite"))
  ks_prep <- prepare_ks_observed_data(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    ks_grid = make_sample_unique_distance_ks_grid(),
    control = list()
  )
  prep <- spec_fast_multiplier_prepare(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = NULL,
    control = list(
      derivative_method = "score_mc",
      derivative_mc_size = 1200L,
      derivative_mc_seed = 2202L
    )
  )

  cache <- prepare_fast_ks_sample_cache(
    S_obs = as.matrix(prep$S_obs),
    Vhat = as.matrix(prep$Vhat),
    Psi_aux = as.matrix(prep$Psi_aux),
    ks_prep = ks_prep,
    D_ks_info = prep$D_ks
  )
  multiplier_spec <- resolve_multiplier_spec(NULL)
  weight_matrix <- generate_multiplier_matrix(
    B = 5,
    n = nrow(x),
    multiplier_spec = multiplier_spec,
    seed = 2203L
  )
  centered_weight_block <- t(apply(weight_matrix, 1L, normalize_multiplier_weights)) - 1

  ks_ref <- compute_fast_ks_sample_stats_reference(
    centered_weight_block = centered_weight_block,
    S_obs = as.matrix(prep$S_obs),
    H_ks_sample_cache = cache,
    scale_factor = 1
  )
  ks_block <- compute_fast_ks_sample_stats_blocked(
    centered_weight_block = centered_weight_block,
    S_obs = as.matrix(prep$S_obs),
    H_ks_sample_cache = cache,
    scale_factor = 1,
    control = list(fast_multiplier_ks_block_size = 3L)
  )

  expect_equal(ks_block, ks_ref, tolerance = 1e-12)
})

test_that("sample-based KS lightweight prep reduces retained memory on a large case", {
  set.seed(2311)
  x <- stats::rnorm(220, mean = 0.2, sd = 1.1)
  spec <- make_normal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )

  prep_dense <- prepare_ks_observed_data(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    ks_grid = make_sample_unique_distance_ks_grid(),
    control = list()
  )
  prep_light <- prepare_ks_observed_data(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    ks_grid = make_sample_unique_distance_ks_grid(),
    control = list(),
    light = TRUE
  )

  expect_false(isTRUE(prep_dense$light))
  expect_true(isTRUE(prep_light$light))
  expect_equal(prep_light$statistic, prep_dense$statistic, tolerance = 1e-12)
  expect_lt(
    as.numeric(object.size(prep_light)),
    0.45 * as.numeric(object.size(prep_dense))
  )
})

test_that("lightweight sample KS and CvM share one theoretical-profile pass", {
  set.seed(23115)
  x <- stats::rnorm(36, mean = 0.3, sd = 1.2)
  spec <- make_normal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  original_profile_eval <- spec$profile_eval
  profile_calls <- 0L
  spec$profile_eval <- function(omega, t, theta, control = list()) {
    profile_calls <<- profile_calls + 1L
    original_profile_eval(omega, t, theta, control)
  }
  control <- list(ks_block_size = 11L, cvm_block_size = 7L)

  ks_prep <- prepare_ks_observed_data(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    ks_grid = make_sample_unique_distance_ks_grid(),
    control = control,
    light = TRUE,
    share_cvm_statistic = TRUE
  )
  calls_after_ks <- profile_calls
  cvm_prep <- prepare_cvm_observed_data_from_sample_ks(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    control = control
  )

  expect_equal(calls_after_ks, length(x))
  expect_equal(profile_calls, calls_after_ks)
  expect_equal(
    ks_prep$statistic,
    compute_sample_ks_observed_stat_light(
      spec = spec,
      normalized_data = spec_normalize_data(spec, x, control),
      sorted_distance_matrix = ks_prep$sorted_distance_matrix,
      theta = theta_hat,
      control = control
    ),
    tolerance = 1e-12
  )
  expect_equal(
    cvm_prep$statistic,
    compute_cvm_observed_stat_light(
      spec = spec,
      normalized_data = spec_normalize_data(spec, x, control),
      sorted_distance_matrix = ks_prep$sorted_distance_matrix,
      theta = theta_hat,
      control = control
    ),
    tolerance = 1e-12
  )
})

test_that("fast sample-based KS streamed prep matches the cache path and reduces retained memory", {
  set.seed(2312)
  x <- mvtnorm::rmvnorm(
    n = 160,
    mean = c(0.15, -0.10, 0.20),
    sigma = matrix(c(
      1.00, 0.20, 0.05,
      0.20, 0.85, 0.08,
      0.05, 0.08, 0.75
    ), nrow = 3L, byrow = TRUE)
  )
  spec <- make_mvnormal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  ks_prep <- prepare_ks_observed_data(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    ks_grid = make_sample_unique_distance_ks_grid(),
    control = list()
  )
  prep <- spec_fast_multiplier_prepare(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = NULL,
    control = list(derivative_mc_size = 250L, derivative_mc_seed = 2313L)
  )

  cache <- prepare_fast_ks_sample_cache(
    S_obs = as.matrix(prep$S_obs),
    Vhat = as.matrix(prep$Vhat),
    Psi_aux = as.matrix(prep$Psi_aux),
    ks_prep = ks_prep,
    D_ks_info = prep$D_ks
  )
  stream_prep <- prepare_fast_ks_sample_stream_prep(
    S_obs = as.matrix(prep$S_obs),
    Vhat = as.matrix(prep$Vhat),
    Psi_aux = as.matrix(prep$Psi_aux),
    ks_prep = ks_prep,
    D_ks_info = prep$D_ks,
    control = list(fast_multiplier_cache_corrections = FALSE)
  )
  multiplier_spec <- resolve_multiplier_spec(NULL)
  weight_matrix <- generate_multiplier_matrix(
    B = 4,
    n = nrow(x),
    multiplier_spec = multiplier_spec,
    seed = 2314L
  )
  centered_weight_block <- t(apply(weight_matrix, 1L, normalize_multiplier_weights)) - 1

  ks_ref <- compute_fast_ks_sample_stats_reference(
    centered_weight_block = centered_weight_block,
    S_obs = as.matrix(prep$S_obs),
    H_ks_sample_cache = cache,
    scale_factor = 1
  )
  ks_stream <- compute_fast_ks_sample_stats_streamed(
    centered_weight_block = centered_weight_block,
    ks_sample_stream_prep = stream_prep,
    scale_factor = 1,
    control = list(fast_multiplier_ks_block_size = 12L)
  )

  expect_equal(ks_stream, ks_ref, tolerance = 1e-12)
  expect_lt(
    as.numeric(object.size(stream_prep)),
    0.70 * as.numeric(object.size(cache))
  )
})

test_that("fast CvM streamed evaluation matches the precomputed-block reference", {
  set.seed(2251)
  x <- normalize_vmf_data(rotasym::r_vMF(11, mu = c(0, 0, 1), kappa = 2.2))
  spec <- make_vmf_spec(distance_type = "geodesic", unknown_param = "xi")
  theta_hat <- fit_vmf_theta(x, weights = NULL, null = list(type = "composite"))
  ks_grid <- list(
    omega_grid = generate_canonical_lattice(3, dim = 3),
    t_grid = c(0.4, 0.9)
  )
  ks_prep <- prepare_ks_observed_data(x, spec, theta_hat, ks_grid)
  cvm_prep <- prepare_cvm_observed_data(
    x,
    spec,
    theta_hat,
    control = list(vmf_profile_method = "tabulated")
  )
  prep <- spec_fast_multiplier_prepare(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = list(
      derivative_method = "score_mc",
      derivative_mc_size = 1200L,
      derivative_mc_seed = 2252L
    )
  )

  H_blocks <- prepare_fast_cvm_H_blocks(
    S_obs = as.matrix(prep$S_obs),
    Vhat = as.matrix(prep$Vhat),
    D_cvm = prep$D_cvm,
    observed_distance_matrix = cvm_prep$distance_matrix,
    control = list(fast_multiplier_cvm_block_size = 4L)
  )
  stream_prep <- prepare_fast_cvm_stream_prep(
    S_obs = as.matrix(prep$S_obs),
    Vhat = as.matrix(prep$Vhat),
    D_cvm = prep$D_cvm,
    observed_distance_matrix = cvm_prep$distance_matrix,
    control = list(fast_multiplier_cvm_block_size = 4L)
  )
  multiplier_spec <- resolve_multiplier_spec(NULL)
  weight_matrix <- generate_multiplier_matrix(
    B = 5,
    n = nrow(x),
    multiplier_spec = multiplier_spec,
    seed = 2253L
  )
  centered_weight_block <- t(apply(weight_matrix, 1L, normalize_multiplier_weights)) - 1

  cvm_ref <- vapply(seq_len(nrow(centered_weight_block)), function(i) {
    compute_fast_cvm_stat_chunked(
      centered_weights = centered_weight_block[i, ],
      H_blocks = H_blocks,
      scale_factor = 1
    )
  }, numeric(1))
  cvm_stream <- compute_fast_cvm_stats_streamed(
    centered_weight_block = centered_weight_block,
    cvm_stream_prep = stream_prep,
    scale_factor = 1
  )

  expect_equal(cvm_stream, cvm_ref, tolerance = 1e-12)
})

test_that("generic CvM lightweight prep reduces retained memory on a large case", {
  set.seed(2315)
  x <- mvtnorm::rmvnorm(
    n = 180,
    mean = c(0.10, -0.15, 0.25),
    sigma = matrix(c(
      1.00, 0.12, 0.04,
      0.12, 0.90, 0.07,
      0.04, 0.07, 0.80
    ), nrow = 3L, byrow = TRUE)
  )
  spec <- make_mvnormal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )

  prep_dense <- prepare_cvm_observed_data(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    control = list()
  )
  prep_light <- prepare_cvm_observed_data(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    control = list(),
    light = TRUE
  )

  expect_false(isTRUE(prep_dense$light))
  expect_true(isTRUE(prep_light$light))
  expect_equal(prep_light$statistic, prep_dense$statistic, tolerance = 1e-12)
  expect_lt(
    as.numeric(object.size(prep_light)),
    0.30 * as.numeric(object.size(prep_dense))
  )
})

test_that("streamed fast CvM prep matches the dense route and reduces retained memory", {
  set.seed(2316)
  x <- mvtnorm::rmvnorm(
    n = 180,
    mean = c(0.10, -0.15, 0.25),
    sigma = matrix(c(
      1.00, 0.12, 0.04,
      0.12, 0.90, 0.07,
      0.04, 0.07, 0.80
    ), nrow = 3L, byrow = TRUE)
  )
  spec <- make_mvnormal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  cvm_prep_dense <- prepare_cvm_observed_data(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    control = list()
  )
  cvm_prep_light <- prepare_cvm_observed_data(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    control = list(),
    light = TRUE
  )
  fast_prep_dense <- spec_fast_multiplier_prepare(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = NULL,
    cvm_prep = cvm_prep_dense,
    control = list(derivative_mc_size = 400L, derivative_mc_seed = 2317L)
  )
  fast_prep_light <- spec_fast_multiplier_prepare(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = NULL,
    cvm_prep = cvm_prep_light,
    control = list(derivative_mc_size = 400L, derivative_mc_seed = 2317L)
  )
  stream_dense <- prepare_fast_cvm_stream_prep(
    S_obs = as.matrix(fast_prep_dense$S_obs),
    Vhat = as.matrix(fast_prep_dense$Vhat),
    D_cvm = fast_prep_dense$D_cvm,
    observed_distance_matrix = cvm_prep_dense$distance_matrix,
    control = list(fast_multiplier_cvm_block_size = 12L)
  )
  stream_light <- prepare_fast_cvm_stream_prep(
    S_obs = as.matrix(fast_prep_light$S_obs),
    Vhat = as.matrix(fast_prep_light$Vhat),
    D_cvm = fast_prep_light$D_cvm,
    observed_distance_matrix = NULL,
    Psi_aux = fast_prep_light$Psi_aux,
    cvm_prep = cvm_prep_light,
    control = list(fast_multiplier_cvm_block_size = 12L)
  )
  multiplier_spec <- resolve_multiplier_spec(NULL)
  weight_matrix <- generate_multiplier_matrix(
    B = 4,
    n = nrow(x),
    multiplier_spec = multiplier_spec,
    seed = 2318L
  )
  centered_weight_block <- t(apply(weight_matrix, 1L, normalize_multiplier_weights)) - 1

  cvm_dense <- compute_fast_cvm_stats_streamed(
    centered_weight_block = centered_weight_block,
    cvm_stream_prep = stream_dense,
    scale_factor = 1
  )
  cvm_light <- compute_fast_cvm_stats_streamed(
    centered_weight_block = centered_weight_block,
    cvm_stream_prep = stream_light,
    scale_factor = 1
  )

  expect_equal(cvm_light, cvm_dense, tolerance = 1e-12)
  expect_lt(
    as.numeric(object.size(stream_light)),
    0.65 * as.numeric(object.size(stream_dense))
  )
})

test_that("observed CvM matches the exact double-sum formula", {
  x <- c(-1, 0, 2)
  null <- list(type = "simple", theta = list(mu = 0, sigma = 1))

  result <- multiplier_bootstrap_normal(
    data = x,
    null = null,
    statistics = "cvm",
    B = 4,
    seed = 7,
    n_cores = 1
  )

  n <- length(x)
  distance_matrix <- abs(outer(x, x, FUN = "-"))
  rank_matrix <- t(vapply(seq_len(n), function(i) {
    as.integer(rank(distance_matrix[i, ], ties.method = "max"))
  }, integer(n)))
  empirical_profile <- rank_matrix / n
  theoretical_profile <- t(vapply(seq_len(n), function(i) {
    theoretical_distance_profile_normal(x[i], mu = 0, sigma = 1, t_values = distance_matrix[i, ])
  }, numeric(n)))
  process_matrix <- sqrt(n) * (empirical_profile - theoretical_profile)
  manual_cvm <- mean(process_matrix^2)

  expect_equal(result$observed$cvm$process_matrix, process_matrix, tolerance = 1e-12)
  expect_equal(result$observed$cvm$statistic, manual_cvm, tolerance = 1e-12)
})

test_that("bootstrap CvM uses the exact paper formula with P_n integration", {
  x <- c(-1, 0, 2)
  null <- list(type = "simple", theta = list(mu = 0, sigma = 1))

  result <- multiplier_bootstrap_normal(
    data = x,
    null = null,
    statistics = "cvm",
    B = 1,
    seed = 101,
    n_cores = 1
  )

  n <- length(x)
  multiplier_spec <- resolve_multiplier_spec(NULL)
  raw_draw <- generate_multiplier_matrix(B = 1, n = n, multiplier_spec = multiplier_spec, seed = 101)[1, ]
  normalized_weights <- normalize_multiplier_weights(raw_draw)

  distance_matrix <- abs(outer(x, x, FUN = "-"))
  rank_matrix <- t(vapply(seq_len(n), function(i) {
    as.integer(rank(distance_matrix[i, ], ties.method = "max"))
  }, integer(n)))
  empirical_profile <- rank_matrix / n
  order_list <- lapply(seq_len(n), function(i) {
    order(distance_matrix[i, ])
  })
  f_star <- compute_weighted_sample_profile_matrix(
    order_list = order_list,
    rank_matrix = rank_matrix,
    normalized_weights = normalized_weights
  )
  process_star <- sqrt(n) * (f_star - empirical_profile)
  manual_bootstrap_cvm <- mean(process_star^2)

  expect_equal(result$bootstrap$statistics$cvm[[1]], manual_bootstrap_cvm, tolerance = 1e-12)
})

test_that("memory diagnostics report vector and matrix shapes when enabled", {
  messages <- capture_messages(debug_memory_log(
    control = list(cvm_memory_debug = TRUE), label = "shape check",
    objects = list(vector = 1:3, matrix = matrix(1:4, 2))
  ))
  expect_match(paste(messages, collapse = "\n"), "vector: length=3", fixed = TRUE)
  expect_match(paste(messages, collapse = "\n"), "matrix: dim=2x2", fixed = TRUE)
})
