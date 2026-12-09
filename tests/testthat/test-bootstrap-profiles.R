test_that("KS cached grid profiles match the naive computation", {
  distance_matrix <- matrix(c(
    0.10,
    0.40,
    0.70,
    0.20,
    0.50,
    0.90
  ), nrow = 3,
                            ncol = 2)
  t_grid <- c(0.25, 0.60)
  weights <- c(0.6, 0.9, 1.5)

  order_matrix <- t(vapply(seq_len(ncol(distance_matrix)), function(j) {
    as.integer(order(distance_matrix[, j]))
  }, integer(nrow(distance_matrix))))

  sorted_distance_matrix <- matrix(0, nrow = ncol(distance_matrix),
                                   ncol = nrow(distance_matrix))
  for (j in seq_len(ncol(distance_matrix))) {
    sorted_distance_matrix[j, ] <- distance_matrix[order_matrix[j, ], j]
  }

  threshold_index_matrix <- t(vapply(seq_len(ncol(distance_matrix)), function(j) {
    as.integer(findInterval(t_grid, sorted_distance_matrix[j, ]))
  }, integer(length(t_grid))))

  fast_empirical <- grid_empirical_profile(nrow(distance_matrix),
                                           threshold_index_matrix)
  slow_empirical <- vapply(t_grid, function(t_value) {
    colMeans(distance_matrix <= t_value)
  }, numeric(ncol(distance_matrix)))

  fast_weighted <- grid_weighted_profile(
    t_grid,
    weights,
    order_matrix = order_matrix,
    threshold_index_matrix = threshold_index_matrix
  )
  slow_weighted <- vapply(t_grid, function(t_value) {
    colSums((distance_matrix <= t_value) * weights) / nrow(distance_matrix)
  }, numeric(ncol(distance_matrix)))

  expect_equal(fast_empirical, slow_empirical, tolerance = 1e-12)
  expect_equal(
    fast_weighted,
    slow_weighted,
    tolerance = 1e-12
  )
})

test_that("fixed KS handles one radius or one observation with multiple centers", {
  run <- function(x, radii) {
    gof_test(x, h0 = "normal", theta = list(mu = 0, sigma = 1),
             statistics = "ks", ks_grid = list(omega_grid = c(0, 2),
                                               t_grid = radii),
             B = 2L, seed = 1L, keep = list(observed_profiles = TRUE))
  }

  one_radius <- run(c(-1, 0, 2), 1)
  expect_identical(one_radius$observed$ks$empirical_profile,
                   matrix(c(2, 1) / 3, 2L))
  expect_length(one_radius$bootstrap$statistics$ks, 2L)

  one_observation <- run(0, c(0.5, 1))
  expect_identical(one_observation$observed$ks$empirical_profile,
                   matrix(c(1, 0), 2L, 2L))
  expect_identical(one_observation$bootstrap$statistics$ks, c(0, 0))
})

test_that("KS defaults to the sample-based candidate set when no grid is supplied", {
  x <- c(-1.2, -0.5, 0.2, 0.9, 1.4, 2.1)
  null <- list(type = "simple", theta = list(mu = 0, sigma = 1))

  result_default <- gof_test(h0 = "normal", data = x, null = null,
                             statistics = "ks", ks_grid = NULL, B = 8,
                             seed = 42, n_cores = 1, bootstrap = "reestimated")

  expect_identical(result_default$grid$mode, "sample_points_unique_distances")
})

test_that("sample-based KS preparation uses the Proposition 3.4 candidate set", {
  x <- c(-1, 0, 2)
  spec <- make_normal_spec(unknown_param = "both")
  theta_hat <- list(mu = 0, sigma = 1)

  ks_prep <- prep_ks_obs(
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
  expect_equal(
    ks_prep$empirical_profile,
    rank_matrix / n,
    tolerance = 1e-12
  )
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

  prep_dense <- prep_ks_obs(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    ks_grid = make_sample_unique_distance_ks_grid(),
    control = list()
  )
  prep_light <- prep_ks_obs(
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

  ks_prep <- prep_ks_obs(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    ks_grid = make_sample_unique_distance_ks_grid(),
    control = control,
    light = TRUE
  )
  calls_after_ks <- profile_calls
  cvm_prep <- prep_cvm_obs_from_sample_ks(ks_prep)

  expect_equal(calls_after_ks, length(x))
  expect_equal(profile_calls, calls_after_ks)
  expect_equal(
    ks_prep$statistic,
    observed_stats_light(
      spec = spec,
      normalized_data = spec$normalize_data(x, control),
      sorted_distance_matrix = ks_prep$sorted_distance_matrix,
      theta = theta_hat,
      control = control
    )$ks,
    tolerance = 1e-12
  )
  expect_equal(
    cvm_prep$statistic,
    observed_stats_light(
      spec = spec,
      normalized_data = spec$normalize_data(x, control),
      sorted_distance_matrix = ks_prep$sorted_distance_matrix,
      theta = theta_hat,
      control = control
    )$cvm,
    tolerance = 1e-12
  )
})

test_that("generic CvM lightweight prep reduces retained memory", {
  set.seed(2315)
  x <- mvtnorm::rmvnorm(
    n = 64,
    mean = c(0.10, -0.15, 0.25),
    sigma = matrix(c(
      1.00,
      0.12,
      0.04,
      0.12,
      0.90,
      0.07,
      0.04,
      0.07,
      0.80
    ),
                   nrow = 3L, byrow = TRUE)
  )
  spec <- make_mvnormal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )

  prep_dense <- prep_cvm_obs(
    data = x,
    spec = spec,
    theta_hat = theta_hat,
    control = list()
  )
  prep_light <- prep_cvm_obs(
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

test_that("weighted sample profiles respect each center's distance order", {
  result <- weighted_sample_profile_rows(rbind(1:3, 3:1), rbind(1:3, 3:1),
                                         c(0.5, 1, 1.5))
  expect_equal(result, rbind(c(1, 3, 6), c(6, 5, 3)) / 6)
})

test_that("sorted weighted profiles assign one value to each tied distance", {
  tied <- build_sorted_tie_end_matrix(rbind(c(0, 1, 1), c(0, 0, 2)))
  result <- 3 * weighted_sample_profile_rows(rbind(1:3, 3:1), tied,
                                             c(-2, 0.5, 1.5))
  expect_equal(result, rbind(c(-2, 0, 0), c(2, 2, 0)))
})
