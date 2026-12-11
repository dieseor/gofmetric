test_that("sample-based KS preparation uses the Proposition 3.4 candidate set", {
  x <- c(-1, 0, 2)
  spec <- make_normal_spec(unknown_param = "both")
  theta_hat <- list(mu = 0, sigma = 1)

  ks_prep <- prep_sample_obs(
    data = x,
    centers = build_sample_omega_grid(spec, x),
    spec = spec,
    theta_hat = theta_hat,
    control = list(),
    light = FALSE,
    keep_profiles = FALSE,
    n_cores = 1L
  )

  n <- length(x)
  distance_matrix <- abs(outer(x, x, FUN = "-"))
  rank_matrix <- t(vapply(seq_len(n), function(i) {
    as.integer(rank(distance_matrix[i, ], ties.method = "max"))
  }, integer(n)))

  expect_equal(dim(ks_prep$distance_matrix), c(n, n))
  expect_equal(dim(ks_prep$empirical_profile), c(n, n))
  expect_equal(
    ks_prep$empirical_profile,
    rank_matrix / n,
    tolerance = 1e-12
  )
})

test_that("sample-based KS lightweight and dense preparations give the same statistic", {
  set.seed(2311)
  x <- stats::rnorm(220, mean = 0.2, sd = 1.1)
  spec <- make_normal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )

  run <- function(light) {
    prep_sample_obs(
      data = x,
      centers = build_sample_omega_grid(spec, x),
      spec = spec,
      theta_hat = theta_hat,
      control = list(),
      light = light,
      keep_profiles = FALSE,
      n_cores = 1L
    )
  }

  expect_equal(run(TRUE)$ks, run(FALSE)$ks, tolerance = 1e-12)
})

test_that("lightweight sample KS and CvM agree with the dense preparation", {
  set.seed(23115)
  x <- stats::rnorm(36, mean = 0.3, sd = 1.2)
  spec <- make_normal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  control <- list()
  run <- function(light) {
    prep_sample_obs(
      data = spec$normalize_data(x, control),
      centers = build_sample_omega_grid(spec, x),
      spec = spec,
      theta_hat = theta_hat,
      control = control,
      light = light,
      keep_profiles = FALSE,
      n_cores = 1L
    )
  }
  light <- run(TRUE)
  dense <- run(FALSE)

  expect_equal(light$ks, dense$ks, tolerance = 1e-12)
  expect_equal(light$cvm, dense$cvm, tolerance = 1e-12)
})

test_that("generic CvM lightweight and dense preparations give the same statistic", {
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

  # CvM alone uses the data object as centers
  run <- function(light) {
    prep_sample_obs(
      data = x,
      centers = x,
      spec = spec,
      theta_hat = theta_hat,
      control = list(),
      light = light,
      keep_profiles = FALSE,
      n_cores = 1L
    )
  }

  expect_equal(run(TRUE)$cvm, run(FALSE)$cvm, tolerance = 1e-12)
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
