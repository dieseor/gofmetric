compare_reestimated_sample_fusion <- function(runner, x, extra = list(),
                                               null = list(type = "composite")) {
  common <- c(list(
    data = x,
    null = null,
    statistics = c("ks", "cvm"),
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 9L,
    alpha = 0.05,
    n_cores = 1L,
    seed = 20260837L,
    bootstrap_method = "reestimated",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = FALSE
    ),
    distance_profile_backend = "r"
  ), extra)
  legacy <- do.call(runner, c(common, list(
    control = list(reestimated_fuse_ks_cvm = FALSE)
  )))
  fused <- do.call(runner, c(common, list(
    control = list(reestimated_fuse_ks_cvm = TRUE)
  )))

  expect_false(legacy$diagnostics$reestimated_fuse_ks_cvm_effective)
  expect_true(fused$diagnostics$reestimated_fuse_ks_cvm_effective)
  expect_true(fused$diagnostics$shared_sample_ks_cvm_cache)
  expect_equal(legacy$observed, fused$observed, tolerance = 1e-13)
  expect_equal(legacy$bootstrap$statistics, fused$bootstrap$statistics, tolerance = 1e-13)
  expect_equal(legacy$inference, fused$inference, tolerance = 1e-13)
}

test_that("normal multiplier bootstrap is reproducible and returns valid structure", {
  x <- c(-1.2, -0.5, 0.2, 0.9, 1.4, 2.1)
  ks_grid <- list(
    omega_grid = seq(-2, 2, length.out = 4),
    t_grid = c(0.25, 0.75, 1.5)
  )
  null <- list(type = "simple", theta = list(mu = 0, sigma = 1))

  result_1 <- multiplier_bootstrap_normal(
    data = x,
    null = null,
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 8,
    seed = 42,
    n_cores = 1
  )

  result_2 <- multiplier_bootstrap_normal(
    data = x,
    null = null,
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 8,
    seed = 42,
    n_cores = 1
  )

  expect_equal(result_1$bootstrap$statistics$ks, result_2$bootstrap$statistics$ks, tolerance = 1e-12)
  expect_equal(result_1$bootstrap$statistics$cvm, result_2$bootstrap$statistics$cvm, tolerance = 1e-12)
  expect_true(is.list(result_1$observed))
  expect_true(is.list(result_1$inference))
  expect_true(result_1$inference$ks$p_value >= 0 && result_1$inference$ks$p_value <= 1)
  expect_true(result_1$inference$cvm$p_value >= 0 && result_1$inference$cvm$p_value <= 1)
  expect_true(is.finite(result_1$inference$ks$critical_value))
  expect_true(is.finite(result_1$inference$cvm$critical_value))
})

test_that("uniform_beta_mixture fallback reestimated path is stable across n_cores", {
  x <- r_sph_uniform_beta_mixture(
    n = 12,
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 12,
    beta = 0.8
  )
  spec <- make_uniform_beta_mixture_spec(distance_type = "geodesic")
  theta_hat <- list(
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 12,
    beta = 0.8
  )
  ks_grid <- list(
    omega_grid = generate_canonical_lattice(4L, dim = 3),
    t_grid = c(0.4, 0.8)
  )

  result_1 <- multiplier_bootstrap_gof(
    data = x,
    spec = spec,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = ks_grid,
    B = 6L,
    seed = 1L,
    n_cores = 1L,
    bootstrap_method = "fast_multiplier",
    control = list(uniform_beta_mixture_fast_shape_regular_eps = 0),
    observed_theta_hat = theta_hat
  )

  result_2 <- multiplier_bootstrap_gof(
    data = x,
    spec = spec,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = ks_grid,
    B = 6L,
    seed = 1L,
    n_cores = 2L,
    bootstrap_method = "fast_multiplier",
    control = list(uniform_beta_mixture_fast_shape_regular_eps = 0),
    observed_theta_hat = theta_hat
  )

  expect_identical(result_1$diagnostics$effective_bootstrap_method, "reestimated")
  expect_identical(result_2$diagnostics$effective_bootstrap_method, "reestimated")
  expect_identical(result_1$diagnostics$fallback_reason, "uniform_beta_mixture_shape_nonregular")
  expect_identical(result_2$diagnostics$fallback_reason, "uniform_beta_mixture_shape_nonregular")
  expect_equal(result_1$observed$ks$statistic, result_2$observed$ks$statistic, tolerance = 1e-12)
  expect_equal(result_1$inference$ks$p_value, result_2$inference$ks$p_value, tolerance = 1e-12)
})

test_that("fallback from fast multiplier rebuilds lightweight precomputations before reestimated bootstrap", {
  x <- r_sph_uniform_beta_mixture(
    n = 12,
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 12,
    beta = 0.8
  )
  spec <- make_uniform_beta_mixture_spec(distance_type = "geodesic")
  theta_hat <- list(
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 12,
    beta = 0.8
  )

  result_1 <- multiplier_bootstrap_gof(
    data = x,
    spec = spec,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = NULL,
    B = 4L,
    seed = 11L,
    n_cores = 1L,
    bootstrap_method = "fast_multiplier",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = FALSE
    ),
    control = list(uniform_beta_mixture_fast_shape_regular_eps = 0),
    observed_theta_hat = theta_hat
  )

  result_2 <- multiplier_bootstrap_gof(
    data = x,
    spec = spec,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = NULL,
    B = 4L,
    seed = 11L,
    n_cores = 2L,
    bootstrap_method = "fast_multiplier",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = FALSE
    ),
    control = list(uniform_beta_mixture_fast_shape_regular_eps = 0),
    observed_theta_hat = theta_hat
  )

  expect_identical(result_1$diagnostics$effective_bootstrap_method, "reestimated")
  expect_identical(result_2$diagnostics$effective_bootstrap_method, "reestimated")
  expect_identical(result_1$diagnostics$fallback_reason, "uniform_beta_mixture_shape_nonregular")
  expect_identical(result_2$diagnostics$fallback_reason, "uniform_beta_mixture_shape_nonregular")
  expect_length(result_1$bootstrap$statistics$ks, 4L)
  expect_length(result_1$bootstrap$statistics$cvm, 4L)
  expect_length(result_2$bootstrap$statistics$ks, 4L)
  expect_length(result_2$bootstrap$statistics$cvm, 4L)
  expect_true(all(is.finite(result_1$bootstrap$statistics$ks)))
  expect_true(all(is.finite(result_1$bootstrap$statistics$cvm)))
  expect_true(all(is.finite(result_2$bootstrap$statistics$ks)))
  expect_true(all(is.finite(result_2$bootstrap$statistics$cvm)))
  expect_equal(result_1$inference$ks$p_value, result_2$inference$ks$p_value, tolerance = 1e-12)
  expect_equal(result_1$inference$cvm$p_value, result_2$inference$cvm$p_value, tolerance = 1e-12)
})

test_that("fast bootstrap chunking preserves fast multiplier results", {
  x <- rotasym::r_vMF(12, mu = c(1, 0, 0), kappa = 2)
  ks_grid <- make_sample_unique_distance_ks_grid()

  result_full <- multiplier_bootstrap_vmf(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 12,
    seed = 81,
    n_cores = 1,
    bootstrap_method = "fast_multiplier",
    keep = list(observed_process = FALSE),
    control = list(
      derivative_method = "quadrature",
      derivative_mc_size = 700L,
      derivative_mc_seed = 82L
    )
  )

  result_chunked <- multiplier_bootstrap_vmf(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 12,
    seed = 81,
    n_cores = 1,
    bootstrap_method = "fast_multiplier",
    keep = list(observed_process = FALSE),
    control = list(
      derivative_method = "quadrature",
      derivative_mc_size = 700L,
      derivative_mc_seed = 82L,
      fast_bootstrap_chunk_size = 5L
    )
  )

  expect_equal(result_full$bootstrap$statistics$ks, result_chunked$bootstrap$statistics$ks, tolerance = 1e-12)
  expect_equal(result_full$bootstrap$statistics$cvm, result_chunked$bootstrap$statistics$cvm, tolerance = 1e-12)
  expect_equal(result_full$inference$ks$p_value, result_chunked$inference$ks$p_value, tolerance = 1e-12)
  expect_equal(result_full$inference$cvm$p_value, result_chunked$inference$cvm$p_value, tolerance = 1e-12)
})

test_that("chunked parallel bootstrap returns finite inference with progress", {
  skip_on_os("windows")
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  fit <- suppressMessages(gof_test(
    x, "normal", theta = list(mu = 0, sigma = 1),
    bootstrap = "reestimated", statistics = "ks", B = 4,
    n_cores = 2, seed = 23,
    control = list(progress_bar = TRUE, reestimated_bootstrap_chunk_size = 1L)
  ))
  expect_true(is.finite(fit$inference$ks$p_value))
  expect_identical(fit$bootstrap$used, "reestimated")
})

test_that("fast bootstrap reports progress for chunked multipliers", {
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  fit <- suppressMessages(gof_test(
    x, "normal", bootstrap = "fast", statistics = "ks", B = 2,
    seed = 24,
    control = list(progress_bar = TRUE, fast_bootstrap_chunk_size = 1L)
  ))
  expect_true(is.finite(fit$inference$ks$p_value))
  expect_identical(fit$bootstrap$used, "fast")
})

test_that("fused reestimated sample KS--CvM is identical for restricted single-spiked Normal", {
  set.seed(20260838L)
  x <- rrestricted_spiked_normal(32L, c(1 / sqrt(2), 1 / sqrt(2)), lambda = 2)
  compare_reestimated_sample_fusion(multiplier_bootstrap_restricted_spiked_normal, x)
})

test_that("fused reestimated sample KS--CvM also preserves the simple-null statistic", {
  set.seed(20260841L)
  x <- rnorm(28L, mean = 0.15, sd = 1.2)
  compare_reestimated_sample_fusion(
    multiplier_bootstrap_normal,
    x,
    extra = list(unknown_param = "both"),
    null = list(type = "simple", theta = list(mu = 0.15, sigma = 1.2))
  )
})

test_that("fixed KS grids retain the legacy reestimated route", {
  set.seed(20260842L)
  x <- rnorm(24L)
  fit <- multiplier_bootstrap_normal(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = list(omega_grid = seq(-1, 1, length.out = 3L), t_grid = seq(0, 2, length.out = 4L)),
    B = 5L,
    seed = 20260843L,
    unknown_param = "both",
    bootstrap_method = "reestimated",
    keep = list(observed_process = FALSE, bootstrap_statistics = FALSE),
    control = list(reestimated_fuse_ks_cvm = TRUE)
  )
  expect_false(fit$diagnostics$reestimated_fuse_ks_cvm_effective)
})

test_that("fused reestimated sample KS--CvM is identical for Normal-sigma-Id", {
  set.seed(20260839L)
  x <- rnormal_sigma_Id(32L, c(0.2, -0.1), sigma = 1.15)
  compare_reestimated_sample_fusion(multiplier_bootstrap_normal_sigma_Id, x)
})

test_that("fused reestimated sample KS--CvM is identical for the general multivariate Normal", {
  set.seed(20260840L)
  x <- mvtnorm::rmvnorm(30L, mean = c(0.15, -0.25), sigma = matrix(c(1.1, 0.2, 0.2, 0.8), 2L))
  compare_reestimated_sample_fusion(
    multiplier_bootstrap_mvnormal,
    x,
    extra = list(unknown_param = "both")
  )
})
