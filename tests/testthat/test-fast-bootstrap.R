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

test_that("streamed fast CvM prep matches the dense route and reduces retained memory", {
  set.seed(2316)
  x <- mvtnorm::rmvnorm(
    n = 64,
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

test_that("single-core fast multiplier run uses the lightweight streamed KS and CvM paths", {
  set.seed(2319)
  x <- mvtnorm::rmvnorm(
    n = 64,
    mean = c(0.10, -0.15, 0.25),
    sigma = matrix(c(
      1.00, 0.12, 0.04,
      0.12, 0.90, 0.07,
      0.04, 0.07, 0.80
    ), nrow = 3L, byrow = TRUE)
  )

  result <- multiplier_bootstrap_mvnormal(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 4,
    seed = 2320L,
    n_cores = 1,
    unknown_param = "both",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = FALSE
    ),
    control = list(
      derivative_mc_size = 400L,
      derivative_mc_seed = 2321L,
      fast_bootstrap_chunk_size = 4L,
      fast_multiplier_cvm_block_size = 12L
    ),
    bootstrap_method = "fast_multiplier"
  )

  expect_true(isTRUE(result$diagnostics$lightweight_ks_prep))
  expect_true(isTRUE(result$diagnostics$lightweight_cvm_prep))
  expect_identical(result$diagnostics$fast_ks_mode, "sample_points_unique_distances_streamed")
  expect_identical(result$diagnostics$fast_cvm_mode, "sample_points_unique_distances_sorted_rows")
  expect_true(result$inference$ks$p_value >= 0 && result$inference$ks$p_value <= 1)
  expect_true(result$inference$cvm$p_value >= 0 && result$inference$cvm$p_value <= 1)
})

test_that("shared sample caches and correction caching preserve fast KS and CvM values", {
  set.seed(2322)
  x <- normalize_vmf_data(rotasym::r_vMF(30, mu = c(0, 0, 1), kappa = 2.5))
  spec <- make_vmf_spec(distance_type = "geodesic", unknown_param = "xi")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  base_control <- list(
    derivative_method = "quadrature",
    derivative_mc_size = 250L,
    derivative_mc_seed = 2323L,
    fast_bootstrap_chunk_size = 2L,
    vmf_profile_method = "tabulated"
  )
  run_fast <- function(cache_corrections) {
    multiplier_bootstrap_gof(
      data = x,
      spec = spec,
      null = list(type = "composite"),
      statistics = c("ks", "cvm"),
      ks_grid = make_sample_unique_distance_ks_grid(),
      B = 6L,
      seed = 2324L,
      n_cores = 1L,
      observed_theta_hat = theta_hat,
      bootstrap_method = "fast_multiplier",
      keep = list(observed_process = FALSE, bootstrap_statistics = TRUE),
      control = c(base_control, list(fast_multiplier_cache_corrections = cache_corrections))
    )
  }

  uncached <- run_fast(FALSE)
  cached <- run_fast(TRUE)

  expect_true(cached$diagnostics$shared_sample_ks_cvm_cache)
  expect_true(cached$diagnostics$shared_sample_correction_cache)
  expect_gt(cached$diagnostics$sample_correction_cache_bytes, 0)
  expect_equal(uncached$inference$ks$observed, cached$inference$ks$observed, tolerance = 1e-12)
  expect_equal(uncached$inference$cvm$observed, cached$inference$cvm$observed, tolerance = 1e-12)
  expect_equal(uncached$bootstrap$statistics$ks, cached$bootstrap$statistics$ks, tolerance = 1e-12)
  expect_equal(uncached$bootstrap$statistics$cvm, cached$bootstrap$statistics$cvm, tolerance = 1e-12)
})

test_that("dense fast CvM H caching preserves bootstrap statistics", {
  set.seed(2325)
  x <- normalize_vmf_data(rotasym::r_vMF(28, mu = c(0, 0, 1), kappa = 2.5))
  spec <- make_vmf_spec(distance_type = "geodesic", unknown_param = "xi")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  base_control <- list(
    derivative_method = "quadrature",
    derivative_mc_size = 150L,
    derivative_mc_seed = 2326L,
    fast_bootstrap_chunk_size = 2L,
    vmf_profile_method = "tabulated"
  )
  run_fast <- function(cache_h) {
    multiplier_bootstrap_gof(
      data = x,
      spec = spec,
      null = list(type = "composite"),
      statistics = "cvm",
      B = 6L,
      seed = 2327L,
      n_cores = 1L,
      observed_theta_hat = theta_hat,
      bootstrap_method = "fast_multiplier",
      keep = list(observed_process = TRUE, bootstrap_statistics = TRUE),
      control = c(base_control, list(fast_multiplier_cache_cvm_h = cache_h))
    )
  }

  uncached <- run_fast(FALSE)
  cached <- run_fast(TRUE)
  expect_identical(cached$diagnostics$fast_cvm_mode, "dense_matrix")
  expect_equal(uncached$inference$cvm$observed, cached$inference$cvm$observed, tolerance = 1e-12)
  expect_equal(uncached$bootstrap$statistics$cvm, cached$bootstrap$statistics$cvm, tolerance = 1e-12)
})

test_that("lightweight fast preparation agrees with the reestimated observed statistics", {
  set.seed(2328)
  x <- normalize_vmf_data(rotasym::r_vMF(24, mu = c(0, 0, 1), kappa = 2.5))
  spec <- make_vmf_spec(distance_type = "geodesic", unknown_param = "xi")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  common_args <- list(
    data = x,
    spec = spec,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 4L,
    seed = 2329L,
    n_cores = 1L,
    observed_theta_hat = theta_hat,
    keep = list(observed_process = FALSE, bootstrap_statistics = TRUE),
    control = list(
      derivative_method = "quadrature",
      derivative_mc_size = 200L,
      derivative_mc_seed = 2330L,
      fast_bootstrap_chunk_size = 2L,
      vmf_profile_method = "legendre",
      vmf_profile_l_max = 160L,
      vmf_profile_legendre_tail_tol = 1e-13
    )
  )

  fast <- do.call(multiplier_bootstrap_gof, c(common_args, list(bootstrap_method = "fast_multiplier")))
  slow <- do.call(multiplier_bootstrap_gof, c(common_args, list(bootstrap_method = "reestimated")))

  expect_true(isTRUE(fast$diagnostics$lightweight_ks_prep))
  expect_true(isTRUE(fast$diagnostics$lightweight_cvm_prep))
  expect_false(isTRUE(slow$diagnostics$lightweight_ks_prep))
  expect_false(isTRUE(slow$diagnostics$lightweight_cvm_prep))
  expect_equal(fast$inference$ks$observed, slow$inference$ks$observed, tolerance = 1e-12)
  expect_equal(fast$inference$cvm$observed, slow$inference$cvm$observed, tolerance = 1e-12)
  expect_true(all(is.finite(fast$bootstrap$statistics$ks)))
  expect_true(all(is.finite(fast$bootstrap$statistics$cvm)))
  expect_true(all(is.finite(slow$bootstrap$statistics$ks)))
  expect_true(all(is.finite(slow$bootstrap$statistics$cvm)))
})

test_that("fast multiplier sample-KS bootstrap is invariant to omega blocking", {
  set.seed(2301)
  x <- normalize_vmf_data(rotasym::r_vMF(12, mu = c(0, 0, 1), kappa = 2.8))

  result_default <- multiplier_bootstrap_vmf(
    data = x,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 6,
    seed = 2302,
    n_cores = 1,
    distance_type = "geodesic",
    unknown_param = "xi",
    bootstrap_method = "fast_multiplier",
    control = list(
      derivative_method = "quadrature",
      derivative_mc_size = 1500L,
      derivative_mc_seed = 2303L
    )
  )
  result_blocked <- multiplier_bootstrap_vmf(
    data = x,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 6,
    seed = 2302,
    n_cores = 1,
    distance_type = "geodesic",
    unknown_param = "xi",
    bootstrap_method = "fast_multiplier",
    control = list(
      derivative_method = "quadrature",
      derivative_mc_size = 1500L,
      derivative_mc_seed = 2303L,
      fast_multiplier_ks_block_size = 2L
    )
  )

  expect_identical(result_default$diagnostics$effective_bootstrap_method, "fast_multiplier")
  expect_identical(result_blocked$diagnostics$effective_bootstrap_method, "fast_multiplier")
  expect_equal(
    result_blocked$bootstrap$statistics$ks,
    result_default$bootstrap$statistics$ks,
    tolerance = 1e-12
  )
  expect_equal(
    result_blocked$observed$ks$statistic,
    result_default$observed$ks$statistic,
    tolerance = 1e-12
  )
})

test_that("additional supported models run through the fast multiplier branch", {
  set.seed(204)

  x_hvmf <- rhvmf_h2_polar(12, mu = c(cosh(0.35), sinh(0.35), 0), kappa = 3)
  ks_grid_hvmf <- list(
    omega_grid = x_hvmf[1:3, , drop = FALSE],
    t_grid = c(0.3, 0.8)
  )
  result_hvmf <- multiplier_bootstrap_hvmf(
    data = x_hvmf,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = ks_grid_hvmf,
    B = 3,
    seed = 10,
    n_cores = 1,
    bootstrap_method = "fast_multiplier",
    control = list(derivative_method = "quadrature")
  )
  expect_identical(result_hvmf$diagnostics$effective_bootstrap_method, "fast_multiplier")
  expect_true(all(is.finite(result_hvmf$bootstrap$statistics$ks)))

  x_sc <- r_sph_small_circle(12, mu = c(0, 0, 1), kappa = 8, nu = 0.3)
  result_sc <- multiplier_bootstrap_small_circle(
    data = x_sc,
    null = list(type = "composite"),
    statistics = "ks",
    ks_grid = list(omega_grid = generate_canonical_lattice(4, dim = 3), t_grid = c(0.5, 1.0)),
    B = 3,
    seed = 12,
    n_cores = 1,
    distance_type = "geodesic",
    bootstrap_method = "fast_multiplier",
    control = list(derivative_mc_size = 600L, derivative_mc_seed = 13L)
  )
  expect_identical(result_sc$diagnostics$effective_bootstrap_method, "fast_multiplier")
  expect_true(all(is.finite(result_sc$bootstrap$statistics$ks)))
})

test_that("fast multiplier defaults to Vhat from the auxiliary score outer product", {
  x <- c(-1.4, -0.2, 0.1, 1.0, 1.8, 2.4)
  spec <- make_normal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  par0 <- c(theta_hat$mu, log(theta_hat$sigma))

  score_matrix_fn <- function(sample, par) {
    mu <- par[[1L]]
    sigma <- exp(par[[2L]])
    cbind(
      (sample - mu) / sigma^2,
      -1 + ((sample - mu)^2) / sigma^2
    )
  }

  sample_fn <- function(n_aux, par) {
    stats::rnorm(n_aux, mean = par[[1L]], sd = exp(par[[2L]]))
  }

  ks_grid <- list(omega_grid = seq(-1, 1, length.out = 2), t_grid = c(0.5, 1))
  ks_prep <- prepare_ks_observed_data(x, spec, theta_hat, ks_grid)
  prep <- prepare_fast_multiplier_score_model(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = NULL,
    control = list(derivative_mc_size = 2000L, derivative_mc_seed = 901L),
    par0 = par0,
    score_matrix_fn = score_matrix_fn,
    sample_fn = sample_fn
  )

  expect_identical(prep$vhat_method, "score_outer_product")
  expect_equal(prep$Vhat, crossprod(prep$Psi_aux) / nrow(prep$Psi_aux), tolerance = 1e-12)
  expect_equal(dim(prep$S_obs), c(length(x), 2))
  expect_equal(dim(prep$Psi_aux), c(2000, 2))
  expect_equal(dim(prep$Vhat), c(2, 2))
  expect_equal(dim(prep$D_ks), c(length(ks_grid$omega_grid) * length(ks_grid$t_grid), 2))
  expect_lt(prep$vhat_diagnostics$score_mean_aux_norm, 0.12)
  expect_gt(min(prep$vhat_diagnostics$Vhat_eigenvalues), 0)
})

test_that("numeric Jacobian Vhat is available only when requested", {
  x <- c(-1.4, -0.2, 0.1, 1.0, 1.8, 2.4)
  spec <- make_normal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  par0 <- c(theta_hat$mu, log(theta_hat$sigma))

  score_matrix_fn <- function(sample, par) {
    mu <- par[[1L]]
    sigma <- exp(par[[2L]])
    cbind(
      (sample - mu) / sigma^2,
      -1 + ((sample - mu)^2) / sigma^2
    )
  }

  sample_fn <- function(n_aux, par) {
    stats::rnorm(n_aux, mean = par[[1L]], sd = exp(par[[2L]]))
  }

  ks_grid <- list(omega_grid = seq(-1, 1, length.out = 2), t_grid = c(0.5, 1))
  ks_prep <- prepare_ks_observed_data(x, spec, theta_hat, ks_grid)
  prep <- prepare_fast_multiplier_score_model(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = NULL,
    control = list(
      derivative_mc_size = 1000L,
      derivative_mc_seed = 902L,
      fast_multiplier_vhat_method = "numeric_jacobian"
    ),
    par0 = par0,
    score_matrix_fn = score_matrix_fn,
    sample_fn = sample_fn
  )

  expected_vhat <- -fast_multiplier_numeric_jacobian(
    fun = function(par) colMeans(score_matrix_fn(x, par)),
    x0 = par0
  )
  expect_identical(prep$vhat_method, "numeric_jacobian")
  expect_equal(prep$Vhat, expected_vhat, tolerance = 1e-6)
})

test_that("an interior singular Vhat still errors instead of falling back", {
  x <- c(-1.4, -0.2, 0.1, 1.0, 1.8, 2.4)
  spec <- make_normal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  par0 <- c(theta_hat$mu, log(theta_hat$sigma))

  score_matrix_fn <- function(sample, par) {
    mu <- par[[1L]]
    sigma <- exp(par[[2L]])
    cbind(
      (sample - mu) / sigma^2,
      -1 + ((sample - mu)^2) / sigma^2
    )
  }

  sample_fn <- function(n_aux, par) {
    stats::rnorm(n_aux, mean = par[[1L]], sd = exp(par[[2L]]))
  }

  expect_error(
    prepare_fast_multiplier_score_model(
      spec = spec,
      data = x,
      theta_hat = theta_hat,
      ks_prep = NULL,
      cvm_prep = NULL,
      control = list(derivative_mc_size = 400L, derivative_mc_seed = 79L),
      par0 = par0,
      score_matrix_fn = score_matrix_fn,
      sample_fn = sample_fn,
      vhat_fn = function(data, par0, S_obs, aux_sample, Psi_aux) {
        matrix(c(1, 1, 1, 1), nrow = 2)
      }
    ),
    "singular or indefinite `Vhat`"
  )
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

test_that("memory diagnostics report vector and matrix shapes when enabled", {
  messages <- capture_messages(debug_memory_log(
    control = list(cvm_memory_debug = TRUE), label = "shape check",
    objects = list(vector = 1:3, matrix = matrix(1:4, 2))
  ))
  expect_match(paste(messages, collapse = "\n"), "vector: length=3", fixed = TRUE)
  expect_match(paste(messages, collapse = "\n"), "matrix: dim=2x2", fixed = TRUE)
})

test_that("dense fast CvM H cache estimate matches the stored blocks", {
  expect_identical(resolve_fast_cvm_h_cache(256L)$bytes, 8 * 256^3)   # 128 MiB exactly
  expect_true(resolve_fast_cvm_h_cache(256L)$enabled)
  expect_false(resolve_fast_cvm_h_cache(257L)$enabled)
  expect_true(resolve_fast_cvm_h_cache(257L, list(fast_multiplier_cache_cvm_h = TRUE))$enabled)
  set.seed(1L)
  n <- 10L
  H <- prepare_fast_cvm_H_blocks(
    S_obs = matrix(rnorm(2 * n), n), Vhat = diag(2),
    D_cvm = matrix(rnorm(2 * n * n), n * n),
    observed_distance_matrix = as.matrix(dist(rnorm(n))),
    control = list(fast_multiplier_cvm_block_size = 4L))   # the last block is partial
  expect_identical(8 * sum(lengths(H)), resolve_fast_cvm_h_cache(n)$bytes)
})
