make_test_mvnormal_ks_grid <- function(mu, Sigma) {
  theta <- normalize_mvnormal_theta(list(mu = mu, Sigma = Sigma))
  eig <- eigen(theta$Sigma, symmetric = TRUE)
  omega_grid <- rbind(
    theta$mu,
    theta$mu + sqrt(eig$values[[1L]]) * eig$vectors[, 1L],
    theta$mu - sqrt(eig$values[[1L]]) * eig$vectors[, 1L],
    theta$mu + sqrt(eig$values[[2L]]) * eig$vectors[, 2L]
  )

  list(
    omega_grid = omega_grid,
    t_grid = seq(0, 6, length.out = 6L)
  )
}

test_that("mvnormal weighted fit agrees with replicated-data fit", {
  set.seed(1201)
  x <- mvtnorm::rmvnorm(
    n = 10,
    mean = c(0.5, -0.25, 0.75),
    sigma = matrix(c(
      1.2,
      0.2,
      0.1,
      0.2,
      0.8,
      0.15,
      0.1,
      0.15,
      0.6
    ), nrow = 3L,
                   byrow = TRUE)
  )
  weights <- c(1, 2, 1, 3, 2, 1, 2, 1, 2, 1)

  fit_weighted <- fit_mvnormal_theta(
    data = x,
    weights = weights,
    null = list(type = "composite"),
    unknown_param = "both"
  )
  x_replicated <- x[rep(seq_len(nrow(x)), times = weights), , drop = FALSE]
  fit_replicated <- fit_mvnormal_theta(
    data = x_replicated,
    null = list(type = "composite"),
    unknown_param = "both"
  )

  expect_equal(fit_weighted$mu, fit_replicated$mu, tolerance = 1e-12)
  expect_equal(
    fit_weighted$Sigma,
    fit_replicated$Sigma,
    tolerance = 1e-12
  )
})

test_that("mvnormal bootstrap supports simple and composite nulls", {
  set.seed(1202)
  mu <- c(0.2, -0.4, 0.6)
  Sigma <- matrix(c(
    1.0,
    0.25,
    0.10,
    0.25,
    0.8,
    0.20,
    0.10,
    0.20,
    0.7
  ),
                  nrow = 3L, byrow = TRUE)
  x <- mvtnorm::rmvnorm(18, mean = mu, sigma = Sigma)
  ks_grid <- make_test_mvnormal_ks_grid(mu, Sigma)

  simple_null <- list(type = "simple", theta = list(mu = mu, Sigma = Sigma))
  result_1 <- gof_test(h0 = "mvnormal", data = x, null = simple_null,
                       statistics = c("ks", "cvm"), ks_grid = ks_grid, B = 8,
                       seed = 42, n_cores = 1, bootstrap = "reestimated")
  result_2 <- gof_test(h0 = "mvnormal", data = x, null = simple_null,
                       statistics = c("ks", "cvm"), ks_grid = ks_grid, B = 8,
                       seed = 42, n_cores = 1, bootstrap = "reestimated")

  expect_equal(
    result_1$bootstrap$statistics$ks,
    result_2$bootstrap$statistics$ks,
    tolerance = 1e-12
  )
  expect_equal(result_1$bootstrap$statistics$cvm,
               result_2$bootstrap$statistics$cvm, tolerance = 1e-12)
  expect_true(result_1$inference$ks$p_value >= 0 &&
              result_1$inference$ks$p_value <= 1)
  expect_true(result_1$inference$cvm$p_value >= 0 &&
              result_1$inference$cvm$p_value <= 1)

  composite_result <- gof_test(x, "mvnormal", statistics = c("ks", "cvm"),
                               ks_grid = ks_grid, B = 6, seed = 84,
                               bootstrap = "reestimated")

  expect_true(composite_result$inference$ks$p_value >= 0 &&
              composite_result$inference$ks$p_value <= 1)
  expect_true(composite_result$inference$cvm$p_value >= 0 &&
              composite_result$inference$cvm$p_value <= 1)
  expect_equal(length(composite_result$observed$theta_hat$mu), 3L)
  expect_equal(dim(composite_result$observed$theta_hat$Sigma), c(3L, 3L))
})

test_that("mvnormal fast preparation uses Gaussian MLE influence correction", {
  set.seed(1203)
  x <- mvtnorm::rmvnorm(
    n = 14,
    mean = c(0.3, -0.2, 0.1),
    sigma = matrix(c(
      1.1,
      0.20,
      0.05,
      0.20,
      0.9,
      0.10,
      0.05,
      0.10,
      0.7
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
  ks_grid <- make_test_mvnormal_ks_grid(theta_hat$mu, theta_hat$Sigma)
  ks_prep <- prep_ks_obs(
    x,
    spec,
    theta_hat,
    ks_grid
  )
  cvm_prep <- prep_cvm_obs(x, spec, theta_hat, light = TRUE)
  prep <- spec$fast_multiplier_prepare(
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = list(
      derivative_mc_size = 600L,
      derivative_mc_seed = 1204L
    )
  )

  d <- length(theta_hat$mu)
  p_sigma <- d * (d + 1L) / 2L
  centered_obs <- sweep(normalize_mvnormal_data(x), 2L, theta_hat$mu, FUN = "-")
  expected_if <- cbind(
    centered_obs,
    t(vapply(seq_len(nrow(centered_obs)), function(i) {
      rr <- centered_obs[i, , drop = FALSE]
      vech(crossprod(rr) - theta_hat$Sigma)
    }, numeric(p_sigma)))
  )

  expect_identical(prep$vhat_method,
                   "fitted_gaussian_influence_reparameterization")
  expect_equal(dim(prep$S_obs), c(nrow(x), d + p_sigma))
  expect_equal(dim(prep$Psi_aux), c(600, d + p_sigma))
  expect_equal(dim(prep$Vhat), c(d + p_sigma, d + p_sigma))
  expect_equal(
    dim(prep$D_ks),
    c(nrow(ks_grid$omega_grid) * length(ks_grid$t_grid), d + p_sigma))
  expect_equal(dim(prep$D_cvm$aux_order_matrix), c(nrow(x), 600L))
  expect_equal(prep$S_obs, expected_if, tolerance = 1e-12)
  expect_equal(prep$Vhat, diag(d + p_sigma), tolerance = 1e-12)
  expect_lt(prep$vhat_diagnostics$score_mean_aux_norm, 0.35)
})

test_that("mvnormal fast multiplier supports the sample-based KS grid", {
  op <- options(gofmetric.chunk_size = 2L)
  on.exit(options(op), add = TRUE)
  kernel <- fast_sample_ks_cvm_stats_cpp
  cache_used <- logical()
  local_mocked_bindings(
    fast_sample_ks_cvm_stats_cpp = function(centered_weight_block, stream_prep,
                                           ...) {
      cache_used <<- c(cache_used, length(stream_prep$correction_cache$values) > 0L)
      kernel(centered_weight_block, stream_prep, ...)
    },
    .package = "gofmetric"
  )

  set.seed(1205)
  x <- mvtnorm::rmvnorm(
    n = 12,
    mean = c(0.15, -0.1, 0.25),
    sigma = matrix(c(
      1.0,
      0.15,
      0.05,
      0.15,
      0.85,
      0.10,
      0.05,
      0.10,
      0.75
    ),
                   nrow = 3L, byrow = TRUE)
  )

  result <- gof_test(x, "mvnormal", B = 4, seed = 1206,
                     keep = list(bootstrap_statistics = TRUE),
                     control = list(derivative_mc_size = 250L,
                                    derivative_mc_seed = 1207L))

  expect_true(result$inference$ks$p_value >= 0 &&
              result$inference$ks$p_value <= 1)
  expect_true(result$inference$cvm$p_value >= 0 &&
              result$inference$cvm$p_value <= 1)
  expect_equal(length(result$bootstrap$statistics$ks), 4L)
  expect_equal(length(result$bootstrap$statistics$cvm), 4L)
  expect_identical(result$bootstrap$used, "fast")
  expect_identical(cache_used, c(TRUE, TRUE))
})
test_that("mvnormal fast bootstrap is unchanged by correction caching and workers", {
  op <- options(gofmetric.chunk_size = 4L)
  on.exit(options(op), add = TRUE)
  for (d in c(2L, 10L)) {
    set.seed(1300L + d)
    x <- mvtnorm::rmvnorm(n = 18L, mean = rep(0, d), sigma = diag(d))
    run <- function(cache, n_cores = 1L) {
      gof_test(x, "mvnormal", B = 11L, seed = 1400L + d, n_cores = n_cores,
               keep = list(bootstrap_statistics = TRUE),
               control = list(derivative_mc_size = 120L,
                              derivative_mc_seed = 1500L + d,
                              fast_multiplier_cache_corrections = cache))
    }
    cached <- run(TRUE)
    uncached <- run(FALSE)
    expect_identical(uncached$bootstrap$statistics, cached$bootstrap$statistics)
    expect_identical(uncached$inference, cached$inference)
    if (d == 2L) {
      parallel <- run(TRUE, n_cores = 2L)
      expect_identical(parallel$bootstrap$statistics,
                       cached$bootstrap$statistics)
      expect_identical(parallel$inference, cached$inference)
    }
  }
})
test_that("mvnormal correction cache cutoff is explicit", {
  at_cutoff <- resolve_fast_sample_correction_cache(
    n_centers = 500L,
    n_thresholds = 500L,
    n_parameters = 3L
  )
  above_cutoff <- resolve_fast_sample_correction_cache(
    n_centers = 501L,
    n_thresholds = 501L,
    n_parameters = 3L
  )
  forced <- resolve_fast_sample_correction_cache(
    n_centers = 501L,
    n_thresholds = 501L,
    n_parameters = 3L,
    control = list(fast_multiplier_cache_corrections = TRUE)
  )

  expect_true(at_cutoff$enabled)
  expect_false(above_cutoff$enabled)
  expect_true(forced$enabled)
  expect_identical(at_cutoff$n_max, 500L)
})

test_that("Gaussian statistics and p-values are invariant to the data scale", {
  set.seed(3)
  x <- matrix(rnorm(150L), 50L) %*% matrix(c(1, .3, .2, 0, 1, .4, 0, 0, 1), 3L)
  for (h0 in c("mvnormal", "normal_sigma_Id")) {
    run <- function(scale) gof_test(scale * x, h0, B = 19L, seed = 1L)$inference
    reference <- run(1)
    for (scale in c(1e-6, 1e6)) {
      scaled <- run(scale)
      for (name in c("ks", "cvm")) {
        expect_equal(scaled[[name]]$observed, reference[[name]]$observed,
                     tolerance = 1e-8)
        expect_identical(scaled[[name]]$p_value, reference[[name]]$p_value)
      }
    }
  }
})

test_that("a composite null with a fixed singular Sigma stops clearly", {
  set.seed(4)
  x <- matrix(rnorm(60L), 20L)
  null <- list(type = "composite", fixed = list(Sigma = diag(c(1, 1, 0))))
  for (bootstrap in c("fast", "reestimated")) {
    expect_error(gof_test(x, "mvnormal", null = null, B = 2L, bootstrap = bootstrap),
                 "must be positive definite in a composite null")
  }
})
