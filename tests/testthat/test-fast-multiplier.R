make_cpp_kernel_stream_prep <- function(B, n, p, n_centers, seed,
                                        extreme_weights = FALSE) {
  set.seed(seed)
  centered_weights <- matrix(stats::rexp(B * n) - 1, nrow = B, ncol = n)
  if (extreme_weights) {
    centered_weights[1L, ] <- seq(-1e8, 1e8, length.out = n)
    centered_weights[2L, ] <- rep(c(1e-8, -1e-8), length.out = n)
  }
  S_obs <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
  order <- t(replicate(n_centers, sample.int(n)))
  tie_end <- matrix(0L, nrow = n_centers, ncol = n)
  tie_groups <- c(rep.int(3L, n %/% 3L), n %% 3L)
  tie_groups <- tie_groups[tie_groups > 0L]
  tie_end_row <- rep.int(cumsum(tie_groups), tie_groups)
  for (center in seq_len(n_centers)) {
    tie_end[center, ] <- tie_end_row
  }
  list(
    centered_weights = centered_weights,
    extreme_weights = extreme_weights,
    stream_prep = list(
      S_obs = S_obs,
      obs_order_matrix = order,
      tie_end_matrix = tie_end,
      correction_cache = list(
        values = matrix(
          stats::rnorm(n_centers * n * p),
          nrow = n_centers * n,
          ncol = p
        )
      ),
      n = n
    )
  )
}

test_that("continuous A(u)/u extension is accurate at and near zero", {
  for (q in c(2L, 3L, 9L, 10L)) {
    u <- c(0, 1e-10, 1e-6, 1e-3, 1e-2)
    values <- profile_derivative_bessel_ratio_over_argument(u, q)
    expect_equal(values[[1L]], 1 / q, tolerance = 0)
    expect_lt(abs(values[[2L]] - 1 / q), 1e-14)
    direct <- besselI(1e-2, q / 2, expon.scaled = TRUE) /
      besselI(1e-2, q / 2 - 1, expon.scaled = TRUE) / 1e-2
    expect_equal(values[[5L]], direct, tolerance = 1e-12)
    expect_lt(max(abs(diff(values[1:4]))), 1e-7)
  }
})

test_that("the cache-friendly C++ kernel is the explicit default", {
  expect_identical(normalize_fast_multiplier_cpp_kernel(), "contiguous_double")
  expect_identical(
    normalize_fast_multiplier_cpp_kernel("contiguous_double"),
    "contiguous_double"
  )
  expect_error(
    normalize_fast_multiplier_cpp_kernel("structured"),
    "fast_multiplier_cpp_kernel"
  )
})

test_that("contiguous-double C++ kernel matches legacy with ties and extremes", {
  ensure_distance_profile_cpp_loaded()
  cases <- list(
    make_cpp_kernel_stream_prep(
      B = 13L, n = 17L, p = 4L, n_centers = 17L,
      seed = 20260811L, extreme_weights = FALSE
    ),
    make_cpp_kernel_stream_prep(
      B = 13L, n = 17L, p = 4L, n_centers = 17L,
      seed = 20260812L, extreme_weights = TRUE
    )
  )

  for (case in cases) {
    for (requested in list(c(TRUE, TRUE), c(TRUE, FALSE), c(FALSE, TRUE))) {
      legacy <- compute_fast_sample_ks_cvm_stats_cpp(
        centered_weight_block = case$centered_weights,
        stream_prep = case$stream_prep,
        scale_factor = 1.25,
        compute_ks = requested[[1L]],
        compute_cvm = requested[[2L]],
        cpp_kernel = "legacy"
      )
      candidate <- compute_fast_sample_ks_cvm_stats_cpp(
        centered_weight_block = case$centered_weights,
        stream_prep = case$stream_prep,
        scale_factor = 1.25,
        compute_ks = requested[[1L]],
        compute_cvm = requested[[2L]],
        cpp_kernel = "contiguous_double"
      )
      if (requested[[1L]]) {
        ks_difference <- max(abs(legacy$ks - candidate$ks))
        expect_lte(ks_difference, 1e-9)
        expect_lte(
          ks_difference / max(1, max(abs(legacy$ks))),
          1e-12
        )
      } else {
        expect_null(legacy$ks)
        expect_null(candidate$ks)
      }
      if (requested[[2L]]) {
        cvm_difference <- max(abs(legacy$cvm - candidate$cvm))
        expect_lte(
          cvm_difference / max(1, max(abs(legacy$cvm))),
          1e-12
        )
        if (!isTRUE(case$extreme_weights)) {
          expect_lte(cvm_difference, 1e-9)
        }
      } else {
        expect_null(legacy$cvm)
        expect_null(candidate$cvm)
      }
    }
  }
})

test_that("production C++ kernel preserves paired vMF and HvMF bootstraps", {
  compare_runs <- function(run) {
    legacy <- run("legacy")
    candidate <- run("contiguous_double")
    expect_identical(
      legacy$diagnostics$fast_multiplier_cpp_kernel_effective,
      "legacy"
    )
    expect_identical(
      candidate$diagnostics$fast_multiplier_cpp_kernel_effective,
      "contiguous_double"
    )
    expect_equal(
      candidate$bootstrap$statistics$ks,
      legacy$bootstrap$statistics$ks,
      tolerance = 1e-12
    )
    expect_equal(
      candidate$bootstrap$statistics$cvm,
      legacy$bootstrap$statistics$cvm,
      tolerance = 1e-12
    )
    expect_equal(candidate$inference$ks, legacy$inference$ks, tolerance = 1e-12)
    expect_equal(candidate$inference$cvm, legacy$inference$cvm, tolerance = 1e-12)
  }

  set.seed(20260813L)
  vmf_data <- normalize_vmf_data(
    rotasym::r_vMF(14L, mu = c(1, 0, 0), kappa = 4)
  )
  compare_runs(function(kernel) {
    multiplier_bootstrap_vmf(
      data = vmf_data,
      null = list(type = "composite"),
      statistics = c("ks", "cvm"),
      ks_grid = make_sample_unique_distance_ks_grid(),
      B = 13L,
      seed = 20260814L,
      n_cores = 1L,
      distance_type = "geodesic",
      unknown_param = "xi",
      bootstrap_method = "fast_multiplier",
      keep = list(
        observed_process = FALSE,
        bootstrap_statistics = TRUE,
        bootstrap_thetas = FALSE
      ),
      control = list(
        derivative_method = "quadrature",
        fast_multiplier_backend = "cpp",
        fast_bootstrap_chunk_size = 13L,
        fast_multiplier_cpp_kernel = kernel
      )
    )
  })

  set.seed(20260815L)
  hvmf_data <- rhvmf_h2_polar(
    14L, mu = c(cosh(0.25), sinh(0.25), 0), kappa = 4
  )
  compare_runs(function(kernel) {
    multiplier_bootstrap_hvmf(
      data = hvmf_data,
      null = list(type = "composite"),
      statistics = c("ks", "cvm"),
      ks_grid = make_sample_unique_distance_ks_grid(),
      B = 13L,
      seed = 20260816L,
      n_cores = 1L,
      unknown_param = "both",
      bootstrap_method = "fast_multiplier",
      fast_multiplier_backend = "cpp",
      keep = list(
        observed_process = FALSE,
        bootstrap_statistics = TRUE,
        bootstrap_thetas = FALSE
      ),
      control = list(
        derivative_method = "quadrature",
        fast_bootstrap_chunk_size = 13L,
        fast_multiplier_cpp_kernel = kernel
      )
    )
  })
})

test_that("large 1-core fast multiplier run uses the lightweight streamed KS and CvM paths", {
  set.seed(2319)
  x <- mvtnorm::rmvnorm(
    n = 180,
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
