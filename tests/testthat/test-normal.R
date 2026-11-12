strip_backend_timings <- function(result) {
  timing_names <- grep("_seconds$", names(result$diagnostics), value = TRUE)
  result$diagnostics[c(
    timing_names,
    "distance_profile_backend_requested",
    "distance_profile_backend_effective"
  )] <- NULL
  result
}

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

test_that("the default and explicit R backends do not change C++ loading state", {
  initially_loaded <- distance_profile_cpp_is_loaded()
  omitted <- theoretical_distance_profile_normal(
    omega = c(-1, 0, 1), mu = 0, sigma = 1, t_values = c(0, 0.5, 2)
  )
  explicit <- theoretical_distance_profile_normal(
    omega = c(-1, 0, 1), mu = 0, sigma = 1, t_values = c(0, 0.5, 2),
    backend = "r"
  )
  expect_identical(omitted, explicit)
  expect_identical(distance_profile_cpp_is_loaded(), initially_loaded)

  bootstrap_args <- list(
    data = c(-1, -0.2, 0.4, 1.1),
    null = list(type = "simple", theta = list(mu = 0, sigma = 1)),
    statistics = c("ks", "cvm"),
    ks_grid = list(omega_grid = c(-1, 0, 1), t_grid = c(0, 0.5, 2)),
    B = 2L,
    seed = 400L,
    n_cores = 1L
  )
  omitted_result <- do.call(multiplier_bootstrap_normal, bootstrap_args)
  explicit_result <- do.call(multiplier_bootstrap_normal, c(
    bootstrap_args, list(distance_profile_backend = "r")
  ))
  expect_identical(
    strip_backend_timings(omitted_result),
    strip_backend_timings(explicit_result)
  )
  expect_identical(distance_profile_cpp_is_loaded(), initially_loaded)
})

test_that("1,000 reproducible normal profile cases are bitwise identical", {
  set.seed(2026072201)
  boundary_t <- c(-Inf, -1, 0, .Machine$double.eps, 1, 1e6, Inf)
  boundary_x <- c(-1e6, -10, -1, 0, 1, 10, 1e6)
  boundary_sigma <- c(1e-12, 0.1, 1, 10, 1e6)

  for (case_index in seq_len(1000L)) {
    n_omega <- sample.int(7L, 1L)
    n_t <- sample.int(7L, 1L)
    omega <- if (case_index <= length(boundary_x)) {
      rep(boundary_x[[case_index]], n_omega)
    } else {
      rnorm(n_omega, sd = sample(c(0.1, 1, 100), 1L))
    }
    t_values <- if (case_index <= length(boundary_t)) {
      rep(boundary_t[[case_index]], n_t)
    } else {
      sample(c(runif(n_t, -1, 5), boundary_t), n_t, replace = TRUE)
    }
    mu <- if (case_index %% 137L == 0L) boundary_x[[1L + case_index %% length(boundary_x)]] else rnorm(1L)
    sigma <- boundary_sigma[[1L + case_index %% length(boundary_sigma)]]

    r_value <- theoretical_distance_profile_normal(
      omega, mu, sigma, t_values, backend = "r"
    )
    cpp_value <- theoretical_distance_profile_normal(
      omega, mu, sigma, t_values, backend = "cpp"
    )
    expect_identical(cpp_value, r_value, info = paste("normal case", case_index))
  }
  expect_true(distance_profile_cpp_is_loaded())
})

test_that("normal matrix kernels preserve values, dimensions, and attributes", {
  set.seed(2026072202)
  spec <- make_normal_spec(unknown_param = "both")
  for (case_index in seq_len(50L)) {
    n <- sample(2:35, 1L)
    x <- rnorm(n, mean = runif(1L, -3, 3), sd = exp(runif(1L, -3, 3)))
    theta <- list(mu = rnorm(1L), sigma = exp(runif(1L, -4, 4)))
    distances <- spec$distance_matrix(x, x, list())
    r_value <- with_distance_profile_backend(
      "r",
      compute_theoretical_sample_profile_matrix(spec, x, distances, theta, list())
    )
    cpp_value <- with_distance_profile_backend(
      "cpp",
      compute_theoretical_sample_profile_matrix(spec, x, distances, theta, list())
    )
    expect_identical(cpp_value, r_value, info = paste("normal matrix case", case_index))
  }
})

test_that("normal complete tests are bitwise identical for simple and composite nulls", {
  set.seed(2026072204)
  x <- rnorm(32L, mean = 0.7, sd = 1.4)
  ks_grid <- list(
    omega_grid = seq(-3, 4, length.out = 9L),
    t_grid = seq(0, 5, length.out = 11L)
  )
  common <- list(
    data = x,
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 12L,
    seed = 401L,
    n_cores = 1L,
    keep = list(
      observed_process = TRUE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = TRUE
    )
  )

  for (null in list(
    list(type = "simple", theta = list(mu = 0.7, sigma = 1.4)),
    list(type = "composite")
  )) {
    unknown <- if (identical(null$type, "simple")) NULL else "both"
    r_result <- do.call(multiplier_bootstrap_normal, c(
      common,
      list(null = null, unknown_param = unknown, distance_profile_backend = "r")
    ))
    cpp_result <- do.call(multiplier_bootstrap_normal, c(
      common,
      list(null = null, unknown_param = unknown, distance_profile_backend = "cpp")
    ))
    expect_identical(strip_backend_timings(cpp_result), strip_backend_timings(r_result))
    expect_identical(cpp_result$diagnostics$distance_profile_backend_requested, "cpp")
    expect_identical(cpp_result$diagnostics$distance_profile_backend_effective, "cpp")
  }
})

test_that("parallel and sequential C++ execution preserve exact results", {
  skip_on_os("windows")
  set.seed(2026072206)
  x <- rnorm(28L, mean = -0.2, sd = 0.8)
  common <- list(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = list(
      omega_grid = seq(-2, 2, length.out = 7L),
      t_grid = seq(0, 3, length.out = 8L)
    ),
    B = 8L,
    seed = 403L,
    unknown_param = "both",
    keep = list(observed_process = TRUE, bootstrap_statistics = TRUE, bootstrap_thetas = TRUE)
  )
  r_parallel <- do.call(multiplier_bootstrap_normal, c(
    common, list(n_cores = 2L, distance_profile_backend = "r")
  ))
  cpp_parallel <- do.call(multiplier_bootstrap_normal, c(
    common, list(n_cores = 2L, distance_profile_backend = "cpp")
  ))
  cpp_sequential <- do.call(multiplier_bootstrap_normal, c(
    common, list(n_cores = 1L, distance_profile_backend = "cpp")
  ))
  r_parallel$diagnostics$n_cores <- 1L
  cpp_parallel$diagnostics$n_cores <- 1L
  expect_identical(strip_backend_timings(cpp_parallel), strip_backend_timings(r_parallel))
  expect_identical(strip_backend_timings(cpp_parallel), strip_backend_timings(cpp_sequential))
})

test_that("mvnormal auto and default derivative selection use score_mc", {
  set.seed(8127)
  x <- mvtnorm::rmvnorm(10L, c(0, 0), diag(2L))
  common <- list(
    data = x,
    null = list(type = "composite"),
    B = 3L,
    seed = 8128L,
    bootstrap_method = "fast_multiplier",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = FALSE
    ),
    fast_multiplier_backend = "r"
  )
  automatic <- do.call(multiplier_bootstrap_mvnormal, c(
    common, list(control = list(derivative_method = "auto"))
  ))
  expect_identical(automatic$diagnostics$derivative_method_requested, "auto")
  expect_identical(automatic$diagnostics$derivative_method_effective, "score_mc")
  expect_identical(
    automatic$diagnostics$derivative_method_selection_source, "explicit_auto"
  )
  explicit_mc <- do.call(multiplier_bootstrap_mvnormal, c(
    common,
    list(control = list(
      derivative_method = "score_mc",
      derivative_mc_size = 100L,
      derivative_mc_seed = 8129L
    ))
  ))
  expect_identical(explicit_mc$diagnostics$derivative_method_effective, "score_mc")
  legacy <- do.call(multiplier_bootstrap_mvnormal, c(
    common,
    list(control = list(
      derivative_mc_size = 100L,
      derivative_mc_seed = 8129L
    ))
  ))
  expect_identical(legacy$diagnostics$derivative_method_effective, "score_mc")
  expect_identical(
    legacy$diagnostics$derivative_method_selection_source,
    "model_default"
  )
})

test_that("normal weighted estimators match analytic formulas", {
  x <- c(0, 2)
  weights <- c(1, 3)

  spec_mu <- make_normal_spec(unknown_param = "mu")
  theta_mu <- spec_mu$fit_theta(
    data = x,
    weights = weights,
    null = list(type = "composite", fixed = list(sigma = 1)),
    control = list()
  )
  expect_equal(theta_mu$mu, 1.5, tolerance = 1e-12)
  expect_equal(theta_mu$sigma, 1, tolerance = 1e-12)

  spec_sigma <- make_normal_spec(unknown_param = "sigma")
  theta_sigma <- spec_sigma$fit_theta(
    data = x,
    weights = weights,
    null = list(type = "composite", fixed = list(mu = 1)),
    control = list()
  )
  expect_equal(theta_sigma$mu, 1, tolerance = 1e-12)
  expect_equal(theta_sigma$sigma, 1, tolerance = 1e-12)

  spec_both <- make_normal_spec(unknown_param = "both")
  theta_both <- spec_both$fit_theta(
    data = x,
    weights = weights,
    null = list(type = "composite"),
    control = list()
  )
  expect_equal(theta_both$mu, 1.5, tolerance = 1e-12)
  expect_equal(theta_both$sigma, sqrt(0.75), tolerance = 1e-12)

  theta_simple <- spec_both$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "simple", theta = list(mu = 0, sigma = 2)),
    control = list()
  )
  expect_equal(theta_simple$mu, 0, tolerance = 1e-12)
  expect_equal(theta_simple$sigma, 2, tolerance = 1e-12)
})

test_that("normal composite wrappers run for mu, sigma and both", {
  x <- c(-0.8, -0.2, 0.1, 0.5, 1.4, 2.0)
  ks_grid <- list(
    omega_grid = seq(-1.5, 2.5, length.out = 3),
    t_grid = c(0.3, 0.8)
  )

  result_mu <- multiplier_bootstrap_normal(
    data = x,
    null = list(type = "composite", fixed = list(sigma = 1)),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 5,
    seed = 11,
    n_cores = 1,
    unknown_param = "mu"
  )
  expect_true(is.finite(result_mu$observed$theta_hat$mu))
  expect_equal(length(result_mu$bootstrap$statistics$ks), 5)
  expect_equal(length(result_mu$bootstrap$statistics$cvm), 5)

  result_sigma <- multiplier_bootstrap_normal(
    data = x,
    null = list(type = "composite", fixed = list(mu = 0)),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 5,
    seed = 12,
    n_cores = 1,
    unknown_param = "sigma"
  )
  expect_true(is.finite(result_sigma$observed$theta_hat$sigma))

  result_both <- multiplier_bootstrap_normal(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 5,
    seed = 13,
    n_cores = 1,
    unknown_param = "both"
  )
  expect_true(is.finite(result_both$observed$theta_hat$mu))
  expect_true(is.finite(result_both$observed$theta_hat$sigma))
})

test_that("mvnormal weighted fit agrees with replicated-data fit", {
  set.seed(1201)
  x <- mvtnorm::rmvnorm(
    n = 10,
    mean = c(0.5, -0.25, 0.75),
    sigma = matrix(c(
      1.2, 0.2, 0.1,
      0.2, 0.8, 0.15,
      0.1, 0.15, 0.6
    ), nrow = 3L, byrow = TRUE)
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
  expect_equal(fit_weighted$Sigma, fit_replicated$Sigma, tolerance = 1e-12)
})

test_that("mvnormal bootstrap supports simple and composite nulls", {
  set.seed(1202)
  mu <- c(0.2, -0.4, 0.6)
  Sigma <- matrix(c(
    1.0, 0.25, 0.10,
    0.25, 0.8, 0.20,
    0.10, 0.20, 0.7
  ), nrow = 3L, byrow = TRUE)
  x <- mvtnorm::rmvnorm(18, mean = mu, sigma = Sigma)
  ks_grid <- make_test_mvnormal_ks_grid(mu, Sigma)

  simple_null <- list(type = "simple", theta = list(mu = mu, Sigma = Sigma))
  result_1 <- multiplier_bootstrap_mvnormal(
    data = x,
    null = simple_null,
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 8,
    seed = 42,
    n_cores = 1
  )
  result_2 <- multiplier_bootstrap_mvnormal(
    data = x,
    null = simple_null,
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 8,
    seed = 42,
    n_cores = 1
  )

  expect_equal(result_1$bootstrap$statistics$ks, result_2$bootstrap$statistics$ks, tolerance = 1e-12)
  expect_equal(result_1$bootstrap$statistics$cvm, result_2$bootstrap$statistics$cvm, tolerance = 1e-12)
  expect_true(result_1$inference$ks$p_value >= 0 && result_1$inference$ks$p_value <= 1)
  expect_true(result_1$inference$cvm$p_value >= 0 && result_1$inference$cvm$p_value <= 1)

  composite_result <- multiplier_bootstrap_mvnormal(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = ks_grid,
    B = 6,
    seed = 84,
    n_cores = 1,
    unknown_param = "both"
  )

  expect_true(composite_result$inference$ks$p_value >= 0 && composite_result$inference$ks$p_value <= 1)
  expect_true(composite_result$inference$cvm$p_value >= 0 && composite_result$inference$cvm$p_value <= 1)
  expect_equal(length(composite_result$observed$theta_hat$mu), 3L)
  expect_equal(dim(composite_result$observed$theta_hat$Sigma), c(3L, 3L))
})

test_that("mvnormal fast preparation uses Gaussian MLE influence correction", {
  set.seed(1203)
  x <- mvtnorm::rmvnorm(
    n = 14,
    mean = c(0.3, -0.2, 0.1),
    sigma = matrix(c(
      1.1, 0.20, 0.05,
      0.20, 0.9, 0.10,
      0.05, 0.10, 0.7
    ), nrow = 3L, byrow = TRUE)
  )

  spec <- make_mvnormal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  ks_grid <- make_test_mvnormal_ks_grid(theta_hat$mu, theta_hat$Sigma)
  ks_prep <- prepare_ks_observed_data(x, spec, theta_hat, ks_grid)
  cvm_prep <- prepare_cvm_observed_data(x, spec, theta_hat, control = list())
  prep <- spec_fast_multiplier_prepare(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = list(
      derivative_mc_size = 600L,
      derivative_mc_seed = 1204L,
      fast_multiplier_store_paper_quantities = TRUE
    )
  )

  d <- length(theta_hat$mu)
  p_sigma <- d * (d + 1L) / 2L
  centered_obs <- sweep(normalize_mvnormal_data(x), 2L, theta_hat$mu, FUN = "-")
  expected_if <- cbind(
    centered_obs,
    t(vapply(seq_len(nrow(centered_obs)), function(i) {
      rr <- centered_obs[i, , drop = FALSE]
      fast_multiplier_vech(crossprod(rr) - theta_hat$Sigma)
    }, numeric(p_sigma)))
  )

  expect_identical(prep$vhat_method, "fitted_gaussian_influence_reparameterization")
  expect_identical(prep$paper_Vhat_method, "analytic_expected_score_jacobian")
  expect_equal(dim(prep$S_obs), c(nrow(x), d + p_sigma))
  expect_equal(dim(prep$Psi_aux), c(600, d + p_sigma))
  expect_equal(dim(prep$Vhat), c(d + p_sigma, d + p_sigma))
  expect_equal(dim(prep$D_ks), c(nrow(ks_grid$omega_grid) * length(ks_grid$t_grid), d + p_sigma))
  expect_equal(dim(prep$D_cvm), c(nrow(x) * nrow(x), d + p_sigma))
  expect_equal(prep$S_obs, expected_if, tolerance = 1e-12)
  expect_equal(prep$Vhat, diag(d + p_sigma), tolerance = 1e-12)
  expect_equal(
    prep$paper_influence_obs,
    -prep$paper_score_obs %*% t(solve(prep$paper_Vhat)),
    tolerance = 1e-10
  )
  expect_lt(prep$vhat_diagnostics$score_mean_aux_norm, 0.35)
})

test_that("mvnormal fast multiplier supports the sample-based KS grid", {
  set.seed(1205)
  x <- mvtnorm::rmvnorm(
    n = 12,
    mean = c(0.15, -0.1, 0.25),
    sigma = matrix(c(
      1.0, 0.15, 0.05,
      0.15, 0.85, 0.10,
      0.05, 0.10, 0.75
    ), nrow = 3L, byrow = TRUE)
  )

  result <- multiplier_bootstrap_mvnormal(
    data = x,
    null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    ks_grid = make_sample_unique_distance_ks_grid(),
    B = 4,
    seed = 1206,
    n_cores = 1,
    unknown_param = "both",
    keep = list(
      observed_process = FALSE,
      bootstrap_statistics = TRUE,
      bootstrap_thetas = FALSE
    ),
    control = list(
      derivative_mc_size = 250L,
      derivative_mc_seed = 1207L,
      fast_bootstrap_chunk_size = 2L
    ),
    bootstrap_method = "fast_multiplier"
  )

  expect_true(result$inference$ks$p_value >= 0 && result$inference$ks$p_value <= 1)
  expect_true(result$inference$cvm$p_value >= 0 && result$inference$cvm$p_value <= 1)
  expect_equal(length(result$bootstrap$statistics$ks), 4L)
  expect_equal(length(result$bootstrap$statistics$cvm), 4L)
  expect_identical(
    result$diagnostics$fast_multiplier_backend_requested,
    "cpp"
  )
  expect_identical(
    result$diagnostics$fast_multiplier_backend_effective,
    "cpp"
  )
  expect_true(result$diagnostics$fast_multiplier_fuse_ks_cvm_effective)
  expect_true(
    result$diagnostics$fast_multiplier_cache_corrections_effective
  )
})

test_that("mvnormal fused contiguous C++ preserves the joint KS--CvM inference", {
  for (d in c(2L, 10L)) {
    set.seed(1300L + d)
    x <- mvtnorm::rmvnorm(
      n = 18L,
      mean = rep(0, d),
      sigma = diag(d)
    )
    common <- list(
      data = x,
      null = list(type = "composite"),
      statistics = c("ks", "cvm"),
      B = 11L,
      seed = 1400L + d,
      n_cores = 1L,
      unknown_param = "both",
      keep = list(
        observed_process = FALSE,
        bootstrap_statistics = TRUE,
        bootstrap_thetas = FALSE
      ),
      control = list(
        derivative_mc_size = 120L,
        derivative_mc_seed = 1500L + d,
        fast_bootstrap_chunk_size = 4L
      ),
      bootstrap_method = "fast_multiplier"
    )

    r_fused <- do.call(
      multiplier_bootstrap_mvnormal,
      c(common, list(
        fast_multiplier_backend = "r",
        fuse_ks_cvm = TRUE,
        cache_block_corrections = "true"
      ))
    )
    cpp_fused <- do.call(
      multiplier_bootstrap_mvnormal,
      c(common, list(
        fast_multiplier_backend = "cpp",
        fuse_ks_cvm = TRUE,
        cache_block_corrections = "true"
      ))
    )
    cpp_uncached <- do.call(
      multiplier_bootstrap_mvnormal,
      c(common, list(
        fast_multiplier_backend = "cpp",
        fuse_ks_cvm = TRUE,
        cache_block_corrections = "false"
      ))
    )
    expect_identical(
      cpp_uncached$bootstrap$statistics,
      cpp_fused$bootstrap$statistics
    )
    expect_identical(cpp_fused$observed, r_fused$observed)
    expect_equal(
      cpp_fused$bootstrap$statistics,
      r_fused$bootstrap$statistics,
      tolerance = 1e-12
    )
    expect_equal(cpp_fused$inference, r_fused$inference, tolerance = 1e-12)
    expect_identical(
      cpp_fused$diagnostics$fast_multiplier_backend_effective,
      "cpp"
    )
    expect_true(
      cpp_fused$diagnostics$fast_multiplier_fuse_ks_cvm_effective
    )
    expect_identical(
      cpp_fused$diagnostics$fast_multiplier_cpp_kernel_effective,
      "contiguous_double"
    )
    if (d == 2L) {
      parallel_common <- common
      parallel_common$n_cores <- 2L
      cpp_parallel <- do.call(
        multiplier_bootstrap_mvnormal,
        c(parallel_common, list(
          fast_multiplier_backend = "cpp",
          fuse_ks_cvm = TRUE,
          cache_block_corrections = "true"
        ))
      )
      expect_identical(
        cpp_parallel$bootstrap$statistics,
        cpp_fused$bootstrap$statistics
      )
      expect_identical(cpp_parallel$inference, cpp_fused$inference)
    }
  }
})

test_that("mvnormal fast defaults and cache cutoff are explicit", {
  defaults <- formals(multiplier_bootstrap_mvnormal)
  expect_identical(eval(defaults$fast_multiplier_backend), c("cpp", "r"))
  expect_identical(eval(defaults$fuse_ks_cvm), TRUE)
  expect_identical(
    eval(defaults$cache_block_corrections),
    c("auto", "true", "false")
  )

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

test_that("normal-sigma-Id MLE has the closed-form value", {
  set.seed(912)
  x <- matrix(rnorm(120), ncol = 3L)
  fit <- fit_normal_sigma_Id_theta(x, null = list(type = "composite"))
  expect_equal(fit$mu, colMeans(x), tolerance = 1e-14)
  expect_equal(fit$sigma^2, sum(rowSums(sweep(x, 2L, colMeans(x))^2)) / (nrow(x) * ncol(x)), tolerance = 1e-14)
})

test_that("normal-sigma-Id score agrees with numerical likelihood derivatives", {
  x <- matrix(c(0.3, -1.2, 0.7), nrow = 1L)
  theta <- list(mu = c(0.2, -0.4, 0.1), sigma = 1.3)
  analytic <- normal_sigma_Id_score_matrix(x, theta)
  par <- c(theta$mu, theta$sigma)
  objective <- function(p) normal_sigma_Id_loglik(x, list(mu = p[1:3], sigma = p[[4L]]))
  h <- 1e-6
  numeric <- vapply(seq_along(par), function(j) {
    plus <- minus <- par; plus[[j]] <- plus[[j]] + h; minus[[j]] <- minus[[j]] - h
    (objective(plus) - objective(minus)) / (2 * h)
  }, numeric(1L))
  expect_equal(as.numeric(analytic), numeric, tolerance = 1e-6)
})

test_that("normal-sigma-Id Fisher equals score covariance and reuses the Gaussian profile", {
  set.seed(913)
  theta <- list(mu = c(0.2, -0.3), sigma = 1.4)
  x <- rnormal_sigma_Id(30000L, theta$mu, theta$sigma)
  expected <- normal_sigma_Id_fisher_information(theta)
  expect_equal(unname(cov(normal_sigma_Id_score_matrix(x, theta))), unname(expected), tolerance = 0.05)
  spherical <- make_normal_sigma_Id_spec()
  general <- make_mvnormal_spec("both")
  t_values <- c(0.2, 0.8, 1.7)
  expect_equal(
    spherical$profile_eval(c(-0.4, 0.5), t_values, theta),
    general$profile_eval(c(-0.4, 0.5), t_values, list(mu = theta$mu, Sigma = diag(theta$sigma^2, 2L))),
    tolerance = 1e-12
  )
})

test_that("normal-sigma-Id fast multiplier uses score MC and the analytic Fisher", {
  set.seed(914)
  x <- rnormal_sigma_Id(25L, c(0.1, -0.2), 1.1)
  fit <- multiplier_bootstrap_normal_sigma_Id(
    x, null = list(type = "composite"), statistics = c("ks", "cvm"),
    ks_grid = make_sample_unique_distance_ks_grid(), B = 19L,
    bootstrap_method = "fast_multiplier",
    keep = list(observed_process = FALSE, bootstrap_statistics = FALSE),
    control = list(derivative_mc_size = 1000L, derivative_mc_seed = 22L,
      fast_multiplier_cvm_block_size = 20L),
    fast_multiplier_backend = "cpp", fast_multiplier_cpp_kernel = "contiguous_double",
    fuse_ks_cvm = TRUE
  )
  expect_identical(fit$diagnostics$derivative_method_effective, "score_mc")
  expect_identical(fit$diagnostics$vhat_method, "normal_sigma_Id_analytic_fisher")
  expect_identical(fit$diagnostics$fast_multiplier_backend_effective, "cpp")
  expect_identical(fit$diagnostics$fast_multiplier_cpp_kernel_effective, "contiguous_double")
  expect_true(fit$diagnostics$fast_multiplier_fuse_ks_cvm_effective)
})

test_that("restricted-spiked covariance has the prescribed spectrum", {
  theta <- c(1, -2, 0.5, 0.75, -1.25)
  lambda <- 3.5
  fitted <- normalize_restricted_spiked_normal_theta(list(theta = theta, lambda = lambda))
  eig <- eigen(fitted$Sigma, symmetric = TRUE)
  expect_equal(sort(eig$values), sort(c(1 + lambda, rep(1, 4L))), tolerance = 1e-12)
  expect_equal(drop(fitted$Sigma %*% fitted$u), (1 + lambda) * fitted$u, tolerance = 1e-12)
  expect_equal(fitted$Sigma, t(fitted$Sigma), tolerance = 1e-14)
  expect_true(all(eig$values > 0))
})

test_that("restricted-spiked simulation has the specified moments", {
  set.seed(4101)
  theta <- c(0.8, -0.4)
  lambda <- 1.75
  x <- rrestricted_spiked_normal(50000L, theta, lambda)
  target <- restricted_spiked_normal_covariance(theta, lambda)
  expect_equal(colMeans(x), theta, tolerance = 0.025)
  expect_equal(stats::cov(x) * (nrow(x) - 1) / nrow(x), target, tolerance = 0.04)
})

test_that("restricted-spiked custom MLE agrees with weighted replicated data", {
  set.seed(4102)
  x <- rrestricted_spiked_normal(20L, c(0.75, -0.3), 1.2)
  weights <- c(1, 2, 3, 1, 2, 1, 3, 2, 1, 2, 1, 3, 2, 1, 2, 3, 1, 2, 3, 1)
  weighted <- fit_restricted_spiked_normal_theta(
    x, weights = weights, null = list(type = "composite")
  )
  replicated <- fit_restricted_spiked_normal_theta(
    x[rep(seq_len(nrow(x)), weights), , drop = FALSE],
    null = list(type = "composite")
  )
  expect_equal(weighted$theta, replicated$theta, tolerance = 1e-8)
  expect_equal(weighted$lambda, replicated$lambda, tolerance = 1e-7)
  expect_equal(weighted$Sigma, replicated$Sigma, tolerance = 1e-7)
})

test_that("restricted-spiked score agrees with numerical log-likelihood derivatives", {
  set.seed(4103)
  x <- rrestricted_spiked_normal(25L, c(0.7, -0.5), 1.3)
  parameter <- c(theta = c(0.6, -0.4), lambda = 0.9)
  score_mean <- colMeans(restricted_spiked_normal_score_matrix(
    x, list(theta = parameter[1:2], lambda = parameter[[3L]])
  ))
  step <- 1e-6
  numeric_gradient <- vapply(seq_along(parameter), function(j) {
    left <- parameter; right <- parameter
    left[[j]] <- left[[j]] - step
    right[[j]] <- right[[j]] + step
    (restricted_spiked_normal_loglik(x, list(theta = right[1:2], lambda = right[[3L]])) -
       restricted_spiked_normal_loglik(x, list(theta = left[1:2], lambda = left[[3L]]))) / (2 * step)
  }, numeric(1L))
  expect_equal(unname(score_mean), unname(numeric_gradient), tolerance = 3e-6)
})

test_that("restricted-spiked custom MLE attains the grid-checked profile maximum", {
  set.seed(4104)
  x <- rrestricted_spiked_normal(80L, c(0.8, -0.25, 0.5), 2)
  fitted <- fit_restricted_spiked_normal_theta(
    x, null = list(type = "composite"),
    control = list(restricted_spiked_profile_grid_size = 801L)
  )
  xbar <- colMeans(x)
  S <- crossprod(sweep(x, 2L, xbar, FUN = "-")) / nrow(x)
  diagnostic <- restricted_spiked_normal_profile_maximize(xbar, S, grid_size = 10001L)
  expect_equal(fitted$fit_diagnostics$profile_value, diagnostic$best$value, tolerance = 2e-7)
  expect_equal(fitted$lambda, diagnostic$best$lambda, tolerance = 2e-5)
})

test_that("restricted-spiked MLE stops at a numerically null profiled radius", {
  x <- rbind(c(-1, 0), c(1, 0), c(0, -2), c(0, 2))
  expect_error(
    fit_restricted_spiked_normal_theta(x, null = list(type = "composite")),
    "profiled radius"
  )
})

test_that("restricted-spiked model excludes the lambda boundary", {
  expect_error(
    normalize_restricted_spiked_normal_theta(list(theta = c(0.8, -0.2), lambda = 0)),
    "strictly positive"
  )
  x <- rbind(c(1.05, 0), c(0.55, 0), c(0.8, 0.25), c(0.8, -0.25))
  expect_error(
    fit_restricted_spiked_normal_theta(x, null = list(type = "composite")),
    "excluded boundary"
  )
})

test_that("restricted-spiked likelihood equals mvtnorm density", {
  set.seed(4105)
  theta <- c(0.5, -0.6, 0.3)
  lambda <- 1.1
  x <- matrix(rnorm(30L), ncol = 3L)
  fitted <- list(theta = theta, lambda = lambda)
  expected <- mean(mvtnorm::dmvnorm(
    x, mean = theta, sigma = restricted_spiked_normal_covariance(theta, lambda), log = TRUE
  ))
  expect_equal(restricted_spiked_normal_loglik(x, fitted), expected, tolerance = 1e-12)
})

test_that("restricted-spiked model is orthogonally equivariant", {
  set.seed(4106)
  theta <- c(0.9, -0.5, 0.4)
  lambda <- 1.4
  x <- rrestricted_spiked_normal(120L, theta, lambda)
  Q <- qr.Q(qr(matrix(rnorm(9L), 3L, 3L)))
  fit <- fit_restricted_spiked_normal_theta(x, null = list(type = "composite"))
  rotated_fit <- fit_restricted_spiked_normal_theta(x %*% Q, null = list(type = "composite"))
  expect_equal(rotated_fit$theta, drop(t(Q) %*% fit$theta), tolerance = 1e-6)
  expect_equal(rotated_fit$lambda, fit$lambda, tolerance = 1e-6)
  expect_equal(rotated_fit$Sigma, t(Q) %*% fit$Sigma %*% Q, tolerance = 1e-6)
})

test_that("restricted-spiked analytical score matches numerical gradients across dimensions", {
  configurations <- list(
    list(theta = c(0.7, -0.4), lambda = 1e-4),
    list(theta = c(0.8, 0.2), lambda = 0.35),
    list(theta = c(0.6, -0.3, 0.2, 0.1, -0.4), lambda = 2.5)
  )
  step <- 1e-6
  for (configuration in configurations) {
    d <- length(configuration$theta)
    points <- rrestricted_spiked_normal(
      4L, configuration$theta, configuration$lambda
    )
    for (i in seq_len(nrow(points))) {
      point <- points[i, , drop = FALSE]
      parameter <- c(configuration$theta, configuration$lambda)
      numeric_gradient <- vapply(seq_along(parameter), function(j) {
        left <- parameter; right <- parameter
        left[[j]] <- left[[j]] - step
        right[[j]] <- right[[j]] + step
        (
          restricted_spiked_normal_loglik(point, list(theta = right[seq_len(d)], lambda = right[[d + 1L]])) -
            restricted_spiked_normal_loglik(point, list(theta = left[seq_len(d)], lambda = left[[d + 1L]]))
        ) / (2 * step)
      }, numeric(1L))
      score <- restricted_spiked_normal_score_matrix(
        point, list(theta = configuration$theta, lambda = configuration$lambda)
      )
      expect_equal(as.numeric(score), numeric_gradient, tolerance = 5e-6)
    }
  }
})

test_that("restricted-spiked V is minus the analytical Fisher information", {
  theta <- list(theta = c(0.7, -0.2, 0.4), lambda = 1.3)
  fisher <- restricted_spiked_normal_fisher_information(theta)
  V <- restricted_spiked_normal_score_jacobian_V(theta)
  expect_equal(V, -fisher, tolerance = 1e-14)
  expect_equal(fisher, t(fisher), tolerance = 1e-14)
  expect_true(all(eigen(fisher, symmetric = TRUE, only.values = TRUE)$values > 0))
  expect_equal(fisher[1:3, 4L], rep(0, 3L), tolerance = 1e-14)
  expect_equal(fisher[4L, 1:3], rep(0, 3L), tolerance = 1e-14)
})

test_that("restricted-spiked fast preparation uses its own score and Fisher information", {
  set.seed(4108)
  # This test requires an interior fitted spike because the model now rejects
  # the non-identified lambda = 0 boundary explicitly.
  x <- rrestricted_spiked_normal(80L, c(0.8, -0.3), 2)
  spec <- make_restricted_spiked_normal_spec()
  theta_hat <- spec$fit_theta(x, null = list(type = "composite"))
  ks_prep <- prepare_ks_observed_data(
    x, spec, theta_hat, make_sample_unique_distance_ks_grid()
  )
  cvm_prep <- prepare_cvm_observed_data(x, spec, theta_hat, control = list())
  prep <- spec_fast_multiplier_prepare(
    spec, x, theta_hat, ks_prep, cvm_prep,
    control = list(derivative_method = "score_mc", derivative_mc_size = 400L,
                   derivative_mc_seed = 4109L, fast_multiplier_cvm_block_size = 10L)
  )
  expected_score <- restricted_spiked_normal_score_matrix(x, theta_hat)
  expected_fisher <- restricted_spiked_normal_fisher_information(theta_hat)
  expect_equal(prep$S_obs, expected_score, tolerance = 1e-12)
  expect_equal(prep$Vhat, expected_fisher, tolerance = 1e-12)
  expect_equal(prep$paper_Vhat, -expected_fisher, tolerance = 1e-12)
  expect_identical(prep$vhat_method, "restricted_spiked_analytic_fisher")
  expect_identical(prep$auxiliary_sampler, "restricted_spiked_normal")
  expect_identical(prep$score_parameterization, "beta=(theta,lambda)")
  expect_equal(dim(prep$S_obs), c(nrow(x), ncol(x) + 1L))
  expect_equal(dim(prep$Psi_aux), c(400L, ncol(x) + 1L))
})
