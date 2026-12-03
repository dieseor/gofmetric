test_that("public diagnostics distinguish FAST cache decisions from inapplicable fields", {
  x <- c(-2.2, -1.1, .2, .6, 1.9, 3.8)
  run <- function(...) gof_test(x, "normal", B = 2L, seed = 41L, ...)
  fast <- run(control = list(fast_multiplier_cache_corrections = FALSE,
                             derivative_mc_size = 80L, derivative_mc_seed = 0L))
  expect_identical(fast$diagnostics$fast_multiplier_cache_corrections_effective, FALSE)
  expect_identical(fast$diagnostics$fast_multiplier_backend_effective, "cpp")
  expect_identical(fast$diagnostics$derivative_method_effective, "score_mc")
  expect_identical(fast$diagnostics$derivative_mc_size, 80L)
  expect_identical(fast$diagnostics$derivative_mc_seed, 0L)

  fixed <- run(statistics = "ks", ks_grid = list(omega_grid = 0, t_grid = .3),
               control = list(derivative_mc_size = 80L))
  expect_identical(fixed$diagnostics$fast_multiplier_backend_effective, "r")
  expect_false(any(c("derivative_mc_seed", "fast_multiplier_cache_corrections_effective") %in%
                   names(fixed$diagnostics)))

  simple <- run(theta = list(mu = 0, sigma = 1))
  expect_identical(simple$diagnostics$null_type, "simple")
  expect_false(any(c("fast_multiplier_backend_effective", "derivative_method_effective",
                     "fast_multiplier_cache_corrections_effective", "bootstrap_fit_warnings",
                     "effective_bootstrap_method", "B") %in% names(simple$diagnostics)))
})

test_that("public fallback omits FAST-only diagnostics and keeps its provenance", {
  x <- rbind(diag(3), -diag(3))
  expect_warning(fallback <- gof_test(x, "cardioid", k = 1L, B = 2L, seed = 19L),
                 "cardioid_rho_zero_nonidentification")
  expect_identical(fallback$bootstrap[c("requested", "used", "fallback", "fallback_reason")],
                   list(requested = "fast", used = "reestimated", fallback = TRUE,
                        fallback_reason = "cardioid_rho_zero_nonidentification"))
  output <- capture.output(print(fallback))
  expect_true("Bootstrap: reestimated (B = 2, fallback from fast)" %in% output)
  expect_true(all(c("KS", "CvM") %in% sub(":.*", "", output)))
  expect_false(any(c("fast_multiplier_backend_effective", "fast_multiplier_cache_corrections_effective",
                     "derivative_method_effective", "vhat_method", "Vhat_rcond") %in%
                   names(fallback$diagnostics)))
})

test_that("public refit warnings retain the original replica index and message", {
  make_spec <- make_normal_spec
  local_mocked_bindings(make_normal_spec = function(...) {
    spec <- make_spec(...)
    fit <- spec$fit_theta
    spec$fit_theta <- function(data, weights, null, control) {
      if (!is.null(weights) && all(weights == 1)) warning("Example refit warning", call. = FALSE)
      fit(data, weights, null, control)
    }
    spec
  }, .package = "gofmetric")

  draws <- list(c(1, 2, 1, 2, 1), rep(1, 5))
  index <- 0L
  generator <- function(n) {
    index <<- index + 1L
    draws[[index]]
  }
  expect_warning(result <- gof_test(c(-2, -1, 0, 1, 2), "normal", bootstrap = "reestimated",
                                    B = 2L, seed = 4L,
                                    multipliers = list(generator = generator, mean = 1, sd = 1)),
                 "1/2 replicates affected, 1 warnings. Example refit warning")
  expect_identical(result$diagnostics$bootstrap_fit_warnings$replicate, 2L)
  expect_identical(result$diagnostics$bootstrap_fit_warnings$message, "Example refit warning")
})

test_that("research reports fusion, kernel and cache details on applicable paths", {
  x <- c(-2.2, -1.1, .2, .6, 1.9, 3.8)
  run <- function(...) gof_test(x, "normal", B = 2L, seed = 41L, ...)
  d <- run(control = list(fast_multiplier_backend = "cpp",
                          fast_multiplier_cache_corrections = FALSE))$diagnostics
  expect_identical(d$fast_multiplier_fuse_ks_cvm_effective, TRUE)
  expect_identical(d$fast_multiplier_cpp_kernel_effective, "contiguous_double")
  expect_identical(d$sample_correction_cache_bytes, 0)
  expect_false("shared_sample_correction_cache" %in% names(d))
  expect_false("reestimated_fuse_ks_cvm_effective" %in% names(d))
  expect_false("quadrature_algorithm" %in% names(d))
  cache <- run(control = list(fast_multiplier_cache_corrections = TRUE))$diagnostics
  expect_identical(cache$shared_sample_correction_cache, TRUE)
  expect_gt(cache$sample_correction_cache_bytes, 0)

  slow <- run(bootstrap = "reestimated", ks_grid = list(omega_grid = 0, t_grid = .3))$diagnostics
  expect_identical(slow$reestimated_fuse_ks_cvm_effective, FALSE)
  expect_identical(slow$shared_sample_ks_cvm_cache, FALSE)
  expect_false("fast_multiplier_fuse_ks_cvm_effective" %in% names(slow))

  ks <- run(statistics = "ks", ks_grid = list(omega_grid = 0, t_grid = .3))$diagnostics
  expect_identical(ks$fast_ks_mode, "dense_matrix")
  expect_identical(ks$lightweight_ks_prep, FALSE)
  expect_false(any(c("fast_multiplier_cpp_kernel_effective", "fast_multiplier_fuse_ks_cvm_effective",
                     "sample_correction_cache_bytes", "shared_sample_ks_cvm_cache",
                     "lightweight_cvm_prep", "fast_cvm_mode") %in% names(ks)))
})
