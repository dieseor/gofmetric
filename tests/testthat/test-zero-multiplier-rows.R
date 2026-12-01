scripted_zero_row_multipliers <- function(rows) {
  draw <- 0L
  list(
    generator = function(n) {
      draw <<- draw + 1L
      rows[draw, ]
    },
    mean = 5,
    sd = 4
  )
}

zero_row_sample <- c(-1.6, -0.5, 0.12, 0.72, 1.85)
zero_row_draws <- rbind(c(1, 0, 2, 1, 0), rep(0, 5), c(0, 1, 1, 0, 2))
zero_row_null <- list(type = "composite", fixed = list(sigma = 1))

expect_zero_row_statistics <- function(result, n) {
  # The data have no within-center ties, so the observed empirical profile
  # takes the values 1/n, ..., 1 at each sample center.
  expect_equal(result$bootstrap$statistics$ks[2], (5 / 4) * sqrt(n))
  expect_equal(result$bootstrap$statistics$cvm[2], (5 / 4)^2 * sum((seq_len(n) / n)^2))
}

test_that("a zero multiplier row gives a centered process under a simple null", {
  for (backend in c("r", "cpp")) {
    fit <- gof_test(
      zero_row_sample, "normal", theta = list(mu = 0, sigma = 1), B = 3L,
      multipliers = scripted_zero_row_multipliers(zero_row_draws),
      distance_profile_backend = backend
    )
    expect_zero_row_statistics(fit, length(zero_row_sample))
    expect_null(fit$bootstrap$theta_star)
  }
})

test_that("fast R and C++ kernels center zero multiplier rows", {
  for (kernel in c("r", "legacy", "contiguous_double")) {
    backend <- if (kernel == "r") "r" else "cpp"
    run <- function(statistics) {
      multiplier_bootstrap_normal(
        zero_row_sample, unknown_param = "mu", null = zero_row_null,
        bootstrap_method = "fast_multiplier",
        statistics = statistics, B = 3L, keep = list(observed_process = FALSE, bootstrap_thetas = TRUE),
        multipliers = scripted_zero_row_multipliers(zero_row_draws),
        control = list(
          fast_multiplier_backend = backend,
          fast_multiplier_cpp_kernel = if (backend == "r") "contiguous_double" else kernel,
          derivative_mc_size = 30L, derivative_mc_seed = 11L
        )
      )
    }
    # The normal location score at the observed fit has empirical mean zero.
    fit <- run(c("ks", "cvm"))
    expect_zero_row_statistics(fit, length(zero_row_sample))
    expect_identical(fit$diagnostics$effective_bootstrap_method, "fast_multiplier")
    expect_null(fit$bootstrap$theta_star)
    expect_identical(fit$diagnostics$fast_multiplier_backend_effective, backend)
    if (backend == "cpp") {
      expect_identical(fit$diagnostics$fast_multiplier_cpp_kernel_effective, kernel)
      expect_equal(run("ks")$bootstrap$statistics$ks[2], (5 / 4) * sqrt(length(zero_row_sample)))
    }
  }
})

test_that("reestimation reuses theta_hat in the zero row and keeps replicate order", {
  run <- function(keep_thetas, n_cores = 1L) {
    gof_test(
      zero_row_sample, "normal", unknown_param = "mu", null = zero_row_null,
      bootstrap = "reestimated", B = 3L, n_cores = n_cores, seed = 17L,
      keep = list(bootstrap_thetas = keep_thetas),
      multipliers = scripted_zero_row_multipliers(zero_row_draws),
      control = list(bootstrap_chunk_size = 1L)
    )
  }
  fit <- run(TRUE)
  expect_zero_row_statistics(fit, length(zero_row_sample))
  expect_length(fit$bootstrap$theta_star, 3L)
  expect_identical(fit$bootstrap$theta_star[[2]], fit$observed$theta_hat)
  for (b in c(1L, 3L)) {
    weights <- zero_row_draws[b, ]
    expect_equal(fit$bootstrap$theta_star[[b]],
                 list(mu = sum(weights * zero_row_sample) / sum(weights), sigma = 1))
  }
  without_thetas <- run(FALSE)
  expect_null(without_thetas$bootstrap$theta_star)
  expect_identical(without_thetas$bootstrap$statistics, fit$bootstrap$statistics)
  expect_identical(run(TRUE, n_cores = 2L)$bootstrap, fit$bootstrap)
})

test_that("fallback to reestimation keeps the zero row and its selected parameters", {
  set.seed(6)
  x <- r_sph_car(30, c(0, 0, 1), 0.4, 2)
  prepare <- prepare_cardioid_fast_multiplier
  local_mocked_bindings(
    prepare_cardioid_fast_multiplier = function(..., control) {
      control$cardioid_fast_boundary_eps <- 1
      prepare(..., control = control)
    },
    .package = "gofmetric"
  )
  run <- function(bootstrap) {
    gof_test(
      x, "cardioid", k = 2, bootstrap = bootstrap, B = 3L, seed = 17L,
      multipliers = scripted_zero_row_multipliers(rbind(rep(1, 30), rep(0, 30), seq_len(30))),
      keep = list(bootstrap_thetas = TRUE),
      control = if (bootstrap == "fast") list(fast_multiplier_backend = "cpp")
    )
  }
  expect_warning(fallback <- run("fast"), "re-estimated bootstrap was used")
  direct <- run("reestimated")
  expect_identical(fallback$bootstrap$requested, "fast")
  expect_identical(fallback$bootstrap$used, "reestimated")
  expect_true(fallback$bootstrap$fallback)
  expect_identical(fallback$bootstrap$fallback_reason, "cardioid_rho_zero_nonidentification")
  expect_zero_row_statistics(fallback, nrow(x))
  expect_identical(fallback$bootstrap$theta_star[[2]], fallback$observed$theta_hat)
  expect_equal(fallback$bootstrap$statistics, direct$bootstrap$statistics)
  expect_identical(fallback$bootstrap$theta_star, direct$bootstrap$theta_star)
})

test_that("zero rows do not cause extra multiplier draws", {
  run <- function(seed = NULL) {
    multipliers <- scripted_zero_row_multipliers(zero_row_draws)
    generator <- multipliers$generator
    multipliers$generator <- function(n) {
      runif(n)
      generator(n)
    }
    gof_test(zero_row_sample, "normal", theta = list(mu = 0, sigma = 1),
             B = 3L, seed = seed, multipliers = multipliers)
  }
  set.seed(9L)
  runif(length(zero_row_draws))
  after_draws <- .Random.seed
  set.seed(9L)
  before <- .Random.seed
  seeded <- run(seed = 9L)
  expect_identical(.Random.seed, before)
  unseeded <- run()
  expect_identical(.Random.seed, after_draws)
  expect_identical(seeded$bootstrap, unseeded$bootstrap)
})
