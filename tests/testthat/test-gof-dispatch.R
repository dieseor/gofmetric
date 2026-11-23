library(gofmetric)

set.seed(41)
x <- rnorm(30)

test_that("gof_test gives the same result as the model wrapper", {
  fast <- gof_test(x, h0 = "normal", B = 49, seed = 7)
  direct <- multiplier_bootstrap_normal(
    x, null = list(type = "composite"), unknown_param = "both", B = 49, seed = 7,
    bootstrap_method = "fast_multiplier",
    keep = list(observed_process = FALSE, bootstrap_statistics = TRUE, bootstrap_thetas = FALSE)
  )
  expect_identical(fast$inference, direct$inference)
  expect_identical(fast$bootstrap[names(direct$bootstrap)], direct$bootstrap)

  keep <- list(bootstrap_thetas = TRUE)
  multipliers <- list(generator = function(n) rgamma(n, shape = 2),
                      mean = 2, sd = sqrt(2), name = "Gamma(2, 1)")
  slow <- gof_test(x, h0 = "normal", bootstrap = "reestimated", B = 19, seed = 7,
                   keep = keep, multipliers = multipliers)
  direct <- multiplier_bootstrap_normal(
    x, null = list(type = "composite"), unknown_param = "both", B = 19, seed = 7,
    bootstrap_method = "reestimated", keep = keep, multipliers = multipliers
  )
  expect_identical(slow$inference, direct$inference)
  expect_identical(slow$bootstrap[names(direct$bootstrap)], direct$bootstrap)
  expect_length(slow$bootstrap$theta_star, 19)
  expect_identical(slow$bootstrap$multiplier$name, "Gamma(2, 1)")
})

test_that("gof_test uses theta for a simple null and passes model arguments on", {
  theta <- list(mu = 0, sigma = 1)
  simple <- gof_test(x, h0 = "normal", theta = theta, B = 19, seed = 3)
  direct <- multiplier_bootstrap_normal(
    x, null = list(type = "simple", theta = theta), B = 19, seed = 3, bootstrap_method = "reestimated"
  )
  expect_identical(simple$observed, direct$observed)
  expect_identical(simple$inference, direct$inference)
  expect_identical(simple$bootstrap[names(direct$bootstrap)], direct$bootstrap)
  expect_identical(simple$bootstrap$requested, "reestimated")
  expect_identical(simple$bootstrap$used, "reestimated")
  expect_false(simple$bootstrap$fallback)
  expect_true(is.na(simple$bootstrap$fallback_reason))
  expect_identical(simple$diagnostics$effective_bootstrap_method, "reestimated")
  expect_error(gof_test(x, h0 = "normal", theta = theta, bootstrap = "fast"),
               "only implemented for composite nulls.*standard multiplier bootstrap")
  mu_only <- gof_test(x, h0 = "normal", unknown_param = "mu",
                      null = list(type = "composite", fixed = list(sigma = 1)), B = 19, seed = 3)
  expect_true(is.finite(mu_only$inference$ks$p_value))
})

test_that("gof_test resolves the advanced null and method before applying defaults", {
  theta <- list(mu = 0, sigma = 1)
  null <- list(type = "simple", theta = theta)
  simple <- gof_test(x, "normal", theta = theta, B = 3, seed = 7)
  advanced <- gof_test(x, "normal", null = null, B = 3, seed = 7)
  expect_identical(advanced$inference, simple$inference)
  expect_identical(advanced$bootstrap, simple$bootstrap)

  slow <- gof_test(x, "normal", bootstrap_method = "reestimated", B = 3, seed = 7)
  public <- gof_test(x, "normal", bootstrap = "reestimated", B = 3, seed = 7)
  expect_identical(slow$observed, public$observed)
  expect_identical(slow$bootstrap, public$bootstrap)
  expect_identical(slow$bootstrap$requested, "reestimated")
  expect_false(slow$bootstrap$fallback)
  discarded <- gof_test(x, "normal", B = 3, seed = 7,
                        keep = list(observed_process = FALSE, bootstrap_statistics = FALSE))
  expect_null(discarded$bootstrap$statistics)

  fast <- gof_test(x, "normal", bootstrap = "fast", bootstrap_method = "fast_multiplier",
                   B = 3, seed = 7)
  expect_identical(fast$bootstrap$used, "fast")
  expect_identical(gof_test(x, "normal", bootstrap_method = "fast_multiplier",
                            B = 3, seed = 7)$bootstrap, fast$bootstrap)
  expect_error(gof_test(x, "normal", theta = theta, null = null), "either.*theta.*null")
  expect_error(gof_test(x, "normal", null = null, null = list(type = "composite")),
               "at most once")
  expect_error(gof_test(x, "normal", bootstrap_method = "fast_multiplier",
                        bootstrap_method = "reestimated"), "at most once")
  expect_error(gof_test(x, "normal", bootstrap = "fast", bootstrap_method = "reestimated"),
               "specify different methods")
  expect_error(gof_test(x, "normal", bootstrap = "reestimated", bootstrap_method = "fast_multiplier"),
               "specify different methods")
  expect_error(gof_test(x, "normal", null = null, bootstrap_method = "fast_multiplier"),
               "only implemented for composite nulls")
})

test_that("gof_test rejects unknown null families", {
  expect_error(gof_test(x, h0 = "not_a_model"), "must be one of")
  expect_error(gof_test(x), "must be one of")
})

test_that("gof_test reports which bootstrap was used", {
  fast <- gof_test(x, h0 = "normal", B = 19, seed = 5)
  expect_identical(fast$bootstrap$requested, "fast")
  expect_identical(fast$bootstrap$used, "fast")
  expect_false(fast$bootstrap$fallback)

  slow <- gof_test(x, h0 = "normal", bootstrap = "reestimated", B = 19, seed = 5)
  expect_identical(slow$bootstrap$used, "reestimated")
  expect_false(slow$bootstrap$fallback)

  set.seed(6)
  y <- gofmetric:::r_sph_car(30, c(0, 0, 1), 0.4, 2)
  expect_warning(
    forced <- gof_test(y, h0 = "cardioid", k = 2, B = 9, seed = 7,
                       control = list(cardioid_fast_boundary_eps = 1)),
    "re-estimated bootstrap was used"
  )
  expect_identical(forced$bootstrap$used, "reestimated")
  expect_true(forced$bootstrap$fallback)
  expect_identical(forced$bootstrap$fallback_reason, "cardioid_rho_zero_nonidentification")
  direct <- multiplier_bootstrap_cardioid(
    y, null = list(type = "composite"), k = 2, B = 9, seed = 7,
    bootstrap_method = "fast_multiplier", control = list(cardioid_fast_boundary_eps = 1),
    keep = list(observed_process = FALSE, bootstrap_statistics = TRUE, bootstrap_thetas = FALSE)
  )
  expect_identical(forced$inference, direct$inference)
  expect_identical(forced$bootstrap[names(direct$bootstrap)], direct$bootstrap)
})

test_that("parallel reestimated bootstrap reports chunk progress", {
  skip_on_os("windows")
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  progress <- capture.output(
    fit <- gof_test(
      x, "normal", theta = list(mu = 0, sigma = 1),
      bootstrap = "reestimated", statistics = "ks", B = 4,
      n_cores = 2, seed = 23,
      control = list(progress_bar = TRUE, progress_label = "reestimated test",
                     reestimated_bootstrap_chunk_size = 1L)
    ),
    type = "message"
  )
  expect_match(paste(progress, collapse = "\n"), "[reestimated test]", fixed = TRUE)
  expect_true(is.finite(fit$inference$ks$p_value))
  expect_identical(fit$bootstrap$used, "reestimated")
})

test_that("fast bootstrap reports chunk progress", {
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  progress <- capture.output(
    fit <- gof_test(
      x, "normal", bootstrap = "fast", statistics = "ks", B = 2,
      seed = 24,
      control = list(progress_bar = TRUE, progress_label = "fast test",
                     fast_bootstrap_chunk_size = 1L)
    ),
    type = "message"
  )
  expect_match(paste(progress, collapse = "\n"), "[fast test]", fixed = TRUE)
  expect_true(is.finite(fit$inference$ks$p_value))
  expect_identical(fit$bootstrap$used, "fast")
})
