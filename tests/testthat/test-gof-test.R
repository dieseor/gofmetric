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

  slow <- gof_test(x, h0 = "normal", bootstrap = "reestimated", B = 19, seed = 7)
  direct <- multiplier_bootstrap_normal(
    x, null = list(type = "composite"), unknown_param = "both", B = 19, seed = 7,
    bootstrap_method = "reestimated"
  )
  expect_identical(slow$inference, direct$inference)
})

test_that("gof_test uses theta for a simple null and passes model arguments on", {
  theta <- list(mu = 0, sigma = 1)
  simple <- gof_test(x, h0 = "normal", theta = theta, B = 19, seed = 3)
  direct <- multiplier_bootstrap_normal(
    x, null = list(type = "simple", theta = theta), B = 19, seed = 3, bootstrap_method = "reestimated"
  )
  expect_identical(simple$observed, direct$observed)
  expect_identical(simple$inference, direct$inference)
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
})

test_that("gof_test() is the only export and dispatches to every model", {
  models <- c("normal", "mvnormal", "restricted_spiked_normal", "normal_sigma_Id",
              "vmf", "vmf_fixed_kappa", "hvmf", "logistic_gaussian",
              "logistic_gaussian_ar1", "cardioid", "small_circle",
              "uniform_beta_mixture", "sunspots_joint_time_space")
  expect_identical(getNamespaceExports("gofmetric"), "gof_test")
  expect_setequal(gof_test_families(), models)
  expect_true(all(sapply(paste0("multiplier_bootstrap_", models), exists,
                         envir = asNamespace("gofmetric"))))
})

test_that("the software citation follows DESCRIPTION", {
  entries <- citation("gofmetric")
  expect_length(entries, 2L)
  expect_match(entries[[1L]]$note, as.character(packageVersion("gofmetric")),
               fixed = TRUE)
  expect_length(entries[[2L]]$author, 3L)
})

test_that("normal and one-dimensional mvnormal agree on a simple null", {
  x <- c(-1.3, -0.8, -0.1, 0.2, 0.5, 0.9, 1.4, 1.7)
  normal <- gof_test(x, "normal", theta = list(mu = 0, sigma = 1),
                     bootstrap = "reestimated", statistics = "ks", B = 9, seed = 12)
  mvnormal <- gof_test(matrix(x, ncol = 1), "mvnormal",
                       theta = list(mu = 0, Sigma = matrix(1, 1, 1)),
                       bootstrap = "reestimated", statistics = "ks", B = 9, seed = 12)
  expect_equal(normal$observed$ks$statistic, mvnormal$observed$ks$statistic,
               tolerance = 1e-7)
  expect_true(is.finite(normal$inference$ks$p_value))
  expect_true(is.finite(mvnormal$inference$ks$p_value))
  expect_equal(normal$inference$ks$p_value, mvnormal$inference$ks$p_value)
})
