test_that("public diagnostics report the applicable score Monte Carlo settings", {
  x <- c(-2.2, -1.1, .2, .6, 1.9, 3.8)
  run <- function(...) gof_test(x, "normal", B = 2L, seed = 41L, ...)
  fast <- run(control = list(derivative_mc_size = 80L, derivative_mc_seed = 0L))
  expect_identical(fast$diagnostics$derivative_mc_size, 80L)
  expect_identical(fast$diagnostics$derivative_mc_seed, 0L)

  fixed <- run(statistics = "ks", ks_grid = list(omega_grid = 0, t_grid = .3),
               control = list(derivative_mc_size = 80L))
  expect_false("derivative_mc_seed" %in% names(fixed$diagnostics))

  simple <- run(theta = list(mu = 0, sigma = 1))
  expect_identical(simple$diagnostics$null_type, "simple")
  expect_false(any(c("derivative_mc_size", "derivative_mc_seed",
                     "bootstrap_fit_warnings",
                     "effective_bootstrap_method", "B") %in%
                       names(simple$diagnostics)))
})

test_that("public fallback omits FAST-only diagnostics and keeps its provenance", {
  x <- rbind(diag(3), -diag(3))
  expect_warning(
    fallback <- gof_test(x, "cardioid", k = 1L, B = 2L, seed = 19L),
    "cardioid_rho_zero_nonidentification")
  output <- capture.output(print(fallback))
  expect_true("Bootstrap: reestimated (B = 2, fallback from fast)" %in% output)
  expect_true(all(c("KS", "CvM") %in% sub(":.*", "", output)))
  expect_false(any(c("derivative_mc_size", "derivative_mc_seed", "vhat_method",
                     "Vhat_rcond") %in% names(fallback$diagnostics)))
})
