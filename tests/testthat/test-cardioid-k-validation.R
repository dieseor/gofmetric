test_that("cardioid wrapper validates k without truncating it", {
  set.seed(1)
  x <- r_sph_car(6L, mu = c(0, 0, 1), rho = 0.25, k = 2L)
  run <- function(k) multiplier_bootstrap_cardioid(
    x,
    k = k,
    null = list(type = "simple", theta = list(mu = c(0, 0, 1), rho = 0.25)),
    statistics = "ks",
    B = 1L,
    seed = 1L
  )

  expect_no_error(run(2))
  expect_no_error(run(2L))
  expect_no_error(run(2.0))
  expect_error(run(2.7), "`k` must be a positive integer")
})
