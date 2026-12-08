test_that("fast bootstrap p-values are calibrated under a composite null", {
  skip_on_cran()
  # With B = 39, 0.1 and 0.5 are on the p-value grid. The bounds allow for
  # finite-sample and Monte Carlo variation in 200 samples of size 100.
  set.seed(1)
  p <- t(vapply(seq_len(200L), function(m) {
    x <- rnorm(100L, 2, 3)
    fit <- gof_test(x, "normal", B = 39L, seed = m)
    c(fit$inference$ks$p_value, fit$inference$cvm$p_value)
  }, numeric(2L)))
  half <- colMeans(p <= 0.5)
  expect_true(all(half > 0.36 & half < 0.72))
  expect_true(all(colMeans(p <= 0.1) < 0.25))
})
