test_that("the vMF cap integral handles small and full balls in either metric", {
  direction <- c(1, 0, 0)
  kappa <- 5
  angle <- c(0, 1e-8, 0.7, pi)
  expected <- expm1(-2 * kappa * sin(angle / 2)^2) / expm1(-2 * kappa)
  for (metric in c("geodesic", "chordal")) {
    radii <- if (metric == "geodesic") angle else 2 * sin(angle / 2)
    result <- theoretical_distance_profile_vmf(direction, direction, kappa, radii, metric)
    expect_identical(result[c(1L, 4L)], c(0, 1))
    expect_equal(result[2:3] / expected[2:3], c(1, 1), tolerance = 1e-12)
  }
})
