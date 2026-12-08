# With the sample KS grid, KS and CvM requested together share one pass over the
# bootstrap samples; each statistic must equal its own separate run.
compare_joint_and_separate <- function(h0, x, ...) {
  run <- function(statistics) {
    gof_test(x, h0 = h0, statistics = statistics, B = 9L, seed = 20260837L,
             bootstrap = "reestimated",
             keep = list(bootstrap_statistics = TRUE), ...)
  }
  joint <- run(c("ks", "cvm"))
  for (s in c("ks", "cvm")) {
    alone <- run(s)
    expect_equal(joint$observed[[s]], alone$observed[[s]], tolerance = 1e-13)
    expect_equal(joint$bootstrap$statistics[[s]],
                 alone$bootstrap$statistics[[s]], tolerance = 1e-13)
    expect_equal(joint$inference[[s]], alone$inference[[s]], tolerance = 1e-13)
  }
}

test_that("joint and separate reestimated KS and CvM agree for restricted single-spiked Normal", {
  set.seed(20260838L)
  x <- rrestricted_spiked_normal(32L, c(1 / sqrt(2), 1 / sqrt(2)), lambda = 2)
  compare_joint_and_separate("restricted_spiked_normal", x)
})

test_that("joint and separate reestimated KS and CvM agree under a simple null", {
  set.seed(20260841L)
  x <- rnorm(28L, mean = 0.15, sd = 1.2)
  compare_joint_and_separate("normal", x,
                             null = list(type = "simple",
                                         theta = list(mu = 0.15, sigma = 1.2)))
})

test_that("joint and separate reestimated KS and CvM agree for Normal-sigma-Id", {
  set.seed(20260839L)
  x <- rnormal_sigma_Id(32L, c(0.2, -0.1), sigma = 1.15)
  compare_joint_and_separate("normal_sigma_Id", x)
})

test_that("joint and separate reestimated KS and CvM agree for the general multivariate Normal", {
  set.seed(20260840L)
  x <- mvtnorm::rmvnorm(30L, mean = c(0.15, -0.25),
                        sigma = matrix(c(1.1, 0.2, 0.2, 0.8), 2L))
  compare_joint_and_separate("mvnormal", x)
})
