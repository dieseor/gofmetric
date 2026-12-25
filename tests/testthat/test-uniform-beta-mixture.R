test_that("uniform-beta densities and both pole profiles handle shapes below one", {
  log_density <- uniform_beta_mixture_log_density_y(
    y = c(0, 1),
    weight_uniform = 0.2,
    alpha = 0.4,
    beta = 2.5
  )

  expect_true(all(is.finite(log_density)))

  mu <- c(0, 0, 1)
  radii <- c(0, .1, .7, pi - .001, pi)
  theta <- list(mu = mu, weight_uniform = .25, alpha = .10, beta = .15)
  spec <- make_uniform_beta_mixture_spec("geodesic")
  y <- (cos(radii) + 1) / 2
  axial <- .25 * (1 - y) + .75 * pbeta(y, .10, .15, lower.tail = FALSE)
  # Profile of the second of two refits
  other <- list(mu = c(1, 0, 0), weight_uniform = .5, alpha = 2, beta = 3)
  profiles <- spec$profiles(list(other, theta), list(profile_quad_n = 100L))
  expect_equal(drop(profiles(mu, radii, 2L)), axial, tolerance = 1e-14)
  opposite <- (1 - cos(radii)) / 2
  axial <- .25 * opposite + .75 * pbeta(opposite, .10, .15)
  expect_equal(drop(profiles(-mu, radii, 2L)), axial, tolerance = 1e-14)
})

test_that("the uniform-beta FAST guard keeps its inclusive shape threshold", {
  spec <- make_uniform_beta_mixture_spec(distance_type = "geodesic")
  theta <- list(
    mu = c(0, 0, 1),
    weight_uniform = 0.2,
    alpha = 1,
    beta = 1.4
  )
  reason <- "uniform_beta_mixture_shape_nonregular"
  expect_identical(spec$fast_multiplier_fallback(theta), reason)
  theta$alpha <- 1.125
  expect_null(spec$fast_multiplier_fallback(theta))
})

test_that("final estimates at computational bounds warn", {
  names <- c("weight_uniform", "alpha", "beta")
  expect_warning(warn_weight_shape_bounds(c(0.5, 1000, 2), names, 0.05),
                 "alpha has reached the numerical upper bound of 1000")
  expect_warning(warn_weight_shape_bounds(c(0.01, 2, 2), names, 0.05),
                 "weight_uniform has reached the numerical lower bound of 0.01")
  expect_silent(warn_weight_shape_bounds(c(0.5, 2, 2), names, 0.05))
})

test_that("the uniform-beta FAST bootstrap runs without fallback in a regular case", {
  set.seed(42L)
  x <- sample_uniform_beta_mixture(150L, c(0, 0, 1), weight_uniform = 0.3,
                                   alpha = 4, beta = 2)
  fit <- gof_test(x, "uniform_beta_mixture", B = 5L, seed = 7L)
  expect_identical(fit$bootstrap$used, "fast")
  expect_true(is.na(fit$bootstrap$fallback_reason))
  for (stat in c("ks", "cvm")) {
    expect_true(all(is.finite(fit$bootstrap$statistics[[stat]])))
    expect_true(fit$inference[[stat]]$p_value >= 0 &&
                  fit$inference[[stat]]$p_value <= 1)
  }
})
