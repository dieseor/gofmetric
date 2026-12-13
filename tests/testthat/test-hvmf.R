hvmf_hq_test_mu <- function(q) c(sqrt(2), 1, rep.int(0, q - 1L))
test_that("weighted HvMF H^2 MLE matches the closed-form formula", {
  x <- rbind(hyperboloid_point(0.6, -0.2), hyperboloid_point(0.8, 0.4),
             hyperboloid_point(1.0, 0.7), hyperboloid_point(0.9, -0.5))
  weights <- c(0.5, 2, 1.5, 3)
  fit <- hvmf_mle_hq(x, weights = weights)

  resultant <- colSums(x * weights)
  radius <- sqrt(-hvmf_minkowski_inner_product(resultant, resultant))
  expect_equal(fit$mu, resultant / radius, tolerance = 1e-12)
  expect_equal(fit$kappa, sum(weights) / (radius - sum(weights)), tolerance = 1e-12)
})

test_that("HvMF H^2 MLE rejects degenerate data", {
  x <- hyperboloid_point(0.75, 0.3)
  degenerate_data <- rbind(x, x, x)

  expect_error(
    hvmf_mle_hq(degenerate_data),
    "Degenerate or near-degenerate HvMF MLE"
  )
})

test_that("general HvMF MLE respects integer weights and solves all score equations", {
  q <- 10L
  set.seed(3102)
  x <- rhvmf_polar(32, mu = hvmf_hq_test_mu(q), kappa = 10)
  weights <- rep(c(1, 2), length.out = nrow(x))
  weighted <- hvmf_mle_hq(x, weights = weights)
  replicated <- hvmf_mle_hq(x[rep(seq_len(nrow(x)), weights), , drop = FALSE])

  expect_equal(weighted$mu, replicated$mu, tolerance = 1e-10)
  expect_equal(weighted$kappa, replicated$kappa, tolerance = 1e-9)

  prep <- prep_hvmf_fast(
    data = x,
    theta_hat = fit_hvmf_theta(x, null = list(type = "composite")),
    control = list(
      derivative_method = "score_mc",
      derivative_mc_size = 80L,
      derivative_mc_seed = 3103L
    )
  )
  expect_lt(
    max(abs(colSums(prep$S_obs))),
    2e-7
  )
})

test_that("H10 fast multiplier supports score Monte Carlo", {
  q <- 10L
  set.seed(3105)
  x <- rhvmf_polar(30, mu = hvmf_hq_test_mu(q), kappa = 10)
  fast <- gof_test(x, "hvmf", B = 3L, seed = 3106L,
                   control = list(
                     derivative_method = "score_mc",
                     derivative_mc_size = 100L,
                     derivative_mc_seed = 3107L
                   ))
  expect_identical(fast$bootstrap$used, "fast")
  p_values <- c(fast$inference$ks$p_value, fast$inference$cvm$p_value)
  expect_true(all(p_values >= 0 & p_values <= 1))
})

test_that("radial quantile tables widen a short bracket up to the truncation point", {
  table <- hvmf_build_radial_quantile_table(q = 2L, kappa = 2, chi = asinh(1),
                                            upper = 0.5)
  expect_gt(attr(table, "upper"), 0.5)
  expect_equal(tail(table$base, 1L), 0.999)
})

test_that("gof_test admits exact HvMF samples far from the vertex", {
  mu <- c(cosh(1), sinh(1), 0)
  # A coarse derivative grid suffices to check that the data are admitted
  run <- function(data) {
    gof_test(data, "hvmf", B = 2L, seed = 1L, statistics = "ks",
             control = list(derivative_grid_size = 129L))
  }
  set.seed(2)
  # This subset includes a point whose squared norm error exceeds 1e-12.
  x <- rhvmf_polar(300L, mu, kappa = 0.1)[1:60, ]
  expect_gt(max(abs(x[, 1L]^2 - rowSums(x[, -1L]^2) - 1)), 1e-12)
  expect_true(all(is.finite(run(x)$bootstrap$statistics$ks)))
  expect_true(all(is.finite(run(3 * x)$bootstrap$statistics$ks)))
})
