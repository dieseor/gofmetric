test_that("custom draws scale the process for simple, reestimated and fast nulls", {
  x <- c(-1.6, -0.5, 0.12, 0.72, 1.85)
  distributions <- list(
    list(generator = function(n) rgamma(n, shape = 4, scale = 3),
         mean = 12, sd = 6, name = "Gamma"),
    list(generator = function(n) 4 * (runif(n) < 0.25),
         mean = 1, sd = sqrt(3), name = "Scaled Bernoulli")
  )
  for (m in distributions) {
    ratio <- m$mean / m$sd
    for (mode in c("simple", "reestimated", "fast")) {
      run <- function(multipliers) {
        gof_test(x, "normal", B = 9L, seed = 12L, multipliers = multipliers,
                 null = if (mode == "simple") {
                   list(type = "simple", theta = list(mu = 0, sigma = 1))
                 } else list(type = "composite", fixed = list(sigma = 1)),
                 bootstrap = if (mode == "fast") "fast" else "reestimated",
                 control = if (mode == "fast") {
                   list(derivative_mc_size = 30L, derivative_mc_seed = 11L)
                 })
      }
      scaled <- run(m)
      unit <- run(modifyList(m, list(sd = m$mean)))
      expect_equal(scaled$bootstrap$statistics$ks,
                   ratio * unit$bootstrap$statistics$ks)
      expect_equal(scaled$bootstrap$statistics$cvm,
                   ratio^2 * unit$bootstrap$statistics$cvm)
      expect_identical(scaled$bootstrap$multiplier, m[c("name", "mean", "sd")])
    }
  }
})

test_that("all-zero draws represent the zero measure without extra draws", {
  x <- c(-1.6, -0.5, 0.12, 0.72, 1.85)
  n <- length(x)
  for (mode in c("simple", "reestimated", "fast")) {
    set.seed(9L)
    runif(3L * n)
    after_draws <- .Random.seed
    set.seed(9L)
    draws <- 0L
    fit <- gof_test(
      x, "normal", null = if (mode == "simple") {
        list(type = "simple", theta = list(mu = 0, sigma = 1))
      } else list(type = "composite", fixed = list(sigma = 1)),
      bootstrap = if (mode == "fast") "fast" else "reestimated", B = 3L,
      keep = list(bootstrap_thetas = TRUE),
      control = if (mode == "fast") {
        list(derivative_mc_size = 30L, derivative_mc_seed = 11L)
      },
      multipliers = list(generator = function(n) {
        draws <<- draws + 1L
        w <- runif(n)
        if (draws == 2L) rep(0, n) else w
      }, mean = 5, sd = 4)
    )
    expect_identical(draws, 3L)
    expect_identical(.Random.seed, after_draws)
    expect_equal(fit$bootstrap$statistics$ks[2L], (5 / 4) * sqrt(n))
    expect_equal(fit$bootstrap$statistics$cvm[2L],
                 (5 / 4)^2 * sum((seq_len(n) / n)^2))
    if (mode == "reestimated") {
      expect_identical(fit$bootstrap$theta_star[[2L]], fit$observed$theta_hat)
    }
  }
})

test_that("unrepresentable multiplier weights or scale fail explicitly", {
  run <- function(generator, mean = 1, sd = 1) {
    gof_test(1:5, "normal", B = 2L, seed = 1L,
             multipliers = list(generator = generator, mean = mean, sd = sd))
  }
  expect_error(run(function(n) c(5e-324, rep(0, n - 1L))), "rescale the generator")
  expect_error(run(function(n) rep(Inf, n)), "finite nonnegative")
  expect_error(run(function(n) rep(-1, n)), "finite nonnegative")
  expect_error(run(rexp, 1e308, 1e-308), "must be positive and finite")
  # On platforms without extended precision, rowMeans may overflow even
  # when each draw and its mathematical mean are representable.
  huge <- rep(1e308, 5L)
  if (is.infinite(rowMeans(rbind(huge, huge))[[1L]])) {
    expect_error(run(function(n) huge), "rescale the generator")
  }
})
