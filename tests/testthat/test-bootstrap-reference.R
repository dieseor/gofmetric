test_that("normal KS and CvM agree with direct multiplier calculations", {
  x <- c(-1, -0.5, 0, 0.5, 2)
  weights <- rbind(
    c(4, 1, 2, 1, 2),
    c(1, 1, 1, 1, 6),
    c(1, 1, 6, 1, 1),
    c(1, 2, 1, 4, 2),
    c(6, 1, 1, 1, 1)
  )
  n <- length(x)
  B <- nrow(weights)
  radii <- abs(outer(x, x, "-"))
  balls <- lapply(seq_along(x), function(i) outer(radii[i, ], radii[i, ], "<="))
  empirical <- function(probabilities) {
    t(vapply(balls, function(ball) drop(probabilities %*% ball), numeric(n)))
  }
  normal_profile <- function(mu) pnorm(x + radii - mu) - pnorm(x - radii - mu)
  statistics <- function(process) c(ks = max(abs(process)),
                                    cvm = mean(process^2))
  empirical_observed <- empirical(rep(1 / n, n))

  set.seed(173L)
  aux <- rnorm(64L, mean(x), 1)
  score <- aux - mean(x)
  # Empirical derivative divided by the auxiliary score second moment.
  correction <- t(vapply(seq_along(x), function(i) {
    inside <- outer(abs(aux - x[i]), radii[i, ], "<=")
    colSums(inside * score) / sum(score^2)
  }, numeric(n)))

  for (scenario in c("simple", "reestimated", "fast")) {
    simple <- scenario == "simple"
    method <- if (simple) "reestimated" else scenario
    mu <- if (simple) 0 else mean(x)
    profile <- normal_profile(mu)
    observed_process <- sqrt(n) * (empirical_observed - profile)
    observed <- statistics(observed_process)
    replicates <- t(apply(weights, 1L, function(w) {
      probabilities <- w / sum(w)
      mu_star <- sum(probabilities * x)
      shift <- switch(
        scenario,
        simple = 0,
        reestimated = normal_profile(mu_star) - profile,
        fast = correction * (mu_star - mu)
      )
      statistics(sqrt(n) *
                 (empirical(probabilities) - empirical_observed - shift))
    }))

    draw <- 0L
    fit <- gof_test(
      x, "normal", bootstrap = method, B = B, alpha = 0.5, seed = 41L,
      null = if (simple) list(type = "simple", theta = list(mu = 0, sigma = 1))
             else list(type = "composite", fixed = list(sigma = 1)),
      multipliers = list(mean = 1, sd = 1, generator = function(n) {
        draw <<- draw + 1L
        weights[draw, ]
      }),
      control = if (method == "fast") list(derivative_mc_size = 64L,
                                           derivative_mc_seed = 173L),
      keep = list(observed_profiles = method == "reestimated",
                  bootstrap_statistics = TRUE)
    )

    expect_identical(fit$bootstrap$used, method)
    if (method == "reestimated") {
      cvm <- fit$observed$cvm
      rebuilt_process <-
        sqrt(n) * (cvm$empirical_profile - cvm$theoretical_profile)
      expect_lt(max(abs(rebuilt_process - observed_process)), 1e-12)
    }
    for (stat in names(observed)) {
      expect_lt(abs(fit$inference[[stat]]$observed - observed[[stat]]), 1e-12)
      actual <- fit$bootstrap$statistics[[stat]]
      expect_length(actual, B)
      expect_lt(max(abs(actual - replicates[, stat])), 1e-12)
      p <- (1 + sum(replicates[, stat] >= observed[[stat]])) / (B + 1)
      expect_identical(fit$inference[[stat]]$p_value, p)
      expect_identical(fit$inference[[stat]]$reject, p <= 0.5)
    }
  }
})

test_that("bootstrap inference counts ties and rejects at the inclusive cutoff", {
  inference <- inference_summary(
    c(ks = 1, cvm = 2),
    list(ks = c(0.5, 1, 1.5), cvm = c(0.5, 1, 1.5)),
    alpha = 1 / 4
  )

  expect_identical(inference$ks$p_value, 3 / 4)
  expect_false(inference$ks$reject)
  expect_identical(inference$cvm$p_value, 1 / 4)
  expect_true(inference$cvm$reject)
})

test_that("fixed-grid vMF KS agrees with direct cap and multiplier calculations", {
  x <- rbind(diag(3), -diag(3))
  n <- nrow(x)
  mu <- c(0, 0, 1)
  kappa <- 2
  centers <- rbind(mu, -mu)
  radii <- acos(c(0.7, 0.1, -0.5))
  weights <- rbind(c(1, 2, 4, 3, 5, 1), c(5, 1, 1, 9, 1, 2),
                   c(2, 3, 1, 2, 2, 3))
  B <- nrow(weights)

  # In S^2, mu'X has density proportional to exp(kappa * z) on [-1, 1].
  z <- x[, 3L]
  cutoffs <- cos(radii)
  north <- outer(z, cutoffs, ">=")
  south <- outer(z, -cutoffs, "<=")
  caps <- cbind(north, south)
  mass <- exp(kappa) - exp(-kappa)
  profile <- c(exp(kappa) - exp(kappa * cutoffs),
               exp(-kappa * cutoffs) - exp(-kappa)) / mass
  empirical <- colMeans(caps)
  observed <- sqrt(n) * max(abs(empirical - profile))
  weighted <- (weights / rowSums(weights)) %*% caps
  replicates <- sqrt(n) * apply(abs(sweep(weighted, 2L, empirical)), 1L, max)

  draw <- 0L
  fit <- gof_test(
    x, "vmf", theta = list(mu = mu, kappa = kappa), statistics = "ks",
    distance_type = "geodesic", ks_grid = list(omega_grid = centers, t_grid = radii),
    B = B, seed = 41L, multipliers = list(mean = 1, sd = 1, generator = function(n) {
      draw <<- draw + 1L
      weights[draw, ]
    })
  )

  expect_identical(fit$bootstrap$used, "reestimated")
  expect_equal(fit$inference$ks$observed, observed, tolerance = 1e-10)
  expect_equal(fit$bootstrap$statistics$ks, replicates, tolerance = 1e-12)
  expect_identical(fit$inference$ks$p_value, (1 + sum(replicates >= observed)) / (B + 1))
})
