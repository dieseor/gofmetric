test_that("the canonical uniform information is the limit in every tested dimension", {
  for (q in c(1L, 2L, 5L)) {
    expect_identical(A_q_prime(0, q), 1 / (q + 1L))
    expect_identical(dot_psi_xi(numeric(q + 1L), q), -diag(q + 1L) / (q + 1L))
    expect_equal(A_q(1e-4, q) / 1e-4, A_q_prime(0, q), tolerance = 5e-9)
  }
})

test_that("FAST uses the uniform information when the observed concentration is zero", {
  for (p in c(2L, 3L)) {
    x <- rbind(diag(p), -diag(p))
    n <- nrow(x)
    # The Exp(1) multipliers that gof_test() draws with seed = 25L
    set.seed(25L)
    weights <- matrix(rexp(3L * n), 3L, byrow = TRUE)
    dots <- tcrossprod(x)
    balls <- lapply(seq_len(n), function(i) outer(dots[i, ], dots[i, ], ">="))
    empirical <- function(probability) {
      t(vapply(balls, function(ball) drop(probability %*% ball), numeric(n)))
    }
    # First moment of the uniform law over each cap, along its center.
    moment <- if (p == 2L) sqrt(1 - dots^2) / pi else (1 - dots^2) / 4
    empirical_observed <- empirical(rep(1 / n, n))
    expected <- t(apply(weights, 1L, function(w) {
      probability <- w / sum(w)
      score <- drop(crossprod(probability, x))
      shift <- p * moment * drop(x %*% score)
      process <- sqrt(n) * (empirical(probability) - empirical_observed - shift)
      c(ks = max(abs(process)), cvm = mean(process^2))
    }))
    fast <- gof_test(x, "vmf", B = nrow(weights), seed = 25L,
                     bootstrap = "fast", distance_type = "geodesic")
    expect_identical(fast$observed$theta_hat$kappa, 0)
    expect_identical(fast$bootstrap$used, "fast")
    for (stat in c("ks", "cvm")) {
      expect_lt(max(abs(fast$bootstrap$statistics[[stat]] - expected[, stat])),
                1e-12)
    }
    # Refits reach zero concentration only with balanced weights
    refit <- function(w) {
      make_vmf_spec("geodesic")$fit_theta(x, w / mean(w),
                                          list(type = "composite"), list())
    }
    expect_equal(refit(rep(1, n))$kappa, 0)
    expect_gt(refit(seq_len(n))$kappa, 0)
  }
})

test_that("vMF profiles and canonical derivatives saturate before transforming radii", {
  for (metric in c("geodesic", "chordal")) {
    diameter <- if (metric == "geodesic") pi else 2
    radii <- c(diameter - 0.1, diameter, diameter + 0.1, 2 * diameter, Inf)
    for (q in c(2L, 4L)) {
      omega <- c(1, rep(0, q))
      mu <- c(0, 1, rep(0, q - 1))
      profile <- profile_vmf(omega, mu, 3, radii, metric)
      expect_true(profile[1L] < 1)
      expect_identical(profile[-1L], rep(1, 4))
      value <- vmf_profile_and_deriv_xi(omega, 3 * mu, radii, metric)
      expect_identical(value$F[-1L], rep(1, 4))
      expect_identical(value$derivative[-1L, ], matrix(0, 4, q + 1L))
    }
  }
})
