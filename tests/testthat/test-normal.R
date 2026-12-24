test_that("normal weighted estimators match analytic formulas", {
  fit <- function(unknown, fixed = NULL) {
    fit_normal_theta(c(0, 2), weights = c(1, 3), unknown_param = unknown,
                     null = list(type = "composite", fixed = fixed))
  }
  expect_equal(fit("mu", list(sigma = 1)), list(mu = 1.5, sigma = 1))
  expect_equal(fit("sigma", list(mu = 1)), list(mu = 1, sigma = 1))
  expect_equal(fit("both"), list(mu = 1.5, sigma = sqrt(0.75)))

  theta <- list(mu = 0, sigma = 2)
  expect_equal(fit_normal_theta(c(0, 2), null = list(type = "simple", theta = theta),
                               unknown_param = "both"), theta)
})

test_that("normal-sigma-Id MLE has the closed-form value", {
  set.seed(912)
  x <- matrix(rnorm(120), ncol = 3L)
  fit <- fit_normal_sigma_Id_theta(
    x,
    null = list(type = "composite")
  )
  expect_equal(fit$mu, colMeans(x), tolerance = 1e-14)
  expect_equal(fit$sigma^2,
               sum(rowSums(sweep(x, 2L, colMeans(x))^2)) / (nrow(x) * ncol(x)),
               tolerance = 1e-14)
})

test_that("mvnormal weighted fit agrees with replicated-data fit", {
  set.seed(1201)
  x <- mvtnorm::rmvnorm(
    n = 10,
    mean = c(0.5, -0.25, 0.75),
    sigma = matrix(c(
      1.2,
      0.2,
      0.1,
      0.2,
      0.8,
      0.15,
      0.1,
      0.15,
      0.6
    ), nrow = 3L,
                   byrow = TRUE)
  )
  weights <- c(1, 2, 1, 3, 2, 1, 2, 1, 2, 1)

  fit_weighted <- fit_mvnormal_theta(
    data = x,
    weights = weights,
    null = list(type = "composite"),
    unknown_param = "both"
  )
  x_replicated <- x[rep(seq_len(nrow(x)), times = weights), , drop = FALSE]
  fit_replicated <- fit_mvnormal_theta(
    data = x_replicated,
    null = list(type = "composite"),
    unknown_param = "both"
  )

  expect_equal(fit_weighted$mu, fit_replicated$mu, tolerance = 1e-12)
  expect_equal(
    fit_weighted$Sigma,
    fit_replicated$Sigma,
    tolerance = 1e-12
  )
})

test_that("mvnormal fast preparation uses Gaussian MLE influence correction", {
  set.seed(1203)
  x <- mvtnorm::rmvnorm(14L, c(0.3, -0.2, 0.1),
                        sigma = toeplitz(c(1, 0.2, 0.05)))
  spec <- make_mvnormal_spec("both")
  theta <- spec$fit_theta(x, null = list(type = "composite"))
  prep <- spec$fast_multiplier_prepare(
    x, theta, control = list(derivative_mc_size = 600L, derivative_mc_seed = 1204L)
  )

  centered <- sweep(x, 2L, theta$mu, "-")
  covariance_influence <- t(apply(centered, 1L, function(row) {
    vech(tcrossprod(row) - theta$Sigma)
  }))
  expect_equal(prep$S_obs, cbind(centered, covariance_influence), tolerance = 1e-12)
  expect_equal(prep$Vhat, diag(ncol(prep$S_obs)), tolerance = 1e-12)
})

test_that("Gaussian statistics and p-values are invariant to the data scale", {
  set.seed(3)
  x <- matrix(rnorm(150L), 50L) %*% matrix(c(1, .3, .2, 0, 1, .4, 0, 0, 1), 3L)
  samples <- list(mvnormal = x, normal = x[, 2L])
  for (model in names(samples)) {
    run <- function(scale) {
      gof_test(scale * samples[[model]], model, B = 19L, seed = 1L)
    }
    reference <- run(1)
    expect_identical(reference$diagnostics$derivative_mc_size,
                     if (model == "mvnormal") 10000L else 1000L)
    for (scale in c(1e-6, 1e6)) {
      scaled <- run(scale)
      for (name in c("ks", "cvm")) {
        expect_equal(scaled$inference[[name]]$observed,
                     reference$inference[[name]]$observed, tolerance = 1e-8)
        expect_identical(scaled$inference[[name]]$p_value,
                         reference$inference[[name]]$p_value)
      }
    }
  }
})

test_that("a Gaussian fit requires positive dispersion in its free directions", {
  x <- rbind(c(0, 0), c(1, 0), c(0, 1))
  expect_error(gof_test(x, "mvnormal", list(mu = c(0, 0), Sigma = diag(c(1, 0)))),
               "positive definite")
  expect_error(gof_test(rep(0.1, 5), "normal"), "strictly positive")
  expect_error(gof_test(matrix(0.1, 5, 2), "normal_sigma_Id"), "strictly positive")
  expect_error(gof_test(matrix(0.1, 5, 1), "mvnormal"), "positive definite")
  m <- list(generator = function(n) c(1, 0, 0), mean = 1, sd = 1)
  refit <- function(x, model, ...) {
    gof_test(x, model, bootstrap = "reestimated", multipliers = m, B = 1, ...)
  }
  expect_error(refit(1:3, "normal"), "replicate 1 .*positive")
  expect_error(refit(x, "mvnormal"), "replicate 1 .*positive definite")
  expect_error(refit(logistic_gaussian_ilr_to_simplex(x), "logistic_gaussian"),
               "replicate 1 .*positive definite")
  expect_silent(refit(x, "mvnormal", fixed = list(Sigma = diag(2))))
  expect_silent(gof_test(x[1:2, ], "normal_sigma_Id", B = 1, bootstrap = "reestimated"))
})
