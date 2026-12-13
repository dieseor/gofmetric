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

test_that("normal and one-dimensional mvnormal agree on a simple null", {
  x <- c(-1.3, -0.8, -0.1, 0.2, 0.5, 0.9, 1.4, 1.7)
  normal <- gof_test(x, "normal", theta = list(mu = 0, sigma = 1),
                     bootstrap = "reestimated", statistics = "ks", B = 9,
                     seed = 12)
  mvnormal <- gof_test(matrix(x, ncol = 1), "mvnormal",
                       theta = list(mu = 0, Sigma = matrix(1, 1, 1)),
                       bootstrap = "reestimated", statistics = "ks", B = 9,
                       seed = 12)
  expect_equal(normal$inference$ks$observed, mvnormal$inference$ks$observed,
               tolerance = 1e-7)
  expect_true(is.finite(normal$inference$ks$p_value))
  expect_true(is.finite(mvnormal$inference$ks$p_value))
  expect_equal(normal$inference$ks$p_value, mvnormal$inference$ks$p_value)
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

test_that("normal-sigma-Id score agrees with numerical likelihood derivatives", {
  x <- matrix(c(0.3, -1.2, 0.7), nrow = 1L)
  theta <- normalize_normal_sigma_Id_theta(list(
    mu = c(0.2, -0.4, 0.1),
    sigma = 1.3
  ))
  analytic <- restricted_gaussian_score(x, normal_sigma_Id_gaussian(theta))
  par <- c(theta$mu, theta$sigma)
  objective <- function(p) gaussian_mean_loglik(
    x, normalize_normal_sigma_Id_theta(list(mu = p[1:3], sigma = p[[4L]])))
  h <- 1e-6
  numeric <- vapply(seq_along(par), function(j) {
    plus <- minus <- par
    plus[[j]] <- plus[[j]] + h
    minus[[j]] <- minus[[j]] - h
    (objective(plus) - objective(minus)) / (2 * h)
  }, numeric(1L))
  expect_equal(
    as.numeric(analytic),
    numeric,
    tolerance = 1e-6
  )
})

test_that("normal-sigma-Id has the exact Fisher information and Gaussian profile", {
  theta <- normalize_normal_sigma_Id_theta(list(
    mu = c(0.2, -0.3),
    sigma = 1.4
  ))
  g <- normal_sigma_Id_gaussian(theta)
  expected <- restricted_gaussian_information(g)
  expect_equal(unname(expected),
               diag(c(1, 1, 4) / theta$sigma^2), tolerance = 1e-14)
  spherical <- make_normal_sigma_Id_spec()
  general <- make_mvnormal_spec("both")
  t_values <- c(0.2, 0.8, 1.7)
  expect_equal(
    spherical$profile_eval(c(-0.4, 0.5), t_values, theta),
    general$profile_eval(c(-0.4, 0.5), t_values, normalize_mvnormal_theta(
      list(mu = theta$mu, Sigma = diag(theta$sigma^2, 2L)))),
    tolerance = 1e-12
  )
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
  expect_equal(dim(prep$Psi_aux), c(600L, ncol(prep$S_obs)))
})

test_that("mvnormal auto and default derivative selection use score_mc", {
  set.seed(8127)
  x <- mvtnorm::rmvnorm(10L, c(0, 0), diag(2L))
  run <- function(control) gof_test(x, "mvnormal", B = 3L, seed = 8128L,
                                    control = control)
  for (control in list(list(), list(derivative_method = "auto"),
                       list(derivative_method = "score_mc",
                            derivative_mc_size = 100L))) {
    expect_identical(run(control)$diagnostics$derivative_mc_size,
                     control$derivative_mc_size %||% 10000L)
  }
})

test_that("Gaussian statistics and p-values are invariant to the data scale", {
  set.seed(3)
  x <- matrix(rnorm(150L), 50L) %*% matrix(c(1, .3, .2, 0, 1, .4, 0, 0, 1), 3L)
  for (h0 in c("mvnormal", "normal_sigma_Id")) {
    run <- function(scale) gof_test(scale * x, h0, B = 19L, seed = 1L)$inference
    reference <- run(1)
    for (scale in c(1e-6, 1e6)) {
      scaled <- run(scale)
      for (name in c("ks", "cvm")) {
        expect_equal(scaled[[name]]$observed, reference[[name]]$observed,
                     tolerance = 1e-8)
        expect_identical(scaled[[name]]$p_value, reference[[name]]$p_value)
      }
    }
  }
})
