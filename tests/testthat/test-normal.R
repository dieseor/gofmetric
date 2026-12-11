test_that("normal weighted estimators match analytic formulas", {
  x <- c(0, 2)
  weights <- c(1, 3)

  spec_mu <- make_normal_spec(unknown_param = "mu")
  theta_mu <- spec_mu$fit_theta(
    data = x,
    weights = weights,
    null = list(type = "composite", fixed = list(sigma = 1)),
    control = list()
  )
  expect_equal(theta_mu$mu, 1.5, tolerance = 1e-12)
  expect_equal(theta_mu$sigma, 1, tolerance = 1e-12)

  spec_sigma <- make_normal_spec(unknown_param = "sigma")
  theta_sigma <- spec_sigma$fit_theta(
    data = x,
    weights = weights,
    null = list(type = "composite", fixed = list(mu = 1)),
    control = list()
  )
  expect_equal(theta_sigma$mu, 1, tolerance = 1e-12)
  expect_equal(theta_sigma$sigma, 1, tolerance = 1e-12)

  spec_both <- make_normal_spec(unknown_param = "both")
  theta_both <- spec_both$fit_theta(
    data = x,
    weights = weights,
    null = list(type = "composite"),
    control = list()
  )
  expect_equal(theta_both$mu, 1.5, tolerance = 1e-12)
  expect_equal(theta_both$sigma, sqrt(0.75), tolerance = 1e-12)

  theta_simple <- spec_both$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "simple", theta = list(mu = 0, sigma = 2)),
    control = list()
  )
  expect_equal(theta_simple$mu, 0, tolerance = 1e-12)
  expect_equal(
    theta_simple$sigma,
    2,
    tolerance = 1e-12
  )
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
  analytic <- normal_sigma_Id_score_matrix(x, theta)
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

test_that("normal-sigma-Id Fisher equals score covariance and reuses the Gaussian profile", {
  set.seed(913)
  theta <- normalize_normal_sigma_Id_theta(list(
    mu = c(0.2, -0.3),
    sigma = 1.4
  ))
  x <- rnormal_sigma_Id(30000L, theta$mu, theta$sigma)
  expected <- normal_sigma_Id_fisher_information(theta)
  expect_equal(unname(cov(normal_sigma_Id_score_matrix(x, theta))), unname(expected),
               tolerance = 0.05)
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

test_that("normal-sigma-Id fast multiplier uses score MC and the analytic Fisher", {
  set.seed(914)
  x <- rnormal_sigma_Id(25L, c(0.1, -0.2), 1.1)
  fit <- gof_test(
    h0 = "normal_sigma_Id", data = x, null = list(type = "composite"),
    statistics = c("ks", "cvm"),
    B = 19L,
    keep = list(bootstrap_statistics = FALSE),
    control = list(derivative_mc_size = 1000L, derivative_mc_seed = 22L),
    bootstrap = "fast")
  expect_identical(fit$diagnostics$derivative_mc_size, 1000L)
  expect_identical(fit$diagnostics$vhat_method,
                   "normal_sigma_Id_analytic_fisher")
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
  x <- mvtnorm::rmvnorm(
    n = 14,
    mean = c(0.3, -0.2, 0.1),
    sigma = matrix(c(
      1.1,
      0.20,
      0.05,
      0.20,
      0.9,
      0.10,
      0.05,
      0.10,
      0.7
    ),
                   nrow = 3L, byrow = TRUE)
  )

  spec <- make_mvnormal_spec(unknown_param = "both")
  theta_hat <- spec$fit_theta(
    data = x,
    weights = NULL,
    null = list(type = "composite"),
    control = list()
  )
  # KS and CvM share the sample preparation
  ks_prep <- prep_sample_obs(
    x,
    build_sample_omega_grid(spec, x),
    spec,
    theta_hat,
    control = list(),
    light = TRUE,
    keep_profiles = FALSE,
    n_cores = 1L
  )
  prep <- spec$fast_multiplier_prepare(
    spec = spec,
    data = x,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = ks_prep,
    control = list(
      derivative_mc_size = 600L,
      derivative_mc_seed = 1204L
    )
  )

  d <- length(theta_hat$mu)
  p_sigma <- d * (d + 1L) / 2L
  centered_obs <- sweep(normalize_mvnormal_data(x), 2L, theta_hat$mu, FUN = "-")
  expected_if <- cbind(
    centered_obs,
    t(vapply(seq_len(nrow(centered_obs)), function(i) {
      rr <- centered_obs[i, , drop = FALSE]
      vech(crossprod(rr) - theta_hat$Sigma)
    }, numeric(p_sigma)))
  )

  expect_identical(prep$vhat_method,
                   "fitted_gaussian_influence_reparameterization")
  expect_equal(dim(prep$S_obs), c(nrow(x), d + p_sigma))
  expect_equal(dim(prep$Psi_aux), c(600, d + p_sigma))
  expect_equal(dim(prep$Vhat), c(d + p_sigma, d + p_sigma))
  expect_equal(dim(prep$D$aux_order_matrix), c(nrow(x), 600L))
  expect_equal(prep$S_obs, expected_if, tolerance = 1e-12)
  expect_equal(prep$Vhat, diag(d + p_sigma), tolerance = 1e-12)
  expect_lt(prep$vhat_diagnostics$score_mean_aux_norm, 0.35)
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
