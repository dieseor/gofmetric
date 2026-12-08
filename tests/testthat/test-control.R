test_that("the public KS grid has exact names and a single mode", {
  x <- c(-2, -1, 0, 1, 2)
  run <- function(grid) {
    gof_test(x, "normal", theta = list(mu = 0, sigma = 1), statistics = "ks",
             ks_grid = grid, B = 2L, seed = 41L)
  }
  mode <- "sample_points_unique_distances"
  expect_error(run(list(mode = mode, omega_grid = 0)),
               "does not use.*omega_grid")
  expect_error(run(list(mode = mode, t_grid = .5)), "does not use.*t_grid")
  expect_error(run(list(mode = mode, t_grdi = .5)), "Unknown name.*t_grdi")
  expect_error(
    run(list(mode = "fixed", omega_grid = 0, t_grid = .5, t_grdi = .5)),
    "Unknown name.*t_grdi")
  expect_error(run(list(mode = mode, mode = mode)), "mode.*at most once")
  expect_identical(
    run(list(mode = mode, omega_grid = NULL, t_grid = NULL))$inference,
    run(NULL)$inference)
  fixed <- list(omega_grid = 0, t_grid = .5)
  expect_identical(run(c(list(mode = "fixed"), fixed))$inference,
                   run(fixed)$inference)
})

test_that("fixed-concentration vMF requires public kappa and checks copies", {
  x <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(.6, 0, .8), c(0, .8, .6))
  mu <- list(mu = c(1, 0, 0))
  run <- function(...) {
    gof_test(x, "vmf_fixed_kappa", ..., bootstrap = "reestimated",
             statistics = "ks", B = 2L, seed = 41L)
  }
  expect_error(run(null = list(type = "composite", kappa = 2)),
               "Supply kappa through")
  expect_error(run(theta = c(mu, list(kappa = 2))), "Supply kappa through")
  expect_error(run(kappa = 2, null = list(type = "composite", kappa = 3)),
               "null\\$kappa.*inconsistent")
  expect_error(run(kappa = 2, theta = c(mu, list(kappa = 3))),
               "kappa.*(inconsistent|match)")
  expect_identical(run(kappa = 2, theta = c(mu, list(kappa = 2)))$inference,
                   run(kappa = 2, theta = mu)$inference)
})

test_that("optimizer options are checked for the method and fitting phase", {
  run <- function(h0, optim, ...) {
    gof_test(NULL, h0, ..., B = 2L, bootstrap = "reestimated",
             control = list(optim_control = optim))
  }
  expect_error(run("cardioid", list(observed = list(reltol = 1e-8)), k = 2L),
               "observed\\$reltol.*L-BFGS-B")
  expect_error(
    run("cardioid", list(refit = list(optim = list(abstol = 1e-8))), k = 2L),
    "refit\\$optim\\$abstol.*L-BFGS-B")
  expect_error(run("cardioid", list(observed = list(maxit = 1.5)), k = 2L),
               "observed\\$maxit.*integer")
  expect_error(run("small_circle", list(observed = list(factr = 10))),
               "observed\\$factr.*BFGS")
  expect_error(
    run("uniform_beta_mixture", list(refit = list(optim = list(pgtol = 1e-8)))),
    "refit\\$optim\\$pgtol.*BFGS")
  expect_error(
    run("small_circle", list(refit = list(optim = list(maxit = -1L)))),
    "refit\\$optim\\$maxit.*integer")
})

test_that("Gaussian numerical controls apply only where the corresponding route can use them", {
  x <- c(-2, -1, .3, 1, 1.8)
  simplex <- cbind(plogis(x), plogis(-x))
  mc <- list(quadform_control = list(mc_batch_size = 16L))
  quad <- list(profile_method = "gaussian_quadrature",
               gaussian_quadrature_abs_tol = 1e-7)
  expect_error(gof_test(cbind(x, x^2), "normal_sigma_Id", control = mc),
               "isotropic")
  expect_error(gof_test(matrix(x), "mvnormal", control = mc), "one-coordinate")
  expect_error(gof_test(matrix(x), "restricted_spiked_normal", control = mc),
               "one-coordinate")
  simplex_rows <- lapply(seq_len(nrow(simplex)), function(i) simplex[i, ])
  expect_error(gof_test(simplex_rows, "logistic_gaussian", control = mc),
               "one-coordinate")
  expect_error(gof_test(simplex, "logistic_gaussian_ar1", control = mc,
                        theta = list(mu_ilr = 0, rho = .4)), "one-coordinate")
  expect_error(gof_test(matrix(x), "mvnormal", control = quad,
                        theta = list(mu = 0, Sigma = matrix(1))), "at least two Gaussian coordinates")
  expect_error(gof_test(simplex, "logistic_gaussian", control = quad,
                        theta = list(mu_ilr = 0, Sigma_ilr = matrix(1))),
               "at least two Gaussian coordinates")
  expect_silent(gof_test(cbind(x, x^2), "mvnormal", control = c(mc, quad),
                         B = 2L, seed = 41L,
                         theta = list(mu = c(0, 0), Sigma = diag(c(.8, 1.2)))))
  expect_silent(gof_test(matrix(x), "mvnormal",
                         control = quad["profile_method"], B = 2L, seed = 41L,
                         theta = list(mu = 0, Sigma = matrix(1))))
})

test_that("time quadrature and the HvMF distance report their actual limits", {
  expect_error(
    gof_test(NULL, "spherical_time_mixture", control = list(time_quad_n = 1L)),
    "time_quad_n.*between 2")
  expect_identical(resolve_gof_control(list(time_quad_n = 2L), "spherical_time_mixture",
                                     list(type = "composite"), "fast", "ks", NULL, NULL)$time_quad_n,
                   2L)
  uv <- cbind(c(-.3, -.1, .2, .27), c(-.15, .22, .11, .08))
  x <- cbind(sqrt(1 + rowSums(uv^2)), uv)
  x[1L, 1L] <- x[1L, 1L] + 1e-8
  expect_error(gof_test(x, "hvmf", theta = list(mu = c(1, 0, 0), kappa = 3),
                        B = 2L, seed = 41L, control = list(hvmf_tol = 1e-7)),
               "common hyperboloid")
})

test_that("Gauss-Jacobi integrates beta moments at a removable singularity", {
  x <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(.6, 0, .8), c(0, .8, .6))
  for (shape in c(.6, .6 + .Machine$double.eps / 2, .6 - .Machine$double.eps)) {
    rule <- beta_mixture2_gauss_jacobi(8L, shape - 1, .4 - 1)
    y <- (rule$nodes + 1) / 2
    for (k in seq_len(4L)) {
      j <- seq_len(k) - 1L
      expected <- prod((.4 + j) / ((.4 + shape) + j))
      expect_equal(sum(rule$weights * y^k) / rule$total_mass, expected,
                   tolerance = 2e-14)
    }
  }
  result <- gof_test(x, "uniform_beta_mixture", B = 2L, seed = 41L,
                     theta = list(mu = c(1, 0, 0), weight_uniform = .2,
                                  alpha = .4, beta = .6),
                     control = list(profile_l_max = 12L, profile_quad_n = 8L))
  statistics <- unlist(result$bootstrap$statistics)
  expect_length(statistics, 4L)
  expect_true(all(is.finite(statistics)))

  eta <- list(weight1 = .4, alpha1 = .4, beta1 = .6, alpha2 = 2, beta2 = 1)
  temporal <- spherical_time_temporal_quadrature(eta, n_nodes = 2L)
  expect_equal(sum(temporal$weights), 1, tolerance = 2e-14)
  expect_equal(sum(temporal$weights * temporal$nodes^2),
               .4 * (.4 * 1.4 / 2) + .6 * (2 * 3 / (3 * 4)), tolerance = 2e-14)
})

test_that("public controls reject incompatible phases, families and modes", {
  x <- c(-2, -1, 0, 1, 2)
  run <- function(...) gof_test(x, "normal", B = 2L, seed = 41L, ...)
  expect_error(run(control = list(hvmf_tol = 1e-10)), "only to HvMF")
  expect_error(
    run(bootstrap = "reestimated", control = list(derivative_mc_seed = 12L)),
    "requires a fast 'score_mc'")
  for (statistics in list("ks", "cvm", c("ks", "cvm"))) {
    expect_error(run(statistics = statistics,
                     control = list(fast_multiplier_cvm_block_size = 1L)),
                 "Unknown name fast_multiplier_cvm_block_size", fixed = TRUE)
  }
  expect_error(run(control = list(quadform_control = list(mc_seed = 21L))),
               "quadratic-form")
  expect_error(run(control = list(profile_method = "auto")), "does not apply")
  expect_error(run(control = list(progress_bar = 1L)), "TRUE or FALSE")
  expect_error(run(statistics = "ks", ks_grid = list(
    omega_grid = 0, t_grid = .3),
                   control = list(fast_multiplier_backend = "cpp")), "Unknown name")
  auto <- run(statistics = "ks", ks_grid = list(omega_grid = 0, t_grid = .3))
  expect_identical(auto$diagnostics$fast_multiplier_backend_effective, "r")
  expect_error(gof_test(NULL, "vmf_fixed_kappa", kappa = 3,
                        control = list(derivative_method = "score_mc")),
               "is not configurable.*vmf_fixed_kappa")
  expect_error(gof_test(NULL, "hvmf", control = list(derivative_mc_size = 42L)),
               "requires a fast 'score_mc'")
  expect_error(
    gof_test(NULL, "vmf", control = list(derivative_grid_size = 32L)), "odd")
  expect_error(gof_test(NULL, "mvnormal",
                        control = list(profile_method = "gaussian_quadrature")),
               "selected by.*derivative_method")
  expect_error(gof_test(
    NULL, "mvnormal",
    control = list(quadform_control = list(mc_batch_size = .5))),
               "mc_batch_size")
})

test_that("public rescue controls preserve internal defaults", {
  expert <- resolve_gof_quadform_control(list(quadform_control = list(
    mc_abs_error = .001, mc_batch_size = 100L)), TRUE)
  settings <- mvnormal_quadform_settings(expert)
  defaults <- mvnormal_quadform_settings(list())
  expect_identical(settings[c("mc_abs_error", "mc_batch_size")],
                   list(mc_abs_error = .001, mc_batch_size = 100L))
  expect_identical(
    settings[setdiff(names(settings), c("mc_abs_error", "mc_batch_size"))],
    defaults[setdiff(names(settings), c("mc_abs_error", "mc_batch_size"))])
})

test_that("gof_test rejects selectors for profiles and corrections with a single method", {
  # `vmf_fixed_kappa` needs its known concentration before the selectors are
  # checked.
  call_family <- function(family, control) {
    args <- list(NULL, family, control = control)
    if (family == "vmf_fixed_kappa") args$kappa <- 3
    do.call(gof_test, args)
  }
  for (family in c("vmf", "hvmf", "vmf_fixed_kappa", "small_circle",
                   "uniform_beta_mixture")) {
    expect_error(call_family(family, list(profile_method = "auto")),
                 "profile_method.*does not apply")
  }
  for (family in c(
    "normal", "vmf_fixed_kappa", "cardioid", "normal_sigma_Id")) {
    expect_error(call_family(family, list(derivative_method = "auto")),
                 "derivative_method.*is not configurable")
  }
  for (name in c(
    "profile_normalization_tol", "logistic_gaussian_simplex_tol")) {
    expect_error(
      gof_test(NULL, "logistic_gaussian", control = setNames(list(1e-8), name)),
      paste0("Unknown name ", name, ""), fixed = TRUE)
  }
})

test_that("optimizer phases and refit starts are independent", {
  null <- list(type = "composite")
  options <- list(observed = list(maxit = 351L),
                  refit = list(optim = list(maxit = 81L)))
  ub <- resolve_gof_fit_control(list(optim_control = options),
                                "uniform_beta_mixture", null, FALSE)
  expect_identical(ub$uniform_beta_mixture_optim_control, options$observed)
  expect_identical(ub$uniform_beta_mixture_bootstrap_optim_control,
                   options$refit$optim)
  start <- list(mu = c(1, 0, 0), rho = .2)
  cardioid <- resolve_gof_fit_control(
    list(
      theta_start = start, optim_control = list(observed = options$observed)),
    "cardioid", null, FALSE)
  expect_identical(cardioid$theta_start, start)
  expect_named(cardioid$.gof_refit, c("theta_start", "cardioid_optim_control"))
  expect_null(cardioid$.gof_refit$theta_start)
  expect_null(cardioid$.gof_refit$cardioid_optim_control)
})
