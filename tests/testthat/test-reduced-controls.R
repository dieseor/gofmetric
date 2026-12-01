test_that("public controls reject incompatible phases, families and modes", {
  x <- c(-2, -1, 0, 1, 2)
  run <- function(...) gof_test(x, "normal", B = 2L, seed = 41L, ...)
  expect_error(run(control = list(hvmf_tol = 1e-10)), "only to HvMF")
  expect_error(run(bootstrap = "reestimated", control = list(derivative_mc_seed = 12L)),
               "requires a fast 'score_mc'")
  expect_error(run(statistics = "ks", control = list(fast_multiplier_cvm_block_size = 1L)),
               "requires fast CvM")
  expect_error(run(control = list(fast_multiplier_cvm_block_size = 1L)), "does not apply")
  expect_true(is.finite(run(statistics = "cvm", control = list(
    fast_multiplier_backend = "r", fast_multiplier_cvm_block_size = 1L))$inference$cvm$p_value))
  expect_error(run(control = list(quadform_control = list(mc_seed = 21L))), "quadratic-form")
  expect_error(run(control = list(profile_method = "auto")), "does not apply")
  expect_error(run(control = list(progress_bar = 1L)), "TRUE or FALSE")
  expect_error(run(statistics = "ks", ks_grid = list(omega_grid = 0, t_grid = .3),
                   control = list(fast_multiplier_backend = "cpp")), "unavailable")
  auto <- run(statistics = "ks", ks_grid = list(omega_grid = 0, t_grid = .3),
              control = list(fast_multiplier_backend = "auto"))
  expect_identical(auto$diagnostics$fast_multiplier_backend_effective, "r")
  expect_error(gof_test(NULL, "vmf_fixed_kappa", kappa = 3,
                        control = list(derivative_method = "score_mc")),
               "does not support 'score_mc'")
  expect_error(gof_test(NULL, "hvmf", control = list(derivative_mc_size = 42L)),
               "requires a fast 'score_mc'")
  expect_error(gof_test(NULL, "vmf", control = list(derivative_grid_size = 32L)), "odd")
  expect_error(gof_test(NULL, "mvnormal", control = list(profile_method = "gaussian_quadrature")),
               "matching fast derivative")
  expect_error(gof_test(NULL, "mvnormal", control = list(quadform_control = list(mc_batch_size = .5))),
               "mc_batch_size")
})

test_that("expert quadratic-form options translate without changing defaults", {
  expert <- resolve_gof_quadform_control(list(quadform_control = list(
    farebrother_eps = 1e-7, imhof_rescue_abserr = 1e-3, davies_lim = 300000L,
    mc_abs_error = .001, mc_seed = 113L)), TRUE)
  settings <- mvnormal_quadform_settings(expert)
  expect_identical(settings$method, "auto")
  expect_identical(settings$farebrother_eps, 1e-7)
  expect_identical(settings$rescue_abserr, 1e-3)
  expect_identical(settings$davies_lim, 300000L)
  expect_identical(settings$mc_abs_error, .001)
  expect_identical(settings$mc_seed, 113L)
  expect_identical(settings$mc_batch_size, 1000000L)
})

test_that("optimizer phases and refit starts are independent", {
  null <- list(type = "composite")
  options <- list(observed = list(maxit = 351L), refit = list(optim = list(maxit = 81L)))
  ub <- resolve_gof_fit_control(list(optim_control = options), "uniform_beta_mixture", null, FALSE)
  expect_identical(ub$uniform_beta_mixture_optim_control, options$observed)
  expect_identical(ub$uniform_beta_mixture_bootstrap_optim_control, options$refit$optim)
  start <- list(mu = c(1, 0, 0), rho = .2)
  cardioid <- resolve_gof_fit_control(
    list(theta_start = start, optim_control = list(observed = options$observed)),
    "cardioid", null, FALSE)
  expect_identical(cardioid$theta_start, start)
  expect_named(cardioid$.gof_refit, c("theta_start", "cardioid_optim_control"))
  expect_null(cardioid$.gof_refit$theta_start)
  expect_null(cardioid$.gof_refit$cardioid_optim_control)
})

test_that("research keeps effective table paths and separate resolutions", {
  sample <- dget(test_path("fixtures", "statistical-regression.R"))$sample
  expect_length(gof_test_control_names(), 26L)
  expect_error(gof_test(sample$vmf_fixed_kappa, "vmf_fixed_kappa", kappa = 3,
                        control = list(profile_method = "tabulated")), "cannot use 'tabulated'")
  expect_error(gof_test(sample$hvmf, "hvmf", control = list(profile_method = "tabulated")),
               "cannot use 'tabulated'")
  q3 <- matrix(0, nrow = 3L, ncol = 4L)
  control <- resolve_gof_control(list(profile_method = "tabulated", profile_grid_size = 33L),
    "hvmf", list(type = "composite"), "fast", c("ks", "cvm"), NULL, q3)
  expect_identical(control$hvmf_profile_n_y, 33L)
  expect_identical(control$hvmf_derivative_n_y, 4097L)
  expect_identical(resolve_gof_quadform_control(list(quadform_method = "davies"), TRUE),
                   list(mvnormal_quadform_method = "davies"))
  expect_error(resolve_gof_quadform_control(
    list(quadform_method = "davies", quadform_control = list(mc_seed = 4L)), TRUE),
    "cannot apply")
})
