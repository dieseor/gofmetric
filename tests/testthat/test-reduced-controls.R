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
                 "Unknown name `fast_multiplier_cvm_block_size`", fixed = TRUE)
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
  retired <- c("condition_threshold", "farebrother_eps", "farebrother_maxit",
               "imhof_epsabs", "imhof_epsrel", "imhof_limit",
               "imhof_rescue_abserr", "davies_acc", "davies_lim",
               "mc_conf_level", "mc_seed")
  for (field in retired) {
    expect_error(resolve_gof_quadform_control(
      list(quadform_control = setNames(list(1), field)), TRUE),
      paste0("Unknown name `", field, "`"), fixed = TRUE)
  }
})

test_that("main rejects selectors for profiles and corrections with a single method", {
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
      paste0("Unknown name `", name, "`"), fixed = TRUE)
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

test_that("CRAN exposes only automatic quadratic-form selection", {
  expect_error(
    gof_test(NULL, "mvnormal", control = list(quadform_method = "davies")),
    "Unknown name")
  expect_length(gof_test_control_names(), 18L)
})
