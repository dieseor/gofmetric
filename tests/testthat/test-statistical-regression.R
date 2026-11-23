test_that("selected compositional and directional fits reproduce the archived statistics", {
  reference <- dget(test_path("fixtures", "statistical-regression.R"))
  composition <- reference$sample$logistic_gaussian
  cases <- list(
    logistic_gaussian = list(
      data = composition,
      bootstrap = "fast",
      control = list(derivative_mc_size = 600L, derivative_mc_seed = 13L)
    ),
    logistic_gaussian_ar1 = list(data = composition, bootstrap = "reestimated"),
    vmf_fixed_kappa = list(
      data = reference$sample$vmf_fixed_kappa,
      kappa = 3,
      distance_type = "chordal",
      bootstrap = "reestimated",
      control = list(vmf_profile_method = "tabulated", vmf_profile_n_u = 4097L)
    ),
    hvmf = list(
      data = reference$sample$hvmf,
      bootstrap = "reestimated",
      control = list(hvmf_profile_method = "tabulated", hvmf_profile_n_y = 4097L)
    )
  )
  tolerances <- c(logistic_gaussian = 1e-9, logistic_gaussian_ar1 = 1e-9,
                  vmf_fixed_kappa = 1e-8, hvmf = 1e-8)

  for (model in names(cases)) {
    args <- cases[[model]]
    fit <- do.call(gof_test, c(args, list(
      h0 = model, B = 3L, seed = 17L,
      keep = list(observed_process = args$bootstrap == "reestimated",
                  bootstrap_statistics = TRUE)
    )))
    expect_identical(fit$bootstrap$used, args$bootstrap, info = model)

    for (stat in c("ks", "cvm")) {
      case <- paste(model, stat)
      expected <- reference$expected[[model]][stat, ]
      statistics <- fit$bootstrap$statistics[[stat]]
      inference <- fit$inference[[stat]]
      expect_identical(length(statistics), 3L, info = case)
      actual <- c(fit$observed[[stat]]$statistic, statistics, inference$critical_value)
      expect_lt(max(abs(actual - expected[1:5])), tolerances[[model]], label = case)
      expect_identical(inference$p_value, expected[[6L]], info = case)
    }
  }
})
