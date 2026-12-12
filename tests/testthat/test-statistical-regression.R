test_that("selected compositional and directional fits reproduce the archived statistics", {
  reference <- dget(test_path("fixtures", "statistical-regression.R"))
  composition <- reference$sample$logistic_gaussian
  cases <- list(
    logistic_gaussian = list(
      h0 = "logistic_gaussian",
      data = composition,
      bootstrap = "fast",
      control = list(
        derivative_mc_size = 600L,
        derivative_mc_seed = 13L
      )
    ),
    logistic_gaussian_ar1 = list(h0 = "logistic_gaussian_ar1",
                                 data = composition, bootstrap = "reestimated"),
    vmf_fixed_kappa = list(
      h0 = "vmf_fixed_kappa",
      data = reference$sample$vmf_fixed_kappa,
      kappa = 3,
      distance_type = "chordal",
      bootstrap = "reestimated"
    ),
    hvmf = list(
      h0 = "hvmf",
      data = reference$sample$hvmf,
      bootstrap = "reestimated"
    )
  )
  # Each family used by the paper's replication repository
  for (name in names(reference$cases)) {
    args <- reference$cases[[name]]
    data <- reference$sample[[args$sample]]
    if (args$h0 == "spherical_time_mixture") {
      data <- list(x = data[, 1:3], s = data[, 4L])
    }
    args$sample <- NULL
    cases[[name]] <- c(args, list(data = data))
  }
  # The references come from vecLib BLAS. Fits stopped by an optimizer's
  # tolerance move with the BLAS rounding: R's reference BLAS shifts the
  # restricted spiked statistics by 4e-8 and the uniform-beta ones by up to
  # 1e-7 on other samples (refits stop at reltol = 1e-6)
  tolerances <- c(logistic_gaussian = 1e-9, logistic_gaussian_ar1 = 1e-9,
                  restricted_spiked_normal = 1e-6,
                  restricted_spiked_normal_reestimated = 1e-6,
                  uniform_beta_mixture = 1e-6)

  for (model in names(cases)) {
    args <- cases[[model]]
    fit <- do.call(gof_test, c(args, list(
      B = 3L, seed = 17L,
      keep = list(observed_profiles = args$bootstrap == "reestimated",
                  bootstrap_statistics = TRUE)
    )))
    expect_identical(fit$bootstrap$used, args$bootstrap, info = model)

    for (stat in c("ks", "cvm")) {
      case <- paste(model, stat)
      expected <- reference$expected[[model]][stat, ]
      statistics <- fit$bootstrap$statistics[[stat]]
      inference <- fit$inference[[stat]]
      expect_identical(length(statistics), 3L, info = case)
      actual <- c(inference$observed, statistics, inference$critical_value)
      tolerance <- if (model %in% names(tolerances)) tolerances[[model]] else
        1e-8
      expect_lt(max(abs(actual - expected[1:5])), tolerance, label = case)
      expect_identical(inference$p_value, expected[[6L]], info = case)
    }
  }
})
