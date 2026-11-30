library(gofmetric)

set.seed(41)
x <- rnorm(30)

test_that("gof_test gives the same result as the model wrapper", {
  fast <- gof_test(x, h0 = "normal", B = 49, seed = 7)
  direct <- multiplier_bootstrap_normal(
    x, null = list(type = "composite"), unknown_param = "both", B = 49, seed = 7,
    bootstrap_method = "fast_multiplier",
    keep = list(observed_process = FALSE, bootstrap_statistics = TRUE, bootstrap_thetas = FALSE)
  )
  expect_identical(fast$inference, direct$inference)
  expect_identical(fast$bootstrap[names(direct$bootstrap)], direct$bootstrap)

  keep <- list(bootstrap_thetas = TRUE)
  multipliers <- list(generator = function(n) rgamma(n, shape = 2),
                      mean = 2, sd = sqrt(2), name = "Gamma(2, 1)")
  slow <- gof_test(x, h0 = "normal", bootstrap = "reestimated", B = 19, seed = 7,
                   keep = keep, multipliers = multipliers)
  direct <- multiplier_bootstrap_normal(
    x, null = list(type = "composite"), unknown_param = "both", B = 19, seed = 7,
    bootstrap_method = "reestimated", keep = keep, multipliers = multipliers
  )
  expect_identical(slow$inference, direct$inference)
  expect_identical(slow$bootstrap[names(direct$bootstrap)], direct$bootstrap)
  expect_length(slow$bootstrap$theta_star, 19)
  expect_identical(slow$bootstrap$multiplier$name, "Gamma(2, 1)")
})

test_that("gof_test uses theta for a simple null and passes model arguments on", {
  theta <- list(mu = 0, sigma = 1)
  simple <- gof_test(x, h0 = "normal", theta = theta, B = 19, seed = 3,
                     keep = list(observed_profiles = TRUE))
  direct <- multiplier_bootstrap_normal(
    x, null = list(type = "simple", theta = theta), B = 19, seed = 3, bootstrap_method = "reestimated"
  )
  expected_observed <- direct$observed
  expect_true(is.matrix(expected_observed$cvm$distance_matrix))
  expect_true(is.matrix(expected_observed$cvm$process_matrix))
  for (stat in c("ks", "cvm")) {
    expect_identical(expected_observed[[stat]]$statistic, simple$inference[[stat]]$observed)
    expected_observed[[stat]][c("statistic", "process_matrix", "distance_matrix")] <- NULL
  }
  expect_identical(simple$observed, expected_observed)
  expect_identical(simple$inference, direct$inference)
  expect_identical(simple$bootstrap[names(direct$bootstrap)], direct$bootstrap)
  expect_identical(simple$bootstrap$requested, "reestimated")
  expect_identical(simple$bootstrap$used, "reestimated")
  expect_false(simple$bootstrap$fallback)
  expect_true(is.na(simple$bootstrap$fallback_reason))
  expect_identical(simple$diagnostics$effective_bootstrap_method, "reestimated")
  expect_error(gof_test(x, h0 = "normal", theta = theta, bootstrap = "fast"),
               "only implemented for composite nulls.*standard multiplier bootstrap")
  mu_only <- gof_test(x, h0 = "normal", unknown_param = "mu",
                      null = list(type = "composite", fixed = list(sigma = 1)), B = 19, seed = 3)
  expect_true(is.finite(mu_only$inference$ks$p_value))
})

test_that("gof_test resolves the advanced null before applying defaults", {
  theta <- list(mu = 0, sigma = 1)
  null <- list(type = "simple", theta = theta)
  simple <- gof_test(x, "normal", theta = theta, B = 3, seed = 7)
  advanced <- gof_test(x, "normal", null = null, B = 3, seed = 7)
  expect_identical(advanced$inference, simple$inference)
  expect_identical(advanced$bootstrap, simple$bootstrap)

  discarded <- gof_test(x, "normal", B = 3, seed = 7,
                        keep = list(observed_profiles = FALSE, bootstrap_statistics = FALSE))
  expect_null(discarded$bootstrap$statistics)

  expect_error(gof_test(x, "normal", theta = theta, null = null), "either.*theta.*null")
  expect_error(gof_test(x, "normal", null = null, null = list(type = "composite")),
               "at most once")
})

test_that("gof_test rejects the former bootstrap method alias", {
  for (family in gof_test_families()) {
    expect_error(gof_test(x, family, bootstrap_method = NULL), "Unknown name `bootstrap_method`")
  }
  expect_error(gof_test(x, "normal", bootstrap = "fast", bootstrap_method = "fast_multiplier"),
               "Unknown name `bootstrap_method`")
  expect_error(gof_test(x, "normal", theta = list(mu = 0, sigma = 1),
                        bootstrap_method = "reestimated"), "Unknown name `bootstrap_method`")
})

test_that("gof_test rejects unknown null families", {
  expect_error(gof_test(x, h0 = "not_a_model"), "must be one of")
  expect_error(gof_test(x), "must be one of")
})

test_that("advanced arguments require exact and unique names", {
  expect_error(gof_test(x, "normal", cont = list()), "Unknown name `cont`")
  expect_error(gof_test(x, "normal", kappa = 3), "Unknown name `kappa`")
  expect_error(gof_test(x, "normal", keep = list(), keep = NULL), "`keep` at most once")
  args <- list(x, "normal", NULL, "fast", 2L, "ks", 7L, 1L)
  for (other in list(list(TRUE), list(control = list(), TRUE))) {
    expect_error(do.call(gof_test, c(args, other)), "arguments must be named")
  }
})

test_that("public control requires exact and unique option names", {
  run <- function(control) gof_test(stop("data evaluated"), "normal", control = control)
  expect_error(run(list(derivative_mc_szie = NULL)), "Unknown name `derivative_mc_szie`")
  expect_error(run(list(derivative_mc_size_extra = 42L)), "Unknown name `derivative_mc_size_extra`")
  expect_error(run(list(derivative_mc_size = NULL, derivative_mc_size = 42L)),
               "`derivative_mc_size` at most once")
  expect_error(run(list(derivative_mc_size = 42L, NULL)), "must be named")
  expect_error(run(list(NULL)), "must be named")
  expect_error(run(setNames(list(NULL), NA_character_)), "must be named")
  expect_error(run(FALSE), "`control` must be a named list")
  expect_error(run(list(distance_profile_backend = NULL)), "Supply `distance_profile_backend` directly")
  expect_error(run(list(seed = 13L)), "Unknown name `seed`")
  expect_error(run(list(seed = NULL)), "Unknown name `seed`")
})

test_that("public control preserves empty lists", {
  run <- function(...) gof_test(x, "normal", B = 2L, seed = 7L, statistics = "ks", ...)
  expect_identical(run(control = NULL)$inference, run()$inference)
  expect_identical(run(control = list())$bootstrap, run()$bootstrap)
  expect_error(gof_test(NULL, "sunspots_joint_time_space", control = NULL),
               "`control` must be a list")
})

test_that("the public auxiliary seed matches the internal alias", {
  legacy <- multiplier_bootstrap_normal(
    x, null = list(type = "composite"), unknown_param = "both",
    statistics = "ks", B = 2L, seed = 7L, bootstrap_method = "fast_multiplier",
    keep = list(observed_process = FALSE),
    control = list(seed = 13L, derivative_mc_size = 42L)
  )
  canonical <- gof_test(x, "normal", B = 2L, seed = 7L, statistics = "ks",
                        control = list(derivative_mc_seed = 13L, derivative_mc_size = 42L))
  expect_identical(legacy$inference, canonical$inference)
  expect_identical(legacy$bootstrap, canonical$bootstrap[names(legacy$bootstrap)])
  expect_identical(canonical$diagnostics$derivative_mc_seed, 13L)
})

test_that("keep accepts only named logical flags", {
  run <- function(keep) gof_test(x, "normal", bootstrap = "reestimated",
                                 B = 2L, seed = 7L, keep = keep)
  expect_error(run(FALSE), "`keep` must be a named list")
  expect_error(run(list(FALSE)), "options must be named")
  expect_error(run(list(observed_profile = TRUE)), "Unknown name `observed_profile`")
  expect_error(run(list(observed_process = TRUE)), "Unknown name `observed_process`")
  expect_error(run(list(bootstrap_statistics = TRUE, bootstrap_statistics = FALSE)), "at most once")
  for (value in list(1L, NA, NULL, c(TRUE, FALSE), "TRUE")) {
    expect_error(run(list(observed_profiles = value)), "observed_profiles.*must be TRUE or FALSE")
  }
  fit <- run(list(observed_profiles = TRUE, bootstrap_statistics = FALSE))
  expect_true(is.matrix(fit$observed$cvm$empirical_profile))
  expect_true(is.matrix(fit$observed$cvm$theoretical_profile))
  expect_false("distance_matrix" %in% names(fit$observed$cvm))
  expect_false("process_matrix" %in% names(fit$observed$cvm))
  expect_false("process_matrix" %in% names(fit$observed$ks))
  expect_null(fit$bootstrap$statistics)
})

test_that("keep defaults are independent of the wrapper and unspecified flags", {
  stable <- function(fit) fit[c("observed", "bootstrap", "inference", "grid")]
  for (method in c("fast", "reestimated")) {
    run <- function(...) gof_test(x, "normal", bootstrap = method, B = 2L, seed = 7L, ...)
    omitted <- run()
    expect_identical(stable(run(keep = NULL)), stable(omitted))
    expect_identical(stable(run(keep = list())), stable(omitted))
    expect_named(omitted$observed, "theta_hat")
    expect_true(is.finite(omitted$inference$cvm$observed))
    expect_length(omitted$bootstrap$statistics$cvm, 2L)
    expect_null(omitted$bootstrap$theta_star)
    discard <- run(keep = list(bootstrap_statistics = FALSE))
    expect_identical(discard$inference, omitted$inference)
    expect_identical(discard$observed, omitted$observed)
    expect_identical(discard$diagnostics$fast_multiplier_backend_effective,
                     omitted$diagnostics$fast_multiplier_backend_effective)
    expect_null(discard$bootstrap$statistics)
  }
})

test_that("observed profiles retain the effective KS and CvM calculation", {
  set.seed(5701)
  v <- rotasym::r_vMF(16, c(0, 0, 1), 5)
  h2 <- rhvmf_polar(14, c(sqrt(2), 1, 0), 4)
  h5 <- rhvmf_polar(9, c(sqrt(2), 1, 0, 0, 0, 0), 5)
  vmf_control <- list(vmf_profile_method = "tabulated", vmf_profile_n_u = 257L,
                      vmf_derivative_n_u = 129L)
  hvmf_control <- list(hvmf_profile_method = "tabulated", hvmf_profile_n_y = 257L,
                       hvmf_derivative_n_y = 129L)
  cases <- list(
    list(data = v, h0 = "vmf", statistics = "ks", control = vmf_control),
    list(data = v, h0 = "vmf", statistics = "cvm", control = vmf_control),
    list(data = v, h0 = "vmf_fixed_kappa", kappa = 5, control = vmf_control),
    list(data = v, h0 = "vmf", statistics = "ks", control = vmf_control,
         ks_grid = list(omega_grid = v[c(1, 3), , drop = FALSE], t_grid = c(.2, .55))),
    list(data = v, h0 = "vmf", theta = list(mu = c(0, 0, 1), kappa = 5), control = vmf_control),
    list(data = h2, h0 = "hvmf", statistics = "cvm", control = hvmf_control),
    list(data = h2, h0 = "hvmf", bootstrap = "reestimated", control = hvmf_control),
    list(data = h5, h0 = "hvmf", control = hvmf_control)
  )
  stable <- function(fit) {
    fit$observed <- fit$observed["theta_hat"]
    diagnostic <- names(fit$diagnostics)
    fit$diagnostics <- fit$diagnostics[!grepl("seconds$", diagnostic) &
      !diagnostic %in% c("ks_prep_bytes", "cvm_prep_bytes")]
    fit
  }
  for (args in cases) {
    run <- function(retain) do.call(gof_test, c(args, list(
      B = 3L, seed = 17L, keep = list(observed_profiles = retain, bootstrap_thetas = TRUE)
    )))
    rng <- .Random.seed
    base <- run(FALSE)
    retained <- run(TRUE)
    expect_identical(.Random.seed, rng)
    expect_identical(stable(retained), stable(base))
    expect_named(base$observed, "theta_hat")
    for (stat in names(retained$inference)) {
      profiles <- retained$observed[[stat]]
      expect_named(profiles, c("empirical_profile", "theoretical_profile"))
      process <- sqrt(nrow(args$data)) * (profiles$empirical_profile - profiles$theoretical_profile)
      statistic <- if (stat == "ks") max(abs(process)) else mean(process^2)
      expect_equal(statistic, retained$inference[[stat]]$observed, tolerance = 1e-14)
    }
  }
})

test_that("retained profile blocks preserve column order and ties across workers", {
  skip_on_os("windows")
  tied <- c(3, -1, 1, 3, 0, -1, 0, 2, 1)
  run <- function(retain, workers, backend) {
    set.seed(104L)
    fit <- gof_test(
      tied, "normal", B = 7L, n_cores = workers, keep = list(observed_profiles = retain),
      control = list(ks_block_size = 3L, cvm_block_size = 2L, observed_profile_n_cores = workers,
                     derivative_mc_size = 64L, fast_multiplier_backend = backend)
    )
    list(observed = fit$observed, inference = fit$inference, bootstrap = fit$bootstrap,
         backend = fit$diagnostics$fast_multiplier_backend_effective, rng = .Random.seed)
  }
  distances <- abs(outer(tied, tied, "-"))
  empirical <- t(apply(distances, 1, rank, ties.method = "max")) / length(tied)
  for (backend in c("r", "cpp")) {
    serial <- run(TRUE, 1L, backend)
    parallel <- run(TRUE, 2L, backend)
    expect_identical(serial, parallel)
    expect_identical(parallel$backend, backend)
    expect_identical(parallel$observed$ks, parallel$observed$cvm)
    expect_identical(parallel$observed$ks$empirical_profile, empirical)

    theta <- parallel$observed$theta_hat
    theoretical <- pnorm(tied + distances, theta$mu, theta$sigma) -
      pnorm(tied - distances, theta$mu, theta$sigma)
    expect_equal(parallel$observed$ks$theoretical_profile, theoretical, tolerance = 1e-14)
    parallel$observed <- parallel$observed["theta_hat"]
    expect_identical(parallel, run(FALSE, 2L, backend))
  }
})

test_that("null fields are validated and the normalized type reaches the wrapper", {
  expect_error(gof_test(x, "normal", null = list(types = "composite")), "Unknown name `types`")
  expect_error(gof_test(x, "normal", null = list(type = c("simple", "composite"))), "null\\$type")
  expect_error(gof_test(x, "normal", null = list(type = "composite", type = "simple")),
               "`type` at most once")
  expect_error(gof_test(x, "normal", null = list(type = "simple", thetas = list())),
               "Unknown name `thetas`")
  expect_error(gof_test(NULL, "sunspots_joint_time_space", null = list(type = "COMPOSITE"),
                        control = list(hemisphere_regression = "asymmetric")), "requires.*shared")
})

test_that("contradictory null restrictions are rejected", {
  theta <- list(mu = 0, sigma = 1)
  expect_error(gof_test(x, "normal", null = list(type = "composite", theta = theta)),
               "null\\$theta.*simple")
  expect_error(gof_test(x, "normal", null = list(type = "simple", theta = theta, fixed = theta)),
               "null\\$fixed.*composite")
  expect_error(gof_test(x, "normal", null = list(type = "composite", fixed = list(mu = 34))),
               "null\\$fixed\\$mu.*unknown_param.*both")
  expect_error(gof_test(x, "normal", unknown_param = "mu",
                        null = list(type = "composite", fixed = list(sigm = 1))), "`sigm`")
  expect_error(gof_test(x, "mvnormal", unknown_param = "mu",
                        null = list(type = "composite", fixed = list(mu = 0, Sigma = 1))),
               "null\\$fixed\\$mu.*unknown_param.*mu")
  expect_error(gof_test(x, "logistic_gaussian", unknown_param = "mu",
                        null = list(type = "composite", fixed = list(Sigma_ilr = 1, Sigma = 2))),
               "Sigma_ilr.*Sigma.*agree")
  expect_error(gof_test(x, "vmf", null = list(type = "composite", fixed = list(kappa = 3))),
               "null\\$fixed.*not supported")
  expect_error(gof_test(x, "vmf_fixed_kappa", kappa = 3, null = list(kappa = 20)),
               "null\\$kappa.*inconsistent")
})

test_that("empty fixed lists follow the same model and null restrictions", {
  expect_error(gof_test(x, "normal", B = 2L, seed = 7L,
                        null = list(type = "simple", theta = list(mu = 0, sigma = 1), fixed = list())),
               "null\\$fixed.*composite")
  sphere <- rbind(c(1, 0, 0), c(0, 0, 1), c(0, 1, 0), c(.3, .3, 1))
  expect_error(gof_test(sphere, "vmf", bootstrap = "reestimated", statistics = "ks", B = 2L, seed = 7L,
                        null = list(type = "composite", fixed = list())), "null\\$fixed.*not supported")
  run <- function(null) gof_test(x, "normal", null = null, B = 2L, seed = 7L)
  fields <- c("observed", "bootstrap", "inference", "grid")
  expect_identical(run(list(type = "composite", fixed = list()))[fields],
                   run(list(type = "composite"))[fields])
})

test_that("valid partial estimation and consistent restrictions are preserved", {
  x <- c(-2, -.4, .5, 1, 1.5)
  cases <- list(
    normal = list(data = x, mu = 0, sigma = 2),
    mvnormal = list(data = matrix(x), mu = 0, Sigma = matrix(2)),
    logistic_gaussian = list(data = cbind(plogis(x), plogis(-x)), mu_ilr = 0, Sigma_ilr = matrix(2))
  )
  for (family in names(cases)) {
    args <- cases[[family]]
    for (unknown in c("mu", "sigma")) {
      fixed <- args[if (unknown == "mu") 3L else 2L]
      fit <- gof_test(args$data, family, unknown_param = unknown, bootstrap = "reestimated",
                      null = list(type = "COMPOSITE", fixed = fixed), B = 2L, seed = 7L)
      expect_identical(fit$observed$theta_hat[names(fixed)], fixed)
    }
  }
  comp <- cases$logistic_gaussian$data
  fit <- gof_test(comp, "logistic_gaussian", unknown_param = "mu", bootstrap = "reestimated",
                  null = list(type = "composite", fixed = list(Sigma_ilr = matrix(2), Sigma = 2)),
                  B = 2L, seed = 7L)
  expect_identical(fit$observed$theta_hat$Sigma_ilr, matrix(2))

  sphere <- rbind(c(1, 0, 0), c(0, 0, 1), c(0, 1, 0), c(.3, .3, 1))
  fit <- gof_test(sphere, "vmf_fixed_kappa", kappa = 3, null = list(kappa = 3),
                  bootstrap = "reestimated", statistics = "ks", B = 2L, seed = 7L)
  expect_identical(fit$observed$theta_hat$kappa, 3)
  expect_length(fit$bootstrap$statistics$ks, 2L)
  expect_named(fit$observed, "theta_hat")
  expect_true(is.finite(fit$inference$ks$observed))
})

test_that("NULL preserves bootstrap defaults for simple and composite nulls", {
  run <- function(...) gof_test(x, "normal", B = 2L, seed = 7L, ...)
  theta <- list(mu = 0, sigma = 1)
  expect_identical(run(theta = theta, bootstrap = NULL)$bootstrap, run(theta = theta)$bootstrap)
  expect_identical(run(bootstrap = NULL)$bootstrap, run()$bootstrap)
  expect_identical(run(unknown_param = NULL)$inference, run()$inference)
  expect_identical(run(theta = theta, unknown_param = "mu")$inference, run(theta = theta)$inference)
})

test_that("gof_test reports which bootstrap was used", {
  fast <- gof_test(x, h0 = "normal", B = 19, seed = 5)
  expect_identical(fast$bootstrap$requested, "fast")
  expect_identical(fast$bootstrap$used, "fast")
  expect_false(fast$bootstrap$fallback)

  slow <- gof_test(x, h0 = "normal", bootstrap = "reestimated", B = 19, seed = 5)
  expect_identical(slow$bootstrap$used, "reestimated")
  expect_false(slow$bootstrap$fallback)

  set.seed(6)
  y <- gofmetric:::r_sph_car(30, c(0, 0, 1), 0.4, 2)
  expect_warning(
    forced <- gof_test(y, h0 = "cardioid", k = 2, B = 9, seed = 7,
                       control = list(cardioid_fast_boundary_eps = 1)),
    "re-estimated bootstrap was used"
  )
  expect_identical(forced$bootstrap$used, "reestimated")
  expect_true(forced$bootstrap$fallback)
  expect_identical(forced$bootstrap$fallback_reason, "cardioid_rho_zero_nonidentification")
  direct <- multiplier_bootstrap_cardioid(
    y, null = list(type = "composite"), k = 2, B = 9, seed = 7,
    bootstrap_method = "fast_multiplier", control = list(cardioid_fast_boundary_eps = 1),
    keep = list(observed_process = FALSE, bootstrap_statistics = TRUE, bootstrap_thetas = FALSE)
  )
  expect_identical(forced$inference, direct$inference)
  expect_identical(forced$bootstrap[names(direct$bootstrap)], direct$bootstrap)
})

test_that("explicit fast options override control, which overrides defaults", {
  set.seed(1202)
  gaussian <- cbind(rnorm(30, 2, 2), rnorm(30), rnorm(30))
  sample <- dget(test_path("fixtures", "statistical-regression.R"))$sample
  cases <- list(mvnormal = list(data = gaussian), normal_sigma_Id = list(data = gaussian),
                restricted_spiked_normal = list(data = gaussian),
                logistic_gaussian_ar1 = list(data = sample$logistic_gaussian),
                vmf_fixed_kappa = list(data = sample$vmf_fixed_kappa, kappa = 3))
  control <- list(derivative_mc_size = 400L, derivative_mc_seed = 13L,
                  fast_multiplier_backend = "r", fast_multiplier_cpp_kernel = "legacy",
                  fast_multiplier_fuse_ks_cvm = FALSE, fast_multiplier_cache_corrections = "false")
  fields <- paste0("fast_multiplier_", c("backend", "cpp_kernel", "fuse_ks_cvm", "cache_corrections"),
                   "_requested")
  for (family in names(cases)) {
    args <- c(cases[[family]], list(h0 = family, B = 2L, statistics = "ks", seed = 17L))
    controlled <- do.call(gof_test, c(args, list(control = control)))
    expect_identical(unname(controlled$diagnostics[fields]), list("r", "legacy", FALSE, "false"))
    expect_identical(controlled$diagnostics$fast_multiplier_backend_effective, "r")

    explicit <- list(fast_multiplier_backend = "cpp", fuse_ks_cvm = TRUE, cache_block_corrections = "auto")
    if (family != "mvnormal") explicit$fast_multiplier_cpp_kernel <- "contiguous_double"
    overridden <- do.call(gof_test, c(args, explicit, list(control = control)))
    expect_identical(unname(overridden$diagnostics[fields]),
                     list("cpp", explicit$fast_multiplier_cpp_kernel %||% "legacy", TRUE, "auto"))
    defaults <- do.call(gof_test, c(args, list(control = list(derivative_mc_size = 400L,
                                                             derivative_mc_seed = 13L))))
    expect_identical(unname(defaults$diagnostics[fields]), list("cpp", "contiguous_double", TRUE, "auto"))
  }
})

test_that("actual fallbacks retain the ordered bootstrap refits when requested", {
  set.seed(1)
  cases <- list(
    cardioid = list(
      data = rbind(diag(3), -diag(3)), k = 1L, statistics = c("ks", "cvm"),
      control = list(reestimated_fuse_ks_cvm = FALSE, reestimated_bootstrap_chunk_size = 2L)
    ),
    uniform_beta_mixture = list(
      data = r_sph_uniform_beta_mixture(16L, c(0, 0, 1), .2, 8, .65),
      distance_type = "geodesic", statistics = "cvm",
      control = list(uniform_beta_mixture_n_starts = 3L, uniform_beta_mixture_L_max = 24L,
                     uniform_beta_mixture_quad_n = 24L, reestimated_bootstrap_chunk_size = 2L)
    )
  )
  reasons <- c(cardioid = "cardioid_rho_zero_nonidentification",
               uniform_beta_mixture = "uniform_beta_mixture_shape_nonregular")
  for (family in names(cases)) {
    run <- function(method, retain, profiles = TRUE) {
      do.call(gof_test, c(cases[[family]], list(h0 = family, bootstrap = method, B = 3L,
        seed = 17L, keep = list(observed_profiles = profiles, bootstrap_thetas = retain))))
    }
    reason <- reasons[[family]]
    expect_warning(fallback <- run("fast", TRUE), reason)
    expect_warning(discarded <- run("fast", FALSE), reason)
    expect_warning(without_profiles <- run("fast", TRUE, profiles = FALSE), reason)
    direct <- run("reestimated", TRUE)
    expect_identical(fallback$inference, without_profiles$inference)
    expect_identical(fallback$bootstrap, without_profiles$bootstrap)
    cvm_profiles <- fallback$observed$cvm
    process <- sqrt(nrow(cases[[family]]$data)) *
      (cvm_profiles$empirical_profile - cvm_profiles$theoretical_profile)
    expect_equal(mean(process^2), fallback$inference$cvm$observed, tolerance = 1e-14)
    expect_identical(fallback$bootstrap[c("requested", "used", "fallback", "fallback_reason")],
                     list(requested = "fast", used = "reestimated", fallback = TRUE,
                          fallback_reason = reason))
    theta_star <- fallback$bootstrap$theta_star
    expect_length(theta_star, 3L)
    expect_length(unique(theta_star), 3L)
    expect_identical(vapply(theta_star, function(theta) length(theta$mu), integer(1)), rep(3L, 3L))
    expect_identical(theta_star, direct$bootstrap$theta_star)
    expect_identical(fallback$bootstrap$statistics, direct$bootstrap$statistics)
    expect_equal(fallback$inference, direct$inference, tolerance = 1e-14)
    expect_null(discarded$bootstrap$theta_star)
    expect_identical(discarded$bootstrap, replace(fallback$bootstrap, "theta_star", list(NULL)))
    expect_identical(discarded$inference, fallback$inference)
  }
})

test_that("fast runs and simple nulls have no bootstrap refits to retain", {
  fast <- gof_test(x, "normal", B = 3L, seed = 7L, keep = list(bootstrap_thetas = TRUE))
  simple <- gof_test(x, "normal", theta = list(mu = 0, sigma = 1), B = 3L, seed = 7L,
                     keep = list(bootstrap_thetas = TRUE))
  expect_identical(fast$bootstrap$used, "fast")
  expect_false(fast$bootstrap$fallback)
  expect_null(fast$bootstrap$theta_star)
  expect_identical(simple$bootstrap$used, "reestimated")
  expect_false(simple$bootstrap$fallback)
  expect_null(simple$bootstrap$theta_star)
})

test_that("parallel reestimated bootstrap reports chunk progress", {
  skip_on_os("windows")
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  progress <- capture.output(
    fit <- gof_test(
      x, "normal", theta = list(mu = 0, sigma = 1),
      bootstrap = "reestimated", statistics = "ks", B = 4,
      n_cores = 2, seed = 23,
      control = list(progress_bar = TRUE, progress_label = "reestimated test",
                     reestimated_bootstrap_chunk_size = 1L)
    ),
    type = "message"
  )
  expect_match(paste(progress, collapse = "\n"), "[reestimated test]", fixed = TRUE)
  expect_true(is.finite(fit$inference$ks$p_value))
  expect_identical(fit$bootstrap$used, "reestimated")
})

test_that("fast bootstrap reports chunk progress", {
  x <- c(-1.4, -0.8, -0.4, -0.1, 0.2, 0.5, 0.9, 1.3)
  progress <- capture.output(
    fit <- gof_test(
      x, "normal", bootstrap = "fast", statistics = "ks", B = 2,
      seed = 24,
      control = list(progress_bar = TRUE, progress_label = "fast test",
                     fast_bootstrap_chunk_size = 1L)
    ),
    type = "message"
  )
  expect_match(paste(progress, collapse = "\n"), "[fast test]", fixed = TRUE)
  expect_true(is.finite(fit$inference$ks$p_value))
  expect_identical(fit$bootstrap$used, "fast")
})
