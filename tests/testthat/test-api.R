x <- c(-2, -1, 0, 1, 2)
theta <- list(mu = 0, sigma = 1)
set.seed(41)
y <- rnorm(30)

# One assertion per class of user-facing argument error
test_that("gof_test checks h0 and the names in its list arguments", {
  expect_error(gof_test(x, h0 = "not_a_model"), "must be one of")
  expect_error(gof_test(x, "normal", kappa = 3), "Unknown name kappa")
  expect_error(gof_test(x, "normal", keep = list(), keep = NULL),
               "keep at most once")
  expect_error(gof_test(x, "normal", NULL, "fast", 2L, "ks", 7L, 1L, TRUE),
               "of \\.\\.\\. must be named")
  expect_error(gof_test(x, "normal", control = FALSE),
               "control must be a named list")
  expect_error(gof_test(x, "normal", control = list(derivative_mc_szie = NULL)),
               "Unknown name derivative_mc_szie")
  expect_error(gof_test(x, "normal", null = list(types = "composite")),
               "Unknown name types")
  expect_error(gof_test(x, "normal",
                        null = list(type = "composite", fixed = list(sigm = 1))),
               "Unknown name sigm in null\\$fixed")
  expect_error(gof_test(x, "normal", keep = FALSE), "keep must be a named list")
  expect_error(gof_test(x, "normal", keep = list(observed_profile = TRUE)),
               "Unknown name observed_profile")
  expect_error(gof_test(x, "normal", keep = list(observed_profiles = 1L)),
               "observed_profiles.*must be TRUE or FALSE")
})

test_that("gof_test checks scalar arguments", {
  expect_error(gof_test(NULL, "normal", B = 2.8), "B must be")
  expect_error(gof_test(NULL, "normal", n_cores = 0), "n_cores must be")
  expect_error(gof_test(NULL, "normal", seed = NA_real_), "seed must be")
  expect_error(gof_test(NULL, "normal", alpha = 1), "alpha must be")
  expect_error(gof_test(NULL, "cardioid", k = 2.8), "k must be")
  expect_error(gof_test(NULL, "vmf_fixed_kappa", kappa = 0),
               "strictly positive")
  expect_error(gof_test(NULL, "vmf_fixed_kappa", theta = list(mu = c(1, 0, 0))),
               "Supply kappa through")
})

test_that("gof_test checks control values", {
  expect_error(gof_test(x, "normal", control = list(derivative_mc_size = 42.9)),
               "derivative_mc_size")
  expect_error(gof_test(x, "normal", control = list(derivative_method = "wrong")),
               "derivative_method")
  expect_error(gof_test(x, "normal", control = list(progress_bar = 1L)),
               "TRUE or FALSE")
  expect_error(gof_test(cbind(x, x^2), "mvnormal", control = list(
                          derivative_method = "quadrature",
                          gaussian_quadrature_abs_tol = c(1, 2))),
               "gaussian_quadrature_abs_tol must be positive and finite")
  expect_error(gof_test(NULL, "vmf", control = list(derivative_grid_size = 32L)),
               "odd")
  expect_error(gof_test(NULL, "spherical_time_mixture",
                        control = list(time_quad_n = 1L)), "time_quad_n.*between 2")
  expect_error(gof_test(NULL, "cardioid", k = 2L, bootstrap = "reestimated",
                        control = list(optim_control = list(
                          observed = list(maxit = 1.5)))),
               "observed\\$maxit.*integer")
  key <- "control$quadform_control$mc_batch_size"
  expect_error(gof_test(cbind(x, x^2), "mvnormal",
                        control = list(quadform_control = list(mc_batch_size = .5))),
               paste(key, "must be a single integer"), fixed = TRUE)
})

test_that("gof_test checks the null hypothesis", {
  expect_error(gof_test(x, "normal", theta = theta,
                        null = list(type = "simple", theta = theta)),
               "either.*theta.*null")
  expect_error(gof_test(x, "normal", null = list(type = c("simple", "composite"))),
               "null\\$type")
  expect_error(gof_test(x, "normal", null = list(type = "composite", theta = theta)),
               "null\\$theta.*simple")
  expect_error(gof_test(x, "normal",
                        null = list(type = "simple", theta = theta, fixed = theta)),
               "null\\$fixed.*composite")
  expect_error(gof_test(x, "normal", null = list(type = "composite", fixed = theta)),
               "fix both.*simple null")
  expect_error(gof_test(x, "vmf",
                        null = list(type = "composite", fixed = list(kappa = 3))),
               "null\\$fixed.*not supported")
  expect_error(gof_test(x, "normal", theta = theta, bootstrap = "fast"),
               paste("only implemented for composite nulls.*standard",
                     "multiplier bootstrap"))
  s <- cbind(rbind(c(0, 0, 1), c(0, 1, 0), c(1, 0, 0)), c(.2, .5, .8))
  expect_error(gof_test(s, "spherical_time_mixture", bootstrap = "reestimated"),
               "requires.*fast")
  expect_error(gof_test(s, "spherical_time_mixture", theta = list()),
               "requires.*composite")
  v <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(.6, .8, 0))
  expect_error(gof_test(v, "vmf", theta = c(0, 0, 0, 3), B = 2L),
               "incompatible dimension")
  expect_error(gof_test(v, "vmf", theta = list(xi = c(0, 3)), B = 2L),
               "incompatible dimension")
  singular <- list(type = "composite", fixed = list(Sigma = diag(c(1, 1, 0))))
  for (bootstrap in c("fast", "reestimated")) {
    expect_error(gof_test(cbind(x, x^2, x^3), "mvnormal", null = singular,
                          B = 2L, bootstrap = bootstrap),
                 "must be positive definite in a composite null")
  }
})

test_that("gof_test checks that the data fit the model", {
  set.seed(4)
  for (p in c(2L, 4L)) {
    s <- rotasym::r_unif_sphere(10L, p = p)
    mu <- c(1, rep(0, p - 1L))
    for (bootstrap in c("fast", "reestimated")) {
      expect_error(gof_test(s, "cardioid", k = 2L, B = 2L,
                            bootstrap = bootstrap),
                   "S^2 sample with three columns", fixed = TRUE)
    }
    expect_error(gof_test(s, "cardioid", k = 2L, B = 2L,
                          theta = list(mu = mu, rho = 0.3)),
                 "S^2 sample with three columns", fixed = TRUE)
  }
  # A singular observed covariance under a composite null
  line <- rbind(c(-1, 0), c(1, 0))
  compositions <- rbind(c(.2, .3, .5), c(.1, .6, .3))
  expect_error(gof_test(line, "mvnormal", B = 2L),
               "Multivariate normal fitted covariance Sigma must be positive definite")
  expect_error(gof_test(compositions, "logistic_gaussian", B = 2L,
                        bootstrap = "reestimated"),
               "Logistic Gaussian fitted covariance Sigma must be positive definite")
})

test_that("valid argument forms keep their meaning", {
  x <- c(-1.2, -0.8, 0, 0.4, 1.9)
  run <- function(B = 1, n_cores = 1, seed = 0) {
    gof_test(x, "normal", theta = list(mu = 0, sigma = 1), statistics = "ks",
             B = B, n_cores = n_cores, seed = seed)
  }
  expect_identical(run()$inference, run(1L, 1L, 0L)$inference)
})

test_that("explicit control options must apply to the requested procedure", {
  x <- c(-2, -1, .3, 1, 1.8)
  mc <- list(quadform_control = list(mc_batch_size = 16L))
  quad <- list(derivative_method = "quadrature",
               gaussian_quadrature_abs_tol = 1e-7)
  expect_silent(gof_test(cbind(x, x^2), "mvnormal", control = c(mc, quad),
                         B = 2L, seed = 41L))
  expect_silent(gof_test(matrix(x), "mvnormal", control = quad["derivative_method"],
                         B = 2L, seed = 41L))
  expect_error(gof_test(x, "normal", control = list(time_quad_n = 3L)),
               "time_quad_n.*requires spherical time")
  expect_error(gof_test(cbind(x, x^2), "mvnormal", bootstrap = "reestimated",
                        control = quad), "derivative_method.*requires a fast")
  expect_error(gof_test(NULL, "vmf", control = list(derivative_mc_size = 5L)),
               "derivative_mc_size.*requires a fast score Monte Carlo")
  expect_error(gof_test(matrix(x), "mvnormal", control = mc),
               "quadform_control.*requires at least two Gaussian coordinates")
  expect_error(gof_test(NULL, "small_circle", control = list(optim_control =
                          list(refit = list(optim = list(maxit = 5L))))),
               "refit.*requires a route that can refit")
  expect_error(gof_test(NULL, "small_circle", control = list(optim_control =
                          list(observed = list(factr = 1)))), "Unknown name factr")
  expect_error(gof_test(NULL, "uniform_beta_mixture", bootstrap = "reestimated",
                        control = list(optim_control = list(refit = list(
                          theta_start = list(mu = c(0, 0, 1)))))),
               "Unknown name theta_start.*refit")
})

test_that("the public model list is explicit", {
  models <- c("normal", "mvnormal", "restricted_spiked_normal",
              "normal_sigma_Id", "vmf", "vmf_fixed_kappa", "hvmf",
              "logistic_gaussian", "logistic_gaussian_ar1", "cardioid",
              "small_circle", "uniform_beta_mixture", "spherical_time_mixture")
  expect_identical(getNamespaceExports("gofmetric"), "gof_test")
  expect_identical(gof_test_families(), models)
})

test_that("gof_test prints a brief summary and returns its object invisibly", {
  x <- c(-1.3, -0.8, -0.1, 0.2, 0.5, 0.9, 1.4, 1.7)
  result <- gof_test(x, "normal", theta = list(mu = 0, sigma = 1),
                     statistics = "ks", B = 9L, seed = 12L,
                     keep = list(bootstrap_statistics = FALSE))
  expect_s3_class(result, "gofmetric_test")
  output <- capture.output(printed <- withVisible(print(result)))
  expect_identical(printed, list(value = result, visible = FALSE))
  digits <- max(1L, getOption("digits") - 3L)
  expect_identical(output, c(
    "Distance-profile goodness-of-fit test", "", "Model: normal (simple null)",
    "Sample size: 8", "Bootstrap: reestimated (B = 9)", "",
    paste0("KS: statistic = ",
           format(result$inference$ks$observed, digits = digits),
           ", p-value = ",
           format.pval(result$inference$ks$p_value, digits = digits))
  ))

  cvm <- gof_test(x, "normal", statistics = "cvm", B = 3L, seed = 12L)
  output <- capture.output(print(cvm))
  expect_true("Model: normal (composite null)" %in% output)
  expect_true("Bootstrap: fast (B = 3)" %in% output)
  expect_true(startsWith(tail(output, 1L), "CvM: statistic = "))
  expect_false(any(startsWith(output, "KS:")))
})

test_that("public diagnostics report the applicable score Monte Carlo settings", {
  x <- c(-2.2, -1.1, .2, .6, 1.9, 3.8)
  run <- function(...) gof_test(x, "normal", B = 2L, seed = 41L, ...)
  fast <- run(control = list(derivative_mc_size = 80L, derivative_mc_seed = 0L))
  expect_identical(fast$diagnostics$derivative_mc_size, 80L)
  expect_identical(fast$diagnostics$derivative_mc_seed, 0L)

  unseeded <- run(control = list(derivative_mc_size = 80L))
  expect_false("derivative_mc_seed" %in% names(unseeded$diagnostics))

  simple <- run(theta = list(mu = 0, sigma = 1))
  expect_identical(simple$diagnostics$null_type, "simple")
  expect_false(any(c("derivative_mc_size", "derivative_mc_seed",
                     "bootstrap_fit_warnings",
                     "effective_bootstrap_method", "B") %in%
                       names(simple$diagnostics)))
})

test_that("simple nulls take theta directly and have no refits to retain", {
  simple <- gof_test(y, h0 = "normal", theta = theta, B = 19, seed = 3,
                     keep = list(observed_profiles = TRUE,
                                 bootstrap_thetas = TRUE))
  direct <- gof_test(y, h0 = "normal",
                     null = list(type = "simple", theta = theta), B = 19,
                     seed = 3)
  expect_true(is.matrix(simple$observed$cvm$empirical_profile))
  expect_identical(simple$inference, direct$inference)
  expect_identical(simple$bootstrap, direct$bootstrap)
  expect_identical(simple$bootstrap$requested, "reestimated")
  expect_identical(simple$bootstrap$used, "reestimated")
  expect_false(simple$bootstrap$fallback)
  expect_true(is.na(simple$bootstrap$fallback_reason))
  expect_null(simple$bootstrap$theta_star)
  fast <- gof_test(y, "normal", B = 3L, seed = 7L,
                   keep = list(bootstrap_thetas = TRUE))
  expect_identical(fast$bootstrap$used, "fast")
  expect_false(fast$bootstrap$fallback)
  expect_null(fast$bootstrap$theta_star)
})

test_that("keep retains exactly the requested outputs", {
  run <- function(keep) gof_test(y, "normal", bootstrap = "reestimated",
                                 B = 2L, seed = 7L, keep = keep)
  fit <- run(list(observed_profiles = TRUE, bootstrap_statistics = FALSE))
  expect_true(is.matrix(fit$observed$cvm$empirical_profile))
  expect_true(is.matrix(fit$observed$cvm$theoretical_profile))
  expect_false("distance_matrix" %in% names(fit$observed$cvm))
  expect_false("process_matrix" %in% names(fit$observed$cvm))
  expect_false("process_matrix" %in% names(fit$observed$ks))
  expect_null(fit$bootstrap$statistics)
})

test_that("NULL and empty arguments keep the defaults", {
  stable <- function(fit) fit[c("observed", "bootstrap", "inference")]
  for (method in c("fast", "reestimated")) {
    run <- function(...) gof_test(y, "normal", bootstrap = method, B = 2L,
                                  seed = 7L, ...)
    omitted <- run()
    expect_identical(stable(run(keep = NULL)), stable(omitted))
    expect_identical(stable(run(keep = list())), stable(omitted))
    expect_identical(stable(run(control = NULL)), stable(omitted))
    expect_identical(stable(run(control = list())), stable(omitted))
    composite <- list(type = "composite")
    expect_identical(stable(run(null = c(composite, list(fixed = list())))),
                     stable(run(null = composite)))
    expect_named(omitted$observed, "theta_hat")
    expect_true(is.finite(omitted$inference$cvm$observed))
    expect_length(omitted$bootstrap$statistics$cvm, 2L)
    expect_null(omitted$bootstrap$theta_star)
    discard <- run(keep = list(bootstrap_statistics = FALSE))
    expect_identical(discard$inference, omitted$inference)
    expect_identical(discard$observed, omitted$observed)
    expect_identical(discard$diagnostics, omitted$diagnostics)
    expect_null(discard$bootstrap$statistics)
  }
  run <- function(...) gof_test(y, "normal", B = 2L, seed = 7L, ...)
  expect_identical(run(theta = theta, bootstrap = NULL)$bootstrap,
                   run(theta = theta)$bootstrap)
  expect_identical(run(bootstrap = NULL)$bootstrap, run()$bootstrap)
})

test_that("observed profiles retain the effective KS and CvM calculation", {
  set.seed(5701)
  v <- rotasym::r_vMF(16, c(0, 0, 1), 5)
  h2 <- rhvmf_polar(14, c(sqrt(2), 1, 0), 4)
  h5 <- rhvmf_polar(9, c(sqrt(2), 1, 0, 0, 0, 0), 5)
  vmf_control <- list(derivative_grid_size = 129L)
  hvmf_control <- list(derivative_grid_size = 129L)
  cases <- list(
    list(data = v, h0 = "vmf", statistics = "ks", control = vmf_control),
    list(data = v, h0 = "vmf", statistics = "cvm", control = vmf_control),
    list(data = v, h0 = "vmf_fixed_kappa", kappa = 5, control = vmf_control),
    list(data = v, h0 = "vmf", theta = list(mu = c(0, 0, 1), kappa = 5)),
    list(data = h2, h0 = "hvmf", statistics = "cvm", control = hvmf_control),
    list(data = h2, h0 = "hvmf", bootstrap = "reestimated"),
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
      B = 3L, seed = 17L, keep = list(observed_profiles = retain,
                                      bootstrap_thetas = TRUE)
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
      process <-
        sqrt(nrow(args$data)) *
          (profiles$empirical_profile - profiles$theoretical_profile)
      statistic <- if (stat == "ks") max(abs(process)) else mean(process^2)
      expect_equal(statistic, retained$inference[[stat]]$observed,
                   tolerance = 1e-14)
    }
  }
})

test_that("valid partial estimation and consistent restrictions are preserved", {
  x <- c(-2, -.4, .5, 1, 1.5)
  cases <- list(
    normal = list(data = x, mu = 0, sigma = 2),
    mvnormal = list(data = matrix(x), mu = 0, Sigma = matrix(2)),
    logistic_gaussian = list(data = cbind(plogis(x), plogis(-x)), mu_ilr = 0,
                             Sigma_ilr = matrix(2))
  )
  for (family in names(cases)) {
    args <- cases[[family]]
    for (unknown in c("mu", "sigma")) {
      fixed <- args[if (unknown == "mu") 3L else 2L]
      fit <- gof_test(args$data, family, bootstrap = "reestimated",
                      null = list(type = "composite", fixed = fixed), B = 2L,
                      seed = 7L)
      expect_identical(fit$observed$theta_hat[names(fixed)], fixed)
      # The free normal parameter is its closed-form MLE given the fixed one
      if (family == "normal") {
        expect_equal(fit$observed$theta_hat[[unknown]],
                     if (unknown == "mu") mean(x) else sqrt(mean(x^2)))
      }
    }
  }
  sphere <- rbind(c(1, 0, 0), c(0, 0, 1), c(0, 1, 0), c(.3, .3, 1))
  sphere <- sphere / sqrt(rowSums(sphere^2))
  fit <- gof_test(sphere, "vmf_fixed_kappa", kappa = 3,
                  bootstrap = "reestimated", statistics = "ks", B = 2L,
                  seed = 7L)
  expect_identical(fit$observed$theta_hat$kappa, 3)
  expect_length(fit$bootstrap$statistics$ks, 2L)
  expect_named(fit$observed, "theta_hat")
  expect_true(is.finite(fit$inference$ks$observed))
})

test_that("actual fallbacks retain the ordered bootstrap refits when requested", {
  op <- options(gofmetric.chunk_size = 2L)
  on.exit(options(op), add = TRUE)
  set.seed(1)
  cases <- list(
    cardioid = list(
      data = rbind(diag(3), -diag(3)),
      k = 1L,
      statistics = c("ks", "cvm")
    ),
    uniform_beta_mixture = list(
      data = r_sph_uniform_beta_mixture(16L, c(0, 0, 1), .2, 8, .65),
      distance_type = "geodesic", statistics = "cvm",
      control = list(profile_l_max = 24L, profile_quad_n = 24L)
    )
  )
  reasons <- c(cardioid = "cardioid_rho_zero_nonidentification",
               uniform_beta_mixture = "uniform_beta_mixture_shape_nonregular")
  for (family in names(cases)) {
    run <- function(method, retain, profiles = TRUE) {
      do.call(gof_test, c(cases[[family]], list(
        h0 = family, bootstrap = method, B = 3L, seed = 17L,
        keep = list(observed_profiles = profiles, bootstrap_thetas = retain))))
    }
    reason <- reasons[[family]]
    expect_warning(fallback <- run("fast", TRUE), reason)
    expect_warning(discarded <- run("fast", FALSE), reason)
    expect_warning(without_profiles <- run("fast", TRUE, profiles = FALSE),
                   reason)
    direct <- run("reestimated", TRUE)
    expect_identical(fallback$inference, without_profiles$inference)
    expect_identical(fallback$bootstrap, without_profiles$bootstrap)
    cvm_profiles <- fallback$observed$cvm
    process <- sqrt(nrow(cases[[family]]$data)) *
      (cvm_profiles$empirical_profile - cvm_profiles$theoretical_profile)
    expect_equal(mean(process^2), fallback$inference$cvm$observed,
                 tolerance = 1e-14)
    expect_identical(fallback$bootstrap[c("requested", "used", "fallback",
                                          "fallback_reason")],
                     list(requested = "fast", used = "reestimated",
                          fallback = TRUE, fallback_reason = reason))
    theta_star <- fallback$bootstrap$theta_star
    expect_length(theta_star, 3L)
    expect_length(unique(theta_star), 3L)
    expect_identical(
      vapply(theta_star, function(theta) length(theta$mu), integer(1)),
      rep(3L, 3L))
    expect_identical(theta_star, direct$bootstrap$theta_star)
    expect_identical(fallback$observed, direct$observed)
    expect_identical(fallback$bootstrap$statistics, direct$bootstrap$statistics)
    expect_identical(fallback$inference, direct$inference)
    expect_null(discarded$bootstrap$theta_star)
    expect_identical(discarded$bootstrap,
                     replace(fallback$bootstrap, "theta_star", list(NULL)))
    expect_identical(discarded$inference, fallback$inference)
    # The summary keeps the provenance; FAST-only diagnostics are omitted
    output <- capture.output(print(fallback))
    expect_true("Bootstrap: reestimated (B = 3, fallback from fast)" %in%
                  output)
    labels <- c(ks = "KS", cvm = "CvM")[cases[[family]]$statistics]
    expect_true(all(labels %in% sub(":.*", "", output)))
    expect_false(any(c("derivative_mc_size", "derivative_mc_seed",
                       "vhat_method", "Vhat_rcond") %in%
                       names(fallback$diagnostics)))
  }
})
