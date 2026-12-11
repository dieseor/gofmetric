observed_fit_sample <- function() {
  x <- rbind(c(.2, 1, .3), c(-.4, .1, 1), c(.8, .45, -.1), c(.3, .8, .7),
             c(-.2, .7, .9), c(.9, -.2, .8), c(-.6, -.3, .8), c(.1, .8, .6))
  x / sqrt(rowSums(x^2))
}

test_that("observed optimizer warnings are distinct from reestimated refit warnings", {
  x <- observed_fit_sample()
  maxit <- list(observed = list(maxit = 1L),
                refit = list(optim = list(maxit = 1L)))
  controls <- list(
    cardioid = list(optim_control = maxit),
    small_circle = list(optim_control = maxit, profile_l_max = 24L,
                        profile_quad_n = 48L),
    uniform_beta_mixture = list(optim_control = maxit, profile_l_max = 24L,
                                profile_quad_n = 48L)
  )
  for (family in names(controls)) {
    args <- list(data = x, h0 = family, bootstrap = "reestimated",
                 statistics = "ks", B = 2L, seed = 37L,
                 control = controls[[family]])
    if (family == "cardioid") args$k <- 1L
    warnings <- character()
    result <- withCallingHandlers(do.call(gof_test, args), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    expect_length(warnings, 2L)
    expect_match(warnings[[1L]], "^Observed .* fit: optim convergence code 1")
    expect_match(warnings[[2L]], "^2/2 refits warned; first: optim convergence code 1")
    refits <- result$diagnostics$bootstrap_fit_warnings
    expect_identical(refits$replicate, 1:2)
    expect_true(all(grepl("^optim convergence code 1: iteration limit reached",
                          refits$message)))

    # Options of the observed fit do not reach the refits
    args$control$optim_control <- maxit["observed"]
    warnings <- character()
    result <- withCallingHandlers(do.call(gof_test, args), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    expect_length(warnings, 1L)
    expect_null(result$diagnostics$bootstrap_fit_warnings)

    # A simple null has nothing to fit
    args$theta <- result$observed$theta_hat
    args$control$optim_control <- NULL
    expect_no_warning(do.call(gof_test, args))
  }
})

# The weights of the third replicate, as drawn with seed = 1L, identify it
# independently of chunk scheduling.
incident_run <- function(action, cores = 1L, fallback = FALSE) {
  set.seed(1L)
  zeta <- matrix(rexp(16L), nrow = 4L, ncol = 4L, byrow = TRUE)
  third <- (zeta / rowMeans(zeta))[3L, ]
  spec <- make_normal_spec("both")
  base_fit <- spec$fit_theta
  spec$fit_theta <- function(data, weights, null, control) {
    fit <- base_fit(data, weights, null, control)
    if (identical(weights, third)) action(fit) else fit
  }
  spec$fast_multiplier_fallback <- function(...) "test fallback"
  op <- options(gofmetric.chunk_size = 2L)
  on.exit(options(op), add = TRUE)
  multiplier_bootstrap_gof(
    c(-2, -1, 0, 2), spec, list(type = "composite"),
    statistics = c("ks", "cvm"), B = 4L, alpha = 0.05, n_cores = cores,
    seed = 1L, bootstrap_method = if (fallback) "fast" else "reestimated",
    keep = list(observed_profiles = FALSE, bootstrap_statistics = TRUE,
                bootstrap_thetas = FALSE),
    control = list()
  )
}

test_that("refit errors identify the family, stage and global replicate", {
  for (cores in 1:2) {
    for (fallback in c(FALSE, TRUE)) {
      expect_error(
        incident_run(function(fit) stop("original cause"), cores, fallback),
        "normal bootstrap replicate 3 .*reestimation.*original cause")
    }
  }
})

test_that("workers retain valid fits and aggregate each emitted refit warning", {
  baseline <- incident_run(identity)
  for (cores in 1:2) {
    for (fallback in c(FALSE, TRUE)) {
      messages <- character()
      fit <- withCallingHandlers(incident_run(function(theta) {
        warning("example fit warning")
        theta$opt <- list(convergence = 1L, message = "optimizer detail")
        theta
      }, cores, fallback), warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
      expect_length(messages, 1L)
      expect_match(messages, "1/4 refits warned; first: example fit warning;")
      expect_match(fit$diagnostics$bootstrap_fit_warnings$message[[2L]],
                   "code 1.*iteration limit reached.*optimizer detail")
      expect_identical(fit$diagnostics$bootstrap_fit_warnings$replicate,
                       c(3L, 3L))
      expect_identical(fit$bootstrap$statistics, baseline$bootstrap$statistics)
      expect_identical(fit$inference, baseline$inference)
    }
  }
})

test_that("a non-finite bootstrap statistic prevents inference", {
  spec <- make_normal_spec("both")
  local_mocked_bindings(
    weighted_sample_profile_rows = function(...) matrix(Inf, 3L, 3L)
  )
  expect_error(multiplier_bootstrap_gof(c(-1, 0, 1), spec,
                                        list(type = "composite"), B = 2L,
                                        statistics = "cvm", seed = 3L,
                                        alpha = 0.05, n_cores = 1L,
                                        bootstrap_method = "reestimated",
                                        keep = list(
                                          observed_profiles = FALSE,
                                          bootstrap_statistics = TRUE,
                                          bootstrap_thetas = FALSE),
                                        control = list()),
               "normal bootstrap replicate 1 .*cvm statistic.*non-finite")
})

test_that("successful refits reproduce stored bootstrap parameters", {
  fit <- gof_test(c(-2, -.4, .5, 1, 1.5), "normal", bootstrap = "reestimated",
                  B = 3L, seed = 233L, keep = list(bootstrap_thetas = TRUE))
  # Reference values: alternating mu and sigma of the three refits
  expect_equal(
    unname(unlist(fit$bootstrap$theta_star)),
    c(.316822389552678, 1.22260923621694, -.34497695985303,
      1.0037710188741, -1.08927813137545, 1.16062887263759),
    tolerance = 1e-12
  )
})

test_that("the warning shows the first refit message and diagnostics keep all", {
  msgs <- paste("refit warning", 1:8)
  emitted <- character()
  fit <- withCallingHandlers(incident_run(function(theta) {
    for (msg in msgs) warning(msg)
    warning(msgs[8])
    theta
  }, fallback = TRUE), warning = function(w) {
    emitted <<- c(emitted, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_length(emitted, 1L)
  expect_match(emitted, paste0("test fallback.*1/4 refits warned; first: ",
                               "refit warning 1; see diagnostics"))
  expect_identical(fit$diagnostics$bootstrap_fit_warnings$message,
                   c(msgs, msgs[8]))
  expect_identical(
    fit$diagnostics$bootstrap_fit_warnings$replicate, rep(3L, 9L))
})
