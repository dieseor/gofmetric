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
    expect_match(warnings[[2L]], "2/2 replicates affected, 2 warnings")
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

test_that("the spherical time mixture warns only for the selected spatial optimization", {
  x <- observed_fit_sample()
  s <- c(.08, .12, .19, .24, .51, .65, .73, .91)
  start <- list(a_N = .59, b_N = -.21, a_S = .51, b_S = -.15, c = 16)
  winner <- 2L
  winner_code <- 1L
  i <- 0L
  local_mocked_bindings(optim = function(par, ...) {
    i <<- i + 1L
    list(par = par, value = if (i == winner) 1 else 2,
         convergence = if (i == winner) winner_code else 1L)
  }, .package = "stats")
  warnings <- character()
  fit <- withCallingHandlers(
    fit_spherical_time_spatial_mixture(
      x, s, control = list(theta_start = start)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(warnings, "Observed spherical mixture spatial fit: optim convergence code 1: iteration limit reached")
  expect_identical(fit$opt$value, 1)
  expect_identical(i, 4L)

  i <- 0L
  winner_code <- 0L
  expect_no_warning(fit <- fit_spherical_time_spatial_mixture(
    x, s, control = list(theta_start = start)
  ))
  expect_identical(fit$opt$value, 1)
  expect_identical(i, 4L)
})

# Equal weights identify the third replicate independently of chunk scheduling.
incident_run <- function(action, cores = 1L, fallback = FALSE) {
  spec <- make_normal_spec("both")
  base_fit <- spec$fit_theta
  spec$fit_theta <- function(data, weights, null, control) {
    fit <- base_fit(data, weights, null, control)
    if (!is.null(weights) && all(weights == 1)) action(fit) else fit
  }
  spec$fast_multiplier_fallback <- function(...) "test fallback"
  draws <- list(1:4, 4:1, rep(1, 4), c(1, 2, 2, 1))
  i <- 0L
  op <- options(gofmetric.chunk_size = 2L)
  on.exit(options(op), add = TRUE)
  multiplier_bootstrap_gof(
    c(-2, -1, 0, 2), spec, list(type = "composite"), B = 4L,
    bootstrap_method = if (fallback) "fast" else "reestimated",
    n_cores = cores,
    multipliers = list(mean = 1, sd = 1, generator = function(n) {
      i <<- i + 1L
      draws[[i]]
    })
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
  expect_error(incident_run(function(fit) list(mu = NA_real_, sigma = 1)),
               "replicate 3 .*profile/statistic evaluation.*finite scalar")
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
      expect_match(messages, "1/4 replicates affected, 2 warnings")
      expect_match(
        messages, "code 1.*iteration limit reached.*optimizer detail")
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
                                        statistics = "cvm", seed = 3L),
               "normal bootstrap replicate 1 .*cvm statistic.*non-finite")
})

test_that("weighted Small Circle and UB report the selected optimizer status", {
  x <- rbind(c(.2, 1, .3), c(-.4, .1, 1), c(.8, .45, -.1), c(.3, .8, .7),
             c(-.2, .7, .9), c(.9, -.2, .8), c(-.6, -.3, .8), c(.1, .8, .6))
  x <- x / sqrt(rowSums(x^2))
  weights <- seq_len(nrow(x))
  null <- list(type = "composite")
  for (family in c("small_circle", "uniform_beta_mixture")) {
    control <- list(optim = list(maxit = 1L))
    adapter <- switch(family, small_circle = fit_small_circle_theta,
                      uniform_beta_mixture = fit_uniform_beta_mixture_theta)
    mle <- switch(family, small_circle = small_circle_mle_s2_weighted,
                  uniform_beta_mixture = uniform_beta_mixture_mle_s2_weighted)
    raw_fit <- mle(x, weights, control = control)
    expect_identical(raw_fit$opt$convergence, 1L)
    expect_warning(theta <- adapter(x, weights, null, control),
                   "optim convergence code 1")
    expect_null(theta$opt)
  }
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

test_that("an unavailable global index preserves the preparation error", {
  for (indices in list(integer(), 49L)) {
    expect_error(run_bootstrap_chunk(matrix(1, 2, 4), make_normal_spec("both"),
                                     1:4, list(type = "simple"), list(), 1,
                                     replicate_indices = indices),
                 "normal bootstrap replicate NA [(]replicate preparation[)]: .+")
  }
})

test_that("the display limits distinct warnings while diagnostics retain all of them", {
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
  expect_match(emitted, "test fallback.*1/4 replicates affected, 9 warnings")
  expect_match(emitted, "5 more distinct messages")
  expect_match(emitted, "refit warning 8")
  expect_false(grepl("refit warning 7", emitted, fixed = TRUE))
  expect_identical(fit$diagnostics$bootstrap_fit_warnings$message,
                   c(msgs, msgs[8]))
  expect_identical(
    fit$diagnostics$bootstrap_fit_warnings$replicate, rep(3L, 9L))
})
