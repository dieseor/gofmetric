observed_fit_sample <- function() {
  x <- rbind(c(.2, 1, .3), c(-.4, .1, 1), c(.8, .45, -.1), c(.3, .8, .7),
             c(-.2, .7, .9), c(.9, -.2, .8), c(-.6, -.3, .8), c(.1, .8, .6))
  x / sqrt(rowSums(x^2))
}

test_that("observed optimizer warnings are distinct from reestimated refit warnings", {
  skip_if_not_installed("rotasym")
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

    # A simple null rejects optimizer controls; the profile options still apply.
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
    fit_spherical_time_spatial_asymmetric_mixture(
      x, s, control = list(start_theta = start)),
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
  expect_no_warning(fit <- fit_spherical_time_spatial_asymmetric_mixture(
    x, s, control = list(start_theta = start)
  ))
  expect_identical(fit$opt$value, 1)
  expect_identical(i, 4L)
})
