library(gofmetric)

test_that("the public model list is explicit", {
  models <- c("normal", "mvnormal", "restricted_spiked_normal", "normal_sigma_Id",
              "vmf", "vmf_fixed_kappa", "hvmf", "logistic_gaussian",
              "logistic_gaussian_ar1", "cardioid", "small_circle",
              "uniform_beta_mixture", "spherical_time_mixture")
  expect_identical(getNamespaceExports("gofmetric"), "gof_test")
  expect_identical(gof_test_families(), models)
  expect_true(all(vapply(paste0("multiplier_bootstrap_", models), exists, logical(1),
                         envir = asNamespace("gofmetric"), mode = "function", inherits = FALSE)))
})

test_that("the software citation follows DESCRIPTION", {
  entries <- citation("gofmetric")
  expect_length(entries, 2L)
  expect_match(entries[[1L]]$note, as.character(packageVersion("gofmetric")),
               fixed = TRUE)
  expect_length(entries[[2L]]$author, 3L)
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
    paste0("KS: statistic = ", format(result$inference$ks$observed, digits = digits),
           ", p-value = ", format.pval(result$inference$ks$p_value, digits = digits))
  ))

  cvm <- gof_test(x, "normal", statistics = "cvm", B = 3L, seed = 12L)
  output <- capture.output(print(cvm))
  expect_true("Model: normal (composite null)" %in% output)
  expect_true("Bootstrap: fast (B = 3)" %in% output)
  expect_true(startsWith(tail(output, 1L), "CvM: statistic = "))
  expect_false(any(startsWith(output, "KS:")))
})

test_that("normal and one-dimensional mvnormal agree on a simple null", {
  x <- c(-1.3, -0.8, -0.1, 0.2, 0.5, 0.9, 1.4, 1.7)
  normal <- gof_test(x, "normal", theta = list(mu = 0, sigma = 1),
                     bootstrap = "reestimated", statistics = "ks", B = 9, seed = 12)
  mvnormal <- gof_test(matrix(x, ncol = 1), "mvnormal",
                       theta = list(mu = 0, Sigma = matrix(1, 1, 1)),
                       bootstrap = "reestimated", statistics = "ks", B = 9, seed = 12)
  expect_equal(normal$inference$ks$observed, mvnormal$inference$ks$observed,
               tolerance = 1e-7)
  expect_true(is.finite(normal$inference$ks$p_value))
  expect_true(is.finite(mvnormal$inference$ks$p_value))
  expect_equal(normal$inference$ks$p_value, mvnormal$inference$ks$p_value)
})

test_that("all family adapters require a separate distance-profile backend argument", {
  misplaced <- list(distance_profile_backend = "r")
  message <- "Supply `distance_profile_backend` directly as an argument"
  ns <- asNamespace("gofmetric")
  for (family in gof_test_families()) {
    wrapper <- get(paste0("multiplier_bootstrap_", family), envir = ns)
    expect_error(wrapper(data = NULL, control = misplaced), message, fixed = TRUE)
    expect_error(gof_test(NULL, family, control = misplaced), message, fixed = TRUE)
  }
  expect_error(gof_test(NULL, "normal", control = misplaced, distance_profile_backend = "r"),
               message, fixed = TRUE)
  expect_error(gof_test(NULL, "normal", control = list(distance_profile_backend = NULL)),
               message, fixed = TRUE)
})

test_that("normal defaults to R and honors explicit distance-profile backends", {
  x <- c(-1.3, -0.8, -0.1, 0.2, 0.5, 0.9, 1.4, 1.7)
  run <- function(...) {
    gof_test(x, "normal", theta = list(mu = 0, sigma = 1),
             statistics = "cvm", B = 3L, seed = 12L, ...)
  }
  default <- run()
  r <- run(distance_profile_backend = "r")
  cpp <- run(distance_profile_backend = "cpp")
  expect_identical(default$diagnostics$distance_profile_backend_effective, "r")
  expect_identical(r$diagnostics$distance_profile_backend_effective, "r")
  expect_identical(cpp$diagnostics$distance_profile_backend_effective, "cpp")
  expect_identical(default$inference, r$inference)
  expect_identical(default$bootstrap, r$bootstrap)
})

test_that("the generic engine accepts backend information in internal control", {
  x <- c(-1.3, -0.8, -0.1, 0.2, 0.5, 0.9, 1.4, 1.7)
  result <- multiplier_bootstrap_gof(
    x, make_normal_spec(), null = list(type = "simple", theta = list(mu = 0, sigma = 1)),
    statistics = "cvm", B = 3L, seed = 12L, distance_profile_backend = "cpp",
    control = list(distance_profile_backend = "cpp")
  )
  expect_identical(result$diagnostics$distance_profile_backend_effective, "cpp")
})

test_that("the joint shared model rejects unavailable re-estimation", {
  x <- cbind(matrix(rep(c(0, 0, 1), 3), ncol = 3, byrow = TRUE),
             c(0.2, 0.5, 0.8))
  expect_error(gof_test(x, "spherical_time_mixture", bootstrap = "reestimated"),
               "only.*fast")
  expect_error(gof_test(
    x, "spherical_time_mixture", control = list(hemisphere_regression = "asymmetric")),
    "Unknown name `hemisphere_regression`")
  expect_error(gof_test(x, "spherical_time_mixture", theta = list()),
               "requires.*composite")
})

test_that("spherical time mixture KS and CvM agree for list and matrix inputs", {
  set.seed(1)
  x <- matrix(rnorm(36), ncol = 3)
  x <- x / sqrt(rowSums(x * x))
  data <- list(x = x, s = seq(0.1, 0.9, length.out = 12))
  control <- list(profile_l_max = 4L, profile_quad_n = 16L,
                  time_quad_n = 3L, derivative_mc_size = 10L,
                  derivative_mc_seed = 13L,
                  optim_control = list(observed = list(maxit = 10L)))
  run <- function(data, ...) {
    spatial_warnings <- character()
    result <- withCallingHandlers(
      gof_test(data, "spherical_time_mixture", B = 3L, seed = 7L, control = control, ...),
      warning = function(w) {
        message <- conditionMessage(w)
        if (startsWith(message, "Observed spherical mixture spatial fit:")) {
          spatial_warnings <<- c(spatial_warnings, message)
          invokeRestart("muffleWarning")
        }
      }
    )
    code <- result$observed$theta_hat$theta_hat$opt$convergence
    expect_length(spatial_warnings, as.integer(code != 0L))
    result
  }
  from_list <- run(data)
  from_matrix <- run(cbind(data$x, data$s), distance_profile_backend = "cpp")
  explicit_r <- run(data, distance_profile_backend = "r")

  expect_identical(from_list$diagnostics$distance_profile_backend_effective, "cpp")
  expect_identical(from_matrix$diagnostics$distance_profile_backend_effective, "cpp")
  expect_identical(explicit_r$diagnostics$distance_profile_backend_effective, "r")
  expect_identical(from_list$bootstrap$used, "fast")
  expect_identical(from_matrix$bootstrap$used, "fast")
  for (stat in c("ks", "cvm")) {
    a <- from_list$bootstrap$statistics[[stat]]
    b <- from_matrix$bootstrap$statistics[[stat]]
    expect_length(a, 3L)
    expect_length(b, 3L)
    expect_true(all(is.finite(c(a, b))))
    expect_lt(max(abs(a - b)), 1e-12)
    expect_lt(abs(from_list$inference[[stat]]$observed -
                  from_matrix$inference[[stat]]$observed), 1e-12)
    expect_identical(from_list$inference[[stat]]$p_value,
                     from_matrix$inference[[stat]]$p_value)
  }
})

test_that("the spherical time mixture uses canonical positions in fixed KS", {
  set.seed(1)
  x <- matrix(rnorm(36), ncol = 3)
  x <- x / sqrt(rowSums(x * x))
  s <- seq(0.1, 0.9, length.out = nrow(x))
  locations <- cbind(rbind(c(0, 0, 1), c(1, 0, 0)), c(.35, .65))
  run <- function(data, centers) {
    suppressWarnings(gof_test(
      data, "spherical_time_mixture", statistics = "ks", B = 2L, seed = 7L,
      ks_grid = list(omega_grid = centers, t_grid = c(.1, .3, .7)),
      control = list(profile_l_max = 4L, profile_quad_n = 16L,
                     time_quad_n = 3L, derivative_mc_size = 30L,
                     derivative_mc_seed = 13L, optim_control = list(observed = list(maxit = 10L)))
    ))
  }
  fields <- c("observed", "inference", "bootstrap")
  unit <- run(cbind(x, s), locations)
  expect_identical(unit[fields], run(list(x = 2 * x, s = s), locations)[fields])
  expect_identical(unit[fields], run(cbind(2 * x, s), sweep(locations, 2L, c(2, 2, 2, 1), "*"))[fields])
  expect_error(run(cbind(2 * x, s), locations * c(1, 2)), "observation scale")
  expect_error(run(cbind(2 * x, s), cbind(locations[, 1:3], c(.1, 1))), "one finite value")
})
