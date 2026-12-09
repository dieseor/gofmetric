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

test_that("normal and one-dimensional mvnormal agree on a simple null", {
  x <- c(-1.3, -0.8, -0.1, 0.2, 0.5, 0.9, 1.4, 1.7)
  normal <- gof_test(x, "normal", theta = list(mu = 0, sigma = 1),
                     bootstrap = "reestimated", statistics = "ks", B = 9,
                     seed = 12)
  mvnormal <- gof_test(matrix(x, ncol = 1), "mvnormal",
                       theta = list(mu = 0, Sigma = matrix(1, 1, 1)),
                       bootstrap = "reestimated", statistics = "ks", B = 9,
                       seed = 12)
  expect_equal(normal$inference$ks$observed, mvnormal$inference$ks$observed,
               tolerance = 1e-7)
  expect_true(is.finite(normal$inference$ks$p_value))
  expect_true(is.finite(mvnormal$inference$ks$p_value))
  expect_equal(normal$inference$ks$p_value, mvnormal$inference$ks$p_value)
})
