test_that("fixed-kappa vMF MLE fits only the resultant direction", {
  set.seed(1401)
  x <- rotasym::r_vMF(80L, mu = c(1, 0, 0), kappa = 2)
  theta <- fit_vmf_fixed_kappa_theta(x,
                                     null = list(type = "composite", kappa = 2))
  expect_equal(theta$kappa, 2)
  expect_equal(sqrt(sum(theta$mu^2)), 1, tolerance = 1e-14)
  expect_equal(
    theta$mu, colSums(x) / sqrt(sum(colSums(x)^2)), tolerance = 1e-12)
  score <- theta$kappa * x %*% vmf_fixed_kappa_tangent_basis(theta$mu)
  expect_identical(dim(score), c(80L, 2L))
  expect_lt(
    max(abs(colSums(score))),
    1e-10
  )
})

test_that("fixed-kappa vMF tangent score has the stated Fisher information", {
  theta <- list(
    mu = c(1, 0, 0, 0, 0, 0),
    kappa = 1
  )
  basis <- vmf_fixed_kappa_tangent_basis(theta$mu)
  expect_equal(crossprod(basis), diag(5L), tolerance = 1e-12)
  expect_equal(drop(crossprod(theta$mu, basis)), rep(0, 5L), tolerance = 1e-12)
  information <- vmf_fixed_kappa_information(
    normalize_vmf_fixed_kappa_theta(theta, theta$kappa))
  expect_identical(dim(information), c(5L, 5L))
  expect_true(all(eigen(information, symmetric = TRUE, only.values = TRUE)$values > 0))
})

test_that("fixed-kappa vMF composite test takes the fast route with quadrature", {
  op <- options(gofmetric.chunk_size = 5L)
  on.exit(options(op), add = TRUE)
  set.seed(1402)
  x <- rotasym::r_vMF(18L, mu = c(1, 0, 0), kappa = 1)
  fit <- gof_test(h0 = "vmf_fixed_kappa", data = x, kappa = 1, B = 7L,
                  seed = 1403L, distance_type = "geodesic")
  expect_identical(fit$bootstrap$used, "fast")
  expect_null(fit$diagnostics$derivative_mc_size)
  expect_true(all(is.finite(unlist(fit$bootstrap$statistics))))
})


test_that("simple fixed-kappa vMF uses the external concentration", {
  set.seed(1404)
  x <- rotasym::r_vMF(12L, mu = c(1, 0, 0), kappa = 2)
  run <- function(theta) gof_test(
    h0 = "vmf_fixed_kappa", data = x, kappa = 2,
    null = list(type = "simple", theta = theta), B = 5L, seed = 1405L,
    keep = list(bootstrap_statistics = TRUE, bootstrap_thetas = FALSE),
    bootstrap = "reestimated")
  simple <- run(list(mu = c(1, 0, 0)))
  redundant <- run(list(mu = c(1, 0, 0), kappa = 2))
  expect_equal(simple$observed$theta_hat$kappa, 2)
  expect_identical(simple$bootstrap$used, "reestimated")
  expect_true(is.finite(simple$inference$ks$p_value))
  expect_identical(simple$observed, redundant$observed)
  expect_identical(simple$bootstrap, redundant$bootstrap)
  expect_identical(simple$inference, redundant$inference)
  near <- run(list(mu = c(1, 0, 0), kappa = 2 + 1e-13))
  expect_identical(simple$observed, near$observed)
  expect_identical(simple$inference, near$inference)
  expect_error(run(list(
    mu = c(1, 0, 0),
    kappa = 3
  )),
               "theta\\$kappa.*inconsistent.*argument kappa")
})
