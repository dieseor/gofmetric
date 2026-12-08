make_cpp_kernel_stream_prep <- function(B, n, p, n_centers, seed,
                                        extreme_weights = FALSE) {
  set.seed(seed)
  centered_weights <- matrix(stats::rexp(B * n) - 1, nrow = B, ncol = n)
  if (extreme_weights) {
    centered_weights[1L, ] <- seq(-1e8, 1e8, length.out = n)
    centered_weights[2L, ] <- rep(c(1e-8, -1e-8), length.out = n)
  }
  S_obs <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
  order <- t(replicate(n_centers, sample.int(n)))
  tie_end <- matrix(0L, nrow = n_centers, ncol = n)
  tie_groups <- c(rep.int(3L, n %/% 3L), n %% 3L)
  tie_groups <- tie_groups[tie_groups > 0L]
  tie_end_row <- rep.int(cumsum(tie_groups), tie_groups)
  for (center in seq_len(n_centers)) {
    tie_end[center, ] <- tie_end_row
  }
  list(
    centered_weights = centered_weights,
    extreme_weights = extreme_weights,
    stream_prep = list(
      S_obs = S_obs,
      obs_order_matrix = order,
      tie_end_matrix = tie_end,
      correction_cache = list(
        values = matrix(
          stats::rnorm(n_centers * n * p),
          nrow = n_centers * n,
          ncol = p
        )
      ),
      n = n
    )
  )
}


# Direct R version of the compiled fast kernel: cumulative weights along each
# center's distance order, read at the end of each tie, minus the correction.
fast_kernel_reference <- function(weights, prep, scale_factor) {
  n <- prep$n
  score_block <- weights %*% prep$S_obs
  ks <- cvm <- rep(0, nrow(weights))
  for (j in seq_len(nrow(prep$obs_order_matrix))) {
    empirical <- t(apply(weights[, prep$obs_order_matrix[j, ], drop = FALSE], 1,
                         cumsum))
    empirical <- empirical[, prep$tie_end_matrix[j, ], drop = FALSE]
    correction <-
      prep$correction_cache$values[(j - 1) * n + seq_len(n), , drop = FALSE]
    process <-
      scale_factor * (empirical - score_block %*% t(correction)) / sqrt(n)
    ks <- pmax(ks, apply(abs(process), 1, max))
    cvm <- cvm + rowSums(process^2)
  }
  list(ks = ks, cvm = cvm / n^2)
}

test_that("the compiled fast kernel matches the R reference with ties and extreme weights", {
  for (extreme in c(FALSE, TRUE)) {
    case <- make_cpp_kernel_stream_prep(B = 13L, n = 17L, p = 4L,
                                        n_centers = 17L,
                                        seed = 20260811L + extreme,
                                        extreme_weights = extreme)
    reference <- fast_kernel_reference(case$centered_weights, case$stream_prep,
                                       1.25)
    for (requested in list(c(TRUE, TRUE), c(TRUE, FALSE), c(FALSE, TRUE))) {
      compiled <- fast_sample_ks_cvm_stats_cpp(
        centered_weight_block = case$centered_weights,
        stream_prep = case$stream_prep, scale_factor = 1.25,
        compute_ks = requested[1], compute_cvm = requested[2])
      if (requested[1]) {
        expect_equal(compiled$ks, reference$ks, tolerance = 1e-12)
      } else {
        expect_null(compiled$ks)
      }
      if (requested[2]) {
        expect_equal(compiled$cvm, reference$cvm, tolerance = 1e-12)
      } else {
        expect_null(compiled$cvm)
      }
    }
  }
})
