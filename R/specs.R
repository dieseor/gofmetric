
`%||%` <- function(lhs, rhs) {
  if (is.null(lhs)) {
    rhs
  } else {
    lhs
  }
}
# Data are normalized once by normalize_data; observation_at reads one
# observation of the normalized data, by default a matrix with one observation
# per row. profile_eval gives F_omega^theta(t). fit_theta returns the supplied
# parameter for simple nulls and fits composite nulls without weights for the
# observed estimate and with zeta_i / zeta_bar for the refits.
# fast_multiplier_prepare(data, theta_hat, control) supplies score rows S_obs
# and positive information Vhat (-V in the paper's notation), plus either the
# auxiliary sample and its scores Psi_aux (score Monte Carlo) or
# derivative(i, thresholds), the profile derivative at observation i. If it
# supplies influence rows instead of scores, they already incorporate the
# inverse information and Vhat is the identity. The other hooks in `...`
# override the defaults below.
new_model_spec <- function(name, fit_theta, distance_matrix, profile_eval,
                           normalize_data,
                           observation_at = function(data, i) data[i, ],
                           ...) {
  # Null profiles at the sample points in `rows`, each with the radii in its
  # row of `radii`, by profile_eval
  profile_rows <- function(data, radii, theta, control,
                           rows = seq_len(nrow(radii))) {
    output <- matrix(0, nrow = length(rows), ncol = ncol(radii))
    for (k in seq_along(rows)) {
      output[k, ] <- profile_eval(observation_at(data, rows[[k]]),
                                  radii[rows[[k]], ], theta, control)
    }
    output
  }
  spec <- list(
    name = name,
    fit_theta = fit_theta,
    distance_matrix = distance_matrix,
    profile_eval = profile_eval,
    normalize_data = normalize_data,
    observation_at = observation_at,
    # Profiles at the sample points with the radii in the rows of
    # distance_matrix
    sample_profile_matrix_eval = function(data, distance_matrix, theta,
                                          control) {
      profile_rows(data, distance_matrix, theta, control)
    },
    # Evaluator of the profiles at the sample points `rows` with their sorted
    # radii, the rows of `radii`
    sample_profile_sorted_block = function(data, theta, control) {
      function(radii, rows) profile_rows(data, radii, theta, control, rows)
    },
    # Reason to refit instead of using the fast bootstrap, or NULL
    fast_multiplier_fallback = function(theta_hat) NULL
  )
  hooks <- list(...)
  spec[names(hooks)] <- hooks
  spec
}
normalize_probability_weights <- function(weights) {
  weights <- as.numeric(weights)
  weights / sum(weights)
}
# Probability weights of a fit: uniform for the observed fit (NULL weights),
# the normalized multiplier weights for a refit
probability_weights <- function(weights, n) {
  if (is.null(weights)) {
    rep.int(1 / n, n)
  } else {
    normalize_probability_weights(weights)
  }
}
