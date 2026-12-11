
`%||%` <- function(lhs, rhs) {
  if (is.null(lhs)) {
    rhs
  } else {
    lhs
  }
}
# Data are normalized once by normalize_data; n_obs and observation_at read the
# normalized data, by default a matrix with one observation per row.
# profile_eval gives F_omega^theta(t). fit_theta returns the supplied parameter
# for simple nulls and fits composite nulls without weights for the observed
# estimate and with zeta_i / zeta_bar for the refits.
# fast_multiplier_prepare(spec, data, theta_hat, ks_prep, cvm_prep, control)
# supplies score rows, positive information (Vhat = -V in the paper's
# notation) and the profile derivative table D. If it supplies influence rows
# instead, they already incorporate the inverse information.
new_model_spec <- function(
  name,
  fit_theta,
  distance_matrix,
  profile_eval,
  normalize_data,
  n_obs = nrow,
  observation_at = function(data, idx) data[idx, , drop = TRUE],
  extras = list()
) {
  c(list(
    name = name,
    fit_theta = fit_theta,
    distance_matrix = distance_matrix,
    profile_eval = profile_eval,
    normalize_data = normalize_data,
    n_obs = n_obs,
    observation_at = observation_at
  ),
    extras)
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
