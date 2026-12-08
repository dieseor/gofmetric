
`%||%` <- function(lhs, rhs) {
  if (is.null(lhs)) {
    rhs
  } else {
    lhs
  }
}
new_model_spec <- function(name, fit_theta, distance_matrix, profile_eval,
                           normalize_data, n_obs, observation_at,
                           extras = list()) {
  c(list(name = name, fit_theta = fit_theta, distance_matrix = distance_matrix,
         profile_eval = profile_eval, normalize_data = normalize_data,
         n_obs = n_obs, observation_at = observation_at),
    extras)
}
spec_normalize_data <- function(
  spec, data, control = list(), keep_scale = FALSE) {
  if (keep_scale) return(spec$normalize_data(data, control, keep_scale = TRUE))
  spec$normalize_data(data, control)
}
# Families with `normalize_centers` compute on observations admitted once by
# `spec_normalize_data` and on centers admitted once by `normalize_centers`.
# The other families re-admit their inputs.
spec_admitted_data <- function(spec, data, control = list()) {
  if (is.function(spec$normalize_centers)) data else spec_normalize_data(
    spec, data, control)
}
spec_n_obs <- function(spec, data, control = list()) {
  normalized_data <- spec_admitted_data(spec, data, control)
  spec$n_obs(normalized_data, control)
}
normalize_probability_weights <- function(weights) {
  weights <- as.numeric(weights)
  weights / sum(weights)
}
