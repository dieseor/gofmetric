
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
spec_profile_matrix_eval <- function(spec, omega_grid, t_grid, theta,
                                     control = list()) {
  if (!is.function(spec$profile_matrix_eval)) {
    return(NULL)
  }

  spec$profile_matrix_eval(omega_grid, t_grid, theta, control)
}
spec_sample_profile_matrix_eval <- function(spec, data, distance_matrix, theta,
                                            control = list()) {
  if (!is.function(spec$sample_profile_matrix_eval)) {
    return(NULL)
  }

  spec$sample_profile_matrix_eval(data, distance_matrix, theta, control)
}
spec_sample_profile_sorted_prepare <- function(spec, data,
                                               sorted_distance_matrix, theta,
                                               control = list()) {
  if (!is.function(spec$sample_profile_sorted_prepare)) {
    return(NULL)
  }

  spec$sample_profile_sorted_prepare(
    data = data,
    sorted_distance_matrix = sorted_distance_matrix,
    theta = theta,
    control = control
  )
}
spec_sample_profile_sorted_block_eval <- function(spec, data,
                                                  sorted_distance_matrix, theta,
                                                  row_indices, prepared = NULL,
                                                  control = list()) {
  if (!is.function(spec$sample_profile_sorted_block_eval)) {
    return(NULL)
  }

  spec$sample_profile_sorted_block_eval(
    data = data,
    sorted_distance_matrix = sorted_distance_matrix,
    theta = theta,
    row_indices = row_indices,
    prepared = prepared,
    control = control
  )
}
normalize_probability_weights <- function(weights) {
  weights <- as.numeric(weights)
  weights / sum(weights)
}
