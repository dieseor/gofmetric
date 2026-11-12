
`%||%` <- function(lhs, rhs) {
  if (is.null(lhs)) {
    rhs
  } else {
    lhs
  }
}


new_model_spec <- function(name,
                           fit_theta,
                           distance_matrix,
                           profile_eval,
                           normalize_data = NULL,
                           n_obs = NULL,
                           observation_at = NULL,
                           extras = list()) {
  spec <- c(
    list(
      name = name,
      fit_theta = fit_theta,
      distance_matrix = distance_matrix,
      profile_eval = profile_eval,
      normalize_data = normalize_data,
      n_obs = n_obs,
      observation_at = observation_at
    ),
    extras
  )

  class(spec) <- c("gof_model_spec", "list")
  validate_model_spec(spec)
  spec
}


validate_model_spec <- function(spec) {
  if (!is.list(spec)) {
    stop("`spec` must be a list.")
  }

  required_fields <- c("name", "fit_theta", "distance_matrix", "profile_eval")
  missing_fields <- required_fields[!vapply(required_fields, function(field) {
    !is.null(spec[[field]])
  }, logical(1))]

  if (length(missing_fields) > 0) {
    stop(sprintf(
      "Model spec is missing required fields: %s",
      paste(missing_fields, collapse = ", ")
    ))
  }

  function_fields <- c("fit_theta", "distance_matrix", "profile_eval")
  invalid_functions <- function_fields[!vapply(function_fields, function(field) {
    is.function(spec[[field]])
  }, logical(1))]

  if (length(invalid_functions) > 0) {
    stop(sprintf(
      "Model spec fields must be functions: %s",
      paste(invalid_functions, collapse = ", ")
    ))
  }

  invisible(spec)
}


spec_normalize_data <- function(spec, data, control = list()) {
  if (is.function(spec$normalize_data)) {
    return(spec$normalize_data(data, control))
  }
  data
}


spec_n_obs_normalized <- function(spec, normalized_data, control = list()) {
  if (is.function(spec$n_obs)) {
    return(spec$n_obs(normalized_data, control))
  }

  if (is.matrix(normalized_data) || is.data.frame(normalized_data)) {
    return(nrow(normalized_data))
  }

  length(normalized_data)
}


spec_n_obs <- function(spec, data, control = list()) {
  normalized_data <- spec_normalize_data(spec, data, control)
  spec_n_obs_normalized(spec, normalized_data, control)
}


spec_observation_at_normalized <- function(spec, normalized_data, idx, control = list()) {
  if (is.function(spec$observation_at)) {
    return(spec$observation_at(normalized_data, idx, control))
  }

  if (is.matrix(normalized_data) || is.data.frame(normalized_data)) {
    return(as.numeric(normalized_data[idx, , drop = TRUE]))
  }

  normalized_data[[idx]]
}


spec_observation_at <- function(spec, data, idx, control = list()) {
  normalized_data <- spec_normalize_data(spec, data, control)
  spec_observation_at_normalized(spec, normalized_data, idx, control)
}


spec_profile_matrix_eval <- function(spec,
                                     omega_grid,
                                     t_grid,
                                     theta,
                                     control = list()) {
  if (!is.function(spec$profile_matrix_eval)) {
    return(NULL)
  }

  spec$profile_matrix_eval(omega_grid, t_grid, theta, control)
}


spec_sample_profile_matrix_eval <- function(spec,
                                            data,
                                            distance_matrix,
                                            theta,
                                            control = list()) {
  if (!is.function(spec$sample_profile_matrix_eval)) {
    return(NULL)
  }

  spec$sample_profile_matrix_eval(data, distance_matrix, theta, control)
}


spec_sample_profile_sorted_prepare <- function(spec,
                                               data,
                                               sorted_distance_matrix,
                                               theta,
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


spec_sample_profile_sorted_block_eval <- function(spec,
                                                  data,
                                                  sorted_distance_matrix,
                                                  theta,
                                                  row_indices,
                                                  prepared = NULL,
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


spec_cvm_prepare <- function(spec,
                             data,
                             theta_hat,
                             control = list()) {
  if (!is.function(spec$cvm_prepare)) {
    return(NULL)
  }

  spec$cvm_prepare(data, theta_hat, control)
}


spec_fast_multiplier_prepare <- function(spec,
                                         data,
                                         theta_hat,
                                         ks_prep = NULL,
                                         cvm_prep = NULL,
                                         control = list()) {
  if (!is.function(spec$fast_multiplier_prepare)) {
    return(NULL)
  }

  spec$fast_multiplier_prepare(
    data = data,
    theta_hat = theta_hat,
    ks_prep = ks_prep,
    cvm_prep = cvm_prep,
    control = control
  )
}


spec_cvm_bootstrap_stat <- function(spec,
                                    data,
                                    normalized_weights,
                                    theta_star,
                                    cvm_prep,
                                    null,
                                    control = list(),
                                    scale_factor = 1) {
  if (!is.function(spec$cvm_bootstrap_stat)) {
    return(NULL)
  }

  spec$cvm_bootstrap_stat(
    data = data,
    normalized_weights = normalized_weights,
    theta_star = theta_star,
    cvm_prep = cvm_prep,
    null = null,
    control = control,
    scale_factor = scale_factor
  )
}


normalize_probability_weights <- function(weights, n_expected = NULL) {
  weights <- as.numeric(weights)

  if (!is.null(n_expected) && length(weights) != n_expected) {
    stop("`weights` has incompatible length.")
  }
  if (length(weights) == 0) {
    stop("`weights` cannot be empty.")
  }
  if (any(!is.finite(weights))) {
    stop("`weights` must be finite.")
  }
  if (any(weights < 0)) {
    stop("`weights` must be nonnegative.")
  }

  total_weight <- sum(weights)
  if (total_weight <= 0) {
    stop("`weights` must have strictly positive sum.")
  }

  weights / total_weight
}


# Optional compiled kernels for distance-profile evaluation.
#
# Compiled kernels are provided by the installed gofmetric namespace.
# The R backend remains the default.

.distance_profile_cpp_state <- new.env(parent = emptyenv())


.distance_profile_cpp_state$loaded <- FALSE


.distance_profile_cpp_state$exports <- new.env(parent = emptyenv())


.distance_profile_cpp_state$active_backend <- "r"


normalize_distance_profile_backend <- function(backend = c("r", "cpp")) {
  backend <- tolower(as.character(backend))
  if (length(backend) > 1L) {
    backend <- backend[[1L]]
  }
  if (length(backend) != 1L || is.na(backend) || !backend %in% c("r", "cpp")) {
    stop("`distance_profile_backend` must be either 'r' or 'cpp'.")
  }
  backend
}


distance_profile_backend_from_control <- function(control = list()) {
  value <- control$distance_profile_backend
  if (is.null(value)) value <- "r"
  normalize_distance_profile_backend(value)
}


distance_profile_backend_current <- function() {
  .distance_profile_cpp_state$active_backend
}


with_distance_profile_backend <- function(backend, expr) {
  backend <- normalize_distance_profile_backend(backend)
  previous <- .distance_profile_cpp_state$active_backend
  on.exit({
    .distance_profile_cpp_state$active_backend <- previous
  }, add = TRUE)
  if (identical(backend, "cpp")) {
    ensure_distance_profile_cpp_loaded()
  }
  .distance_profile_cpp_state$active_backend <- backend
  eval.parent(substitute(expr))
}


ensure_distance_profile_cpp_loaded <- function() {
  if (isTRUE(.distance_profile_cpp_state$loaded)) {
    return(invisible(.distance_profile_cpp_state$exports))
  }
  home <- topenv(environment(ensure_distance_profile_cpp_loaded))
  if (!isNamespace(home)) {
    stop("The C++ distance-profile backend requires the installed gofmetric package namespace.",
         call. = FALSE)
  }
  .distance_profile_cpp_state$exports <- home
  .distance_profile_cpp_state$loaded <- TRUE
  invisible(.distance_profile_cpp_state$exports)
}


distance_profile_cpp_is_loaded <- function() {
  isTRUE(.distance_profile_cpp_state$loaded)
}


distance_profile_cpp_supports_spec <- function(spec_name) {
  spec_name <- as.character(spec_name)
  length(spec_name) == 1L && !is.na(spec_name) && (
    identical(spec_name, "normal") ||
      grepl("^sunspots_joint_time_space_(asymmetric|shared)$", spec_name)
  )
}


assert_distance_profile_cpp_spec_available <- function(spec_name) {
  spec_name <- as.character(spec_name)
  if (!distance_profile_cpp_supports_spec(spec_name)) {
    stop(sprintf(
      "The C++ distance-profile backend was not retained for model '%s' because it did not pass the exactness and end-to-end performance gates.",
      paste(spec_name, collapse = ", ")
    ), call. = FALSE)
  }
  invisible(TRUE)
}


distance_profile_cpp_call <- function(name, ...) {
  exports <- ensure_distance_profile_cpp_loaded()
  if (!exists(name, envir = exports, mode = "function", inherits = FALSE)) {
    stop(sprintf("C++ distance-profile kernel '%s' is not available.", name))
  }
  get(name, envir = exports, inherits = FALSE)(...)
}
