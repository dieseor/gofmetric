# Optional compiled kernels for distance-profile evaluation.
#
# Compiled kernels are provided by the installed gofmetric namespace.
# The R backend remains the default.

.distance_profile_cpp_state <- new.env(parent = emptyenv())
.distance_profile_cpp_state$loaded <- FALSE
.distance_profile_cpp_state$exports <- new.env(parent = emptyenv())
.distance_profile_cpp_state$active_backend <- "r"

check_distance_profile_backend_argument <- function(control) {
  if ("distance_profile_backend" %in% names(control)) {
    stop("Supply `distance_profile_backend` directly as an argument. Remove it from `control`.",
         call. = FALSE)
  }
}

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
call_profile_backend <- function(implementation, call, caller, backend, inherit_backend,
                                 r_only = NULL) {
  force(inherit_backend)
  args <- as.list(call)[-1L]
  args$backend <- NULL
  # Supplied expressions see the caller's backend. Defaults and callbacks run below.
  args <- lapply(args, eval, envir = caller)
  selected <- if (inherit_backend) distance_profile_backend_current() else backend
  selected <- normalize_distance_profile_backend(selected)
  if (!inherit_backend && identical(selected, "cpp") && !is.null(r_only)) {
    stop(sprintf(
      "The C++ distance-profile backend was not retained for '%s' because it did not pass the exactness and end-to-end performance gates.",
      r_only
    ), call. = FALSE)
  }
  profile_frame <- parent.frame()
  with_distance_profile_backend(selected, do.call(implementation, args, envir = profile_frame))
}
