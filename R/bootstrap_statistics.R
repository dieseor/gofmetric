warn_bootstrap_optim <- function(opt, context = NULL) {
  code <- opt$convergence
  if (length(code) == 1L && !is.na(code) && code != 0L) {
    meaning <- switch(as.character(code),
      "1" = "iteration limit reached", "10" = "Nelder-Mead simplex degeneracy",
      "51" = "L-BFGS-B warning", "52" = "L-BFGS-B error", NULL)
    warning(paste(c(context, sprintf("optim convergence code %d", code),
                    meaning, opt$message),
                  collapse = ": "), call. = FALSE)
  }
}
# Value of an invalid evaluation of an optim objective: large but finite, with
# room below double.xmax
optim_penalty <- .Machine$double.xmax / 100
# The objective f with its nonfinite values replaced by the penalty
penalized <- function(f) {
  function(par) {
    value <- f(par)
    if (is.finite(value)) value else optim_penalty
  }
}
# Reject nonfinite fits and the penalty for invalid evaluations. Select the
# lowest remaining objective regardless of convergence code.
select_optim_candidate <- function(fits) {
  valid <- which(vapply(fits, function(fit) {
    is.list(fit) && length(fit$value) == 1L && is.finite(fit$value) &&
      fit$value < optim_penalty && length(fit$par) > 0L &&
        all(is.finite(fit$par))
  }, logical(1L)))
  if (!length(valid)) return(NULL)
  converged <- vapply(fits[valid],
                      function(fit) identical(as.integer(fit$convergence), 0L),
                      logical(1L))
  best <- which.min(vapply(fits[valid], `[[`, numeric(1L), "value"))
  list(index = valid[[best]], fit = fits[[valid[[best]]]],
       n_valid = length(valid), n_converged = sum(converged),
       selected_converged = converged[[best]])
}
# Selection among optim(start, ...) from each start; runs that fail are invalid
optim_multistart <- function(starts, ...) {
  select_optim_candidate(lapply(starts, function(start) {
    try(optim(start, ...), silent = TRUE)
  }))
}

run_bootstrap_chunk <- function(weight_chunk, replicate_indices, spec, data,
                                null, control, prep, keep_thetas,
                                theta_start) {
  n_reps <- nrow(weight_chunk)
  n <- ncol(weight_chunk)
  composite_null <- null$type == "composite"
  ks_values <- cvm_values <- numeric(n_reps)
  theta_values <- if (keep_thetas && composite_null) vector("list", n_reps)
  # Refits read their start and optim options from optim_control$refit.
  # Some models start them from the observed estimate by default.
  bootstrap_control <- control
  bootstrap_control$theta_start <-
    control$optim_control$refit$theta_start %||%
      if (isTRUE(spec$refit_from_estimate)) theta_start
  bootstrap_control$optim <- control$optim_control$refit$optim
  # Re-estimated process at the sample points: the centered difference
  # (F_n^* - F_{theta_hat^*}) - (F_n - F_{theta_hat}) scaled by sqrt(n). A
  # simple null subtracts no null profiles.
  observed_difference <- prep$empirical_profile -
    if (composite_null) prep$theoretical_profile else 0

  fit_warnings <- list()
  tryCatch(for (b in seq_len(n_reps)) {
    replicate_index <- replicate_indices[[b]]
    normalized_weights <- weight_chunk[b, ]

    stage <- "reestimation"
    if (composite_null) {
      bootstrap_fit_warnings <- character()
      theta_star <- withCallingHandlers({
        fit <- spec$fit_theta(data = data, weights = normalized_weights,
                              null = null, control = bootstrap_control)
        warn_bootstrap_optim(fit$opt)
        fit
      }, warning = function(w) {
        bootstrap_fit_warnings <<- c(
          bootstrap_fit_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
      if (length(bootstrap_fit_warnings)) {
        fit_warnings[[length(fit_warnings) + 1L]] <- data.frame(
          replicate = replicate_index, message = bootstrap_fit_warnings,
          stringsAsFactors = FALSE)
      }
      if (!is.null(theta_values)) {
        theta_values[[b]] <- theta_star
      }
    }

    stage <- "profile/statistic evaluation"
    f_star_sample <- weighted_sample_profile_rows(
      prep$order_matrix, prep$rank_matrix, normalized_weights)
    f_theta_star_sample <- if (composite_null) {
      spec$sample_profile_matrix_eval(data, prep$distance_matrix, theta_star,
                                      control)
    } else 0
    process_star_sample <- sqrt(n) *
      ((f_star_sample - f_theta_star_sample) - observed_difference)
    ks_values[b] <- max(abs(process_star_sample))
    cvm_values[b] <- mean(process_star_sample^2)
  }, error = function(e) {
    stop(sprintf("%s bootstrap replicate %d (%s): %s", spec$name, replicate_index,
                 stage, conditionMessage(e)), call. = FALSE)
  })

  list(
    fit_warnings = do.call(rbind, fit_warnings),
    ks = ks_values,
    cvm = cvm_values,
    theta = theta_values
  )
}
# p-values and critical values. Stop if a replicate is not finite, as the
# p-value would be wrong.
inference_summary <- function(observed, bootstrap, alpha, label) {
  Map(function(stat, value, replicates) {
    invalid <- which(!is.finite(replicates))
    if (length(invalid)) {
      stop(sprintf("%s bootstrap replicate %d (%s statistic): %s", label,
                   invalid[[1L]], stat, "non-finite value."), call. = FALSE)
    }
    # Include the observed statistic in the Monte Carlo rank
    p_value <- (1 + sum(replicates >= value)) / (length(replicates) + 1)
    list(observed = value,
         critical_value = quantile(replicates, probs = 1 - alpha,
                                   names = FALSE, type = 8),
         p_value = p_value,
         reject = p_value <= alpha)
  }, names(observed), observed, bootstrap[names(observed)])
}
