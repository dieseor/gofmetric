warn_bootstrap_optim <- function(opt, context = NULL) {
  code <- opt$convergence
  if (length(code) == 1L && !is.na(code) && code != 0L) {
    meaning <- switch(as.character(code),
      "1" = "iteration limit reached", "10" = "Nelder-Mead simplex degeneracy",
      "51" = "L-BFGS-B warning", "52" = "L-BFGS-B error", NULL)
    warning(paste(c(context, sprintf("optim convergence code %d", code), meaning, opt$message),
                  collapse = ": "), call. = FALSE)
  }
}
# Multistart selection of the uniform-beta and spherical time mixture estimators: the valid candidate with the
# lowest objective, whatever its convergence code. A candidate is valid when optim returned finite
# parameters and a finite objective below the sentinel that the objectives return for invalid
# evaluations; their parametrizations map finite parameters to admissible ones. NULL when no
# candidate is valid.
select_optim_candidate <- function(fits) {
  valid <- which(vapply(fits, function(fit) {
    is.list(fit) && length(fit$value) == 1L && is.finite(fit$value) &&
      fit$value < .Machine$double.xmax / 100 && length(fit$par) > 0L && all(is.finite(fit$par))
  }, logical(1L)))
  if (!length(valid)) return(NULL)
  converged <- vapply(fits[valid], function(fit) identical(as.integer(fit$convergence), 0L), logical(1L))
  best <- which.min(vapply(fits[valid], `[[`, numeric(1L), "value"))
  list(index = valid[[best]], fit = fits[[valid[[best]]]], n_valid = length(valid),
       n_converged = sum(converged), selected_converged = converged[[best]])
}

run_bootstrap_chunk <- function(weight_chunk,
                                spec,
                                data,
                                null,
                                control,
                                scale_factor,
                                ks_prep = NULL,
                                cvm_prep = NULL,
                                want_ks = FALSE,
                                want_cvm = FALSE,
                                fuse_sample_ks_cvm = FALSE,
                                keep_bootstrap_thetas = FALSE,
                                theta_start = NULL,
                                replicate_indices = NULL,
                                zero_multiplier_rows = integer()) {
  scoped_backend <- distance_profile_backend_from_control(control)
  previous_backend <- distance_profile_backend_current()
  if (!identical(scoped_backend, previous_backend)) {
    if (identical(scoped_backend, "cpp")) ensure_distance_profile_cpp_loaded()
    .distance_profile_cpp_state$active_backend <- scoped_backend
    on.exit({
      .distance_profile_cpp_state$active_backend <- previous_backend
    }, add = TRUE)
  }
  n_reps <- nrow(weight_chunk)
  zero_multiplier <- (replicate_indices %||% seq_len(n_reps)) %in% zero_multiplier_rows
  composite_null <- identical(null$type, "composite")
  ks_values <- if (want_ks) numeric(n_reps) else NULL
  cvm_values <- if (want_cvm) numeric(n_reps) else NULL
  prep_seconds_total <- 0
  loop_seconds_total <- 0
  theta_values <- if (keep_bootstrap_thetas && composite_null) {
    vector("list", n_reps)
  } else {
    NULL
  }
  n <- spec_n_obs(spec, data, control)

  fit_warnings <- list()
  tryCatch(for (b in seq_len(n_reps)) {
    stage <- "replicate preparation"
    replicate_index <- NA_integer_
    replicate_index <- if (is.null(replicate_indices)) b else as.integer(replicate_indices[[b]])
    replicate_start <- proc.time()[["elapsed"]]
    normalized_weights <- weight_chunk[b, ]
    debug_memory_log(
      control,
      sprintf("run_bootstrap_chunk: start replicate %d/%d", replicate_index, n_reps),
      list(
        weight_chunk = weight_chunk,
        normalized_weights = normalized_weights
      )
    )

    theta_star <- NULL
    bootstrap_fit_warnings <- character()
    stage <- "reestimation"
    if (composite_null && zero_multiplier[b]) {
      theta_star <- theta_start
    } else if (composite_null) {
      bootstrap_control <- control
      if (length(control$.gof_refit)) {
        bootstrap_control[names(control$.gof_refit)] <- control$.gof_refit
      }
      if (grepl("^restricted_spiked_normal_", spec$name)) {
        # A finite-sample weighted MLE may attain its supremum at lambda = 0.
        # Allow this boundary value only for restricted-spiked bootstrap refits.
        bootstrap_control$restricted_spiked_allow_boundary_lambda_zero <- TRUE
      }
      if (!is.null(theta_start) && grepl("^uniform_beta_mixture_", spec$name)) {
        bootstrap_control$uniform_beta_mixture_start_theta <- theta_start
        bootstrap_control$uniform_beta_mixture_warm_start_only <- TRUE
        bootstrap_control$uniform_beta_mixture_n_starts <- bootstrap_control$uniform_beta_mixture_bootstrap_n_starts %||% 1L
        bootstrap_control$uniform_beta_mixture_optim_control <- bootstrap_control$uniform_beta_mixture_bootstrap_optim_control %||%
          list(maxit = 80L, reltol = 1e-6)
      }
      theta_star <- withCallingHandlers({
        fit <- spec$fit_theta(data = data, weights = normalized_weights,
                              null = null, control = bootstrap_control)
        if (!length(fit)) stop("fit_theta returned empty parameters.")
        if (is.numeric(fit) && any(!is.finite(fit))) {
          stop("fit_theta returned non-finite parameters.")
        }
        if (is.list(fit)) warn_bootstrap_optim(fit$opt)
        fit
      }, warning = function(w) {
        bootstrap_fit_warnings <<- c(bootstrap_fit_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
      if (length(bootstrap_fit_warnings)) {
        fit_warnings[[length(fit_warnings) + 1L]] <- data.frame(
          replicate = replicate_index, message = bootstrap_fit_warnings,
          stringsAsFactors = FALSE)
      }
    }
    if (!is.null(theta_values)) {
      theta_values[[b]] <- theta_star
    }

    stage <- "profile/statistic evaluation"
    if (isTRUE(fuse_sample_ks_cvm)) {
      f_star_sample <- compute_weighted_sample_profile_matrix(
        order_matrix = ks_prep$order_matrix,
        rank_linear_index = ks_prep$rank_linear_index,
        normalized_weights = normalized_weights
      )
      if (identical(null$type, "simple")) {
        process_star_sample <- scale_factor * sqrt(n) * (
          f_star_sample - ks_prep$empirical_profile
        )
      } else {
        f_theta_star_sample <- compute_theoretical_sample_profile_matrix(
          spec = spec,
          data = data,
          distance_matrix = ks_prep$distance_matrix,
          theta = theta_star,
          control = control
        )
        process_star_sample <- scale_factor * sqrt(n) * (
          (f_star_sample - f_theta_star_sample) -
            (ks_prep$empirical_profile - ks_prep$theoretical_profile)
        )
      }
      ks_values[b] <- max(abs(process_star_sample))
      cvm_values[b] <- mean(process_star_sample^2)
    } else if (want_ks) {
      if (identical(ks_prep$ks_grid_mode %||% "", "sample_points_unique_distances")) {
        ks_values[b] <- compute_ks_sample_stat_blocked(
          spec = spec,
          normalized_data = data,
          ks_prep = ks_prep,
          normalized_weights = normalized_weights,
          scale_factor = scale_factor,
          theta_star = if (identical(null$type, "composite")) theta_star else NULL,
          null_type = null$type,
          control = control
        )
      } else {
        f_star_grid <- compute_grid_weighted_profile(
          distance_matrix = ks_prep$distance_matrix,
          t_grid = ks_prep$t_grid,
          normalized_weights = normalized_weights,
          sorted_distance_matrix = ks_prep$sorted_distance_matrix,
          order_matrix = ks_prep$order_matrix,
          threshold_index_matrix = ks_prep$threshold_index_matrix
        )

        if (identical(null$type, "simple")) {
          process_star_grid <- scale_factor * sqrt(n) * (f_star_grid - ks_prep$empirical_profile)
        } else {
          f_theta_star <- compute_theoretical_profile_matrix(
            spec = spec,
            omega_grid = ks_prep$omega_grid,
            t_grid = ks_prep$t_grid,
            theta = theta_star,
            control = control
          )
          process_star_grid <- scale_factor * sqrt(n) * (
            (f_star_grid - f_theta_star) -
              (ks_prep$empirical_profile - ks_prep$theoretical_profile)
          )
        }

        ks_values[b] <- max(abs(process_star_grid))
      }
    }

    if (want_cvm && !isTRUE(fuse_sample_ks_cvm)) {
      cvm_stat_fast <- spec_cvm_bootstrap_stat(
        spec = spec,
        data = data,
        normalized_weights = normalized_weights,
        theta_star = theta_star,
        cvm_prep = cvm_prep,
        null = null,
        control = control,
        scale_factor = scale_factor
      )
      if (!is.null(cvm_stat_fast)) {
        if (length(cvm_stat_fast) != 1L) stop("Expected one CvM statistic.")
        cvm_values[b] <- cvm_stat_fast
      } else {
        f_star_sample <- compute_weighted_sample_profile_matrix(
          order_matrix = cvm_prep$order_matrix,
          rank_linear_index = cvm_prep$rank_linear_index,
          normalized_weights = normalized_weights
        )
        debug_memory_log(control, sprintf("run_bootstrap_chunk: replicate %d after f_star_sample", b), list(f_star_sample = f_star_sample))

        if (identical(null$type, "simple")) {
          process_star_sample <- scale_factor * sqrt(n) * (f_star_sample - cvm_prep$empirical_profile)
        } else {
          f_theta_star_sample <- compute_theoretical_sample_profile_matrix(
            spec = spec,
            data = data,
            distance_matrix = cvm_prep$distance_matrix,
            theta = theta_star,
            control = control
          )
          debug_memory_log(
            control,
            sprintf("run_bootstrap_chunk: replicate %d after f_theta_star_sample", b),
            list(f_theta_star_sample = f_theta_star_sample)
          )
          process_star_sample <- scale_factor * sqrt(n) * (
            (f_star_sample - f_theta_star_sample) -
              (cvm_prep$empirical_profile - cvm_prep$theoretical_profile)
          )
        }
        debug_memory_log(
          control,
          sprintf("run_bootstrap_chunk: replicate %d after process_star_sample", b),
          list(process_star_sample = process_star_sample)
        )

        cvm_values[b] <- mean(process_star_sample^2)
      }
    }
    loop_seconds_total <- loop_seconds_total + (proc.time()[["elapsed"]] - replicate_start)
  }, error = function(e) {
    stop(sprintf("%s bootstrap replicate %d (%s): %s", spec$name, replicate_index,
                 stage, conditionMessage(e)), call. = FALSE)
  })

  list(
    fit_warnings = do.call(rbind, fit_warnings),
    ks = ks_values,
    cvm = cvm_values,
    theta = theta_values,
    prep_seconds = prep_seconds_total,
    loop_seconds = loop_seconds_total
  )
}
compute_inference_summary <- function(observed_statistics, bootstrap_statistics, alpha) {
  output <- list()

  for (stat_name in names(observed_statistics)) {
    observed_value <- observed_statistics[[stat_name]]
    bootstrap_values <- bootstrap_statistics[[stat_name]]

    critical_value <- as.numeric(stats::quantile(
      bootstrap_values,
      probs = 1 - alpha,
      names = FALSE,
      type = 8
    ))
    p_value <- (1 + sum(bootstrap_values >= observed_value)) / (length(bootstrap_values) + 1)

    output[[stat_name]] <- list(
      observed = observed_value,
      critical_value = critical_value,
      p_value = p_value,
      reject = isTRUE(p_value <= alpha)
    )
  }

  output
}
build_observed_output <- function(theta_hat, ks_prep, cvm_prep, keep_options) {
  output <- list(theta_hat = theta_hat)
  keep_profiles <- isTRUE(keep_options[["observed_profiles"]])

  if (!is.null(ks_prep)) {
    output$ks <- list(statistic = ks_prep$statistic)
    if (keep_options$observed_process) {
      output$ks$process_matrix <- ks_prep$process_matrix
    }
    if (keep_options$observed_process || keep_profiles) {
      output$ks$empirical_profile <- ks_prep$empirical_profile
      output$ks$theoretical_profile <- ks_prep$theoretical_profile
    }
  }

  if (!is.null(cvm_prep)) {
    output$cvm <- list(statistic = cvm_prep$statistic)
    keep_cvm_process <- keep_options$observed_process && !is.null(cvm_prep$process_matrix)
    if (keep_cvm_process) {
      output$cvm$process_matrix <- cvm_prep$process_matrix
      output$cvm$distance_matrix <- cvm_prep$distance_matrix
    }
    if (keep_cvm_process || keep_profiles) {
      output$cvm$empirical_profile <- cvm_prep$empirical_profile
      output$cvm$theoretical_profile <- cvm_prep$theoretical_profile
    }
  }

  output
}

debug_memory_log <- function(control = list(),
                             label,
                             objects = list(),
                             force = FALSE) {
  enabled <- isTRUE(force) || isTRUE(control$cvm_memory_debug %||% FALSE)
  if (!enabled) {
    return(invisible(NULL))
  }

  gc_info <- tryCatch(gc(), error = function(e) NULL)
  gc_summary <- if (is.null(gc_info)) {
    "gc=unavailable"
  } else {
    used_col <- grep("^used", colnames(gc_info), value = TRUE)[1L]
    trigger_col <- grep("^gc trigger", colnames(gc_info), value = TRUE)[1L]
    paste(
      sprintf(
        "%s used=%sMb gc_trigger=%sMb",
        rownames(gc_info),
        format(round(gc_info[, used_col], 1), trim = TRUE),
        format(round(gc_info[, trigger_col], 1), trim = TRUE)
      ),
      collapse = " | "
    )
  }

  message(sprintf("[CvM debug] %s | %s", label, gc_summary))
  if (length(objects) > 0L) {
    for (object_name in names(objects)) {
      obj <- objects[[object_name]]
      dims <- dim(obj)
      dim_text <- if (is.null(dims)) {
        sprintf("length=%d", length(obj))
      } else {
        sprintf("dim=%s", paste(dims, collapse = "x"))
      }
      size_mb <- as.numeric(utils::object.size(obj)) / 1024^2
      message(sprintf(
        "[CvM debug]   %s: %s, size=%.2f Mb, class=%s",
        object_name,
        dim_text,
        size_mb,
        paste(class(obj), collapse = "/")
      ))
    }
  }

  invisible(NULL)
}
