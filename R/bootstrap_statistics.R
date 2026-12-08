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
# Discard nonfinite fits and the objective used for invalid evaluations.
# Select the lowest remaining objective regardless of convergence code.
select_optim_candidate <- function(fits) {
  valid <- which(vapply(fits, function(fit) {
    is.list(fit) && length(fit$value) == 1L && is.finite(fit$value) &&
      fit$value < .Machine$double.xmax / 100 && length(fit$par) > 0L &&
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

run_bootstrap_chunk <- function(weight_chunk, spec, data, null, control,
                                scale_factor, ks_prep = NULL, cvm_prep = NULL,
                                want_ks = FALSE, want_cvm = FALSE,
                                fuse_sample_ks_cvm = FALSE,
                                keep_bootstrap_thetas = FALSE,
                                theta_start = NULL, replicate_indices = NULL,
                                zero_multiplier_rows = integer()) {
  n_reps <- nrow(weight_chunk)
  zero_multiplier <-
    (replicate_indices %||% seq_len(n_reps)) %in% zero_multiplier_rows
  composite_null <- identical(null$type, "composite")
  ks_values <- if (want_ks) numeric(n_reps) else NULL
  cvm_values <- if (want_cvm) numeric(n_reps) else NULL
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
    replicate_index <- if (is.null(replicate_indices)) b else
      as.integer(replicate_indices[[b]])
    normalized_weights <- weight_chunk[b, ]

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
        bootstrap_control$uniform_beta_mixture_n_starts <- 1L
        bootstrap_control$uniform_beta_mixture_optim_control <-
          bootstrap_control$uniform_beta_mixture_bootstrap_optim_control %||%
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
        bootstrap_fit_warnings <<- c(
          bootstrap_fit_warnings, conditionMessage(w))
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
    if (want_ks && !isTRUE(fuse_sample_ks_cvm)) {
      if (identical(ks_prep$ks_grid_mode %||% "",
                    "sample_points_unique_distances")) {
        ks_values[b] <- ks_sample_stat_blocked(
          spec = spec,
          normalized_data = data,
          ks_prep = ks_prep,
          normalized_weights = normalized_weights,
          scale_factor = scale_factor,
          theta_star = if (identical(null$type, "composite")) theta_star else
            NULL,
          null_type = null$type,
          control = control
        )
      } else {
        f_star_grid <- grid_weighted_profile(
          distance_matrix = ks_prep$distance_matrix,
          t_grid = ks_prep$t_grid,
          normalized_weights = normalized_weights,
          sorted_distance_matrix = ks_prep$sorted_distance_matrix,
          order_matrix = ks_prep$order_matrix,
          threshold_index_matrix = ks_prep$threshold_index_matrix
        )

        if (identical(null$type, "simple")) {
          process_star_grid <-
            scale_factor * sqrt(n) * (f_star_grid - ks_prep$empirical_profile)
        } else {
          f_theta_star <- theoretical_profile_matrix(spec = spec,
                                                omega_grid = ks_prep$omega_grid,
                                                t_grid = ks_prep$t_grid,
                                                theta = theta_star,
                                                control = control)
          process_star_grid <- scale_factor * sqrt(n) * (
            (f_star_grid - f_theta_star) -
              (ks_prep$empirical_profile - ks_prep$theoretical_profile)
          )
        }

        ks_values[b] <- max(abs(process_star_grid))
      }
    }

    if (want_cvm) {
      sample_prep <- if (isTRUE(fuse_sample_ks_cvm)) ks_prep else cvm_prep
      f_star_sample <- weighted_sample_profile_matrix(
        order_matrix = sample_prep$order_matrix,
        rank_linear_index = sample_prep$rank_linear_index,
        normalized_weights = normalized_weights
      )
      if (!composite_null) {
        process_star_sample <- scale_factor * sqrt(n) * (
          f_star_sample - sample_prep$empirical_profile
        )
      } else {
        f_theta_star_sample <- theoretical_sample_profile_matrix(
          spec = spec,
          data = data,
          distance_matrix = sample_prep$distance_matrix,
          theta = theta_star,
          control = control
        )
        process_star_sample <- scale_factor * sqrt(n) * (
          (f_star_sample - f_theta_star_sample) -
            (sample_prep$empirical_profile - sample_prep$theoretical_profile)
        )
      }
      if (isTRUE(fuse_sample_ks_cvm)) {
        ks_values[b] <- max(abs(process_star_sample))
      }
      cvm_values[b] <- mean(process_star_sample^2)
    }
  }, error = function(e) {
    stop(sprintf("%s bootstrap replicate %d (%s): %s", spec$name, replicate_index,
                 stage, conditionMessage(e)), call. = FALSE)
  })

  list(fit_warnings = do.call(rbind, fit_warnings), ks = ks_values,
       cvm = cvm_values, theta = theta_values)
}
inference_summary <- function(
  observed_statistics, bootstrap_statistics, alpha) {
  output <- list()

  for (stat_name in names(observed_statistics)) {
    stat_obs <- observed_statistics[[stat_name]]
    stat_boot <- bootstrap_statistics[[stat_name]]

    critical_value <- as.numeric(stats::quantile(
      stat_boot,
      probs = 1 - alpha,
      names = FALSE,
      type = 8
    ))
    # Include the observed statistic in the Monte Carlo rank
    p_value <-
      (1 + sum(stat_boot >= stat_obs)) /
        (length(stat_boot) + 1)

    output[[stat_name]] <- list(observed = stat_obs,
                                critical_value = critical_value,
                                p_value = p_value,
                                reject = isTRUE(p_value <= alpha))
  }

  output
}
build_observed_output <- function(theta_hat, ks_prep, cvm_prep, keep_profiles) {
  output <- list(theta_hat = theta_hat)
  if (keep_profiles) {
    for (stat in c("ks", "cvm")) {
      prep <- if (stat == "ks") ks_prep else cvm_prep
      fields <- intersect(c("empirical_profile", "theoretical_profile"),
                          names(prep))
      profiles <- Filter(Negate(is.null), prep[fields])
      if (length(profiles)) output[[stat]] <- profiles
    }
  }
  output
}
