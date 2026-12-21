#' Resolve the number of independent Stan chain processes.
#'
#' This policy deliberately uses the user's \code{mc.cores} option as the
#' default ceiling. It does not inspect host CPU topology or alter
#' within-chain threading. An explicit \code{stan_options$cores} value is
#' validated and retained unchanged.
#'
#' @keywords internal
.resolve_stan_cores <- function(stan_options = list(), chains = 1L) {
  validate_count <- function(value, label) {
    valid <- is.numeric(value) && length(value) == 1L &&
      !is.na(value) && is.finite(value) && value >= 1 &&
      value <= .Machine$integer.max && value == floor(value)
    if (!isTRUE(valid)) {
      stop("'", label, "' must be a positive finite integer.",
           call. = FALSE)
    }
    as.integer(value)
  }

  resolved_chains <- validate_count(chains, "stan_options$chains")
  explicit <- "cores" %in% names(stan_options) &&
    !is.null(stan_options$cores)
  if (explicit) return(validate_count(stan_options$cores,
                                      "stan_options$cores"))

  option_cores <- getOption("mc.cores", 1L)
  if (is.null(option_cores)) option_cores <- 1L
  option_cores <- validate_count(option_cores, "getOption('mc.cores')")
  min(resolved_chains, option_cores)
}

## This verifies that a CmdStan process yielded usable draws.  Convergence
## diagnostics are evaluated separately and never inferred from this check.
.assert_stan_sampling_contract <- function(stanfit, requested_chains,
                                           inference = "hmc") {
  .cmdstan_assert_fit(stanfit, inference, requested_chains)
}


.resolve_sampler_options <- function(stan_options, n_obs) {
  # Default Stan options. Defaults favor stable geometry; users can relax these
  # when a particular application is well behaved.
  default_stan <- list(
    chains  = 4L,
    iter    = 2000L,
    warmup  = 1000L,
    cores   = 1L,
    refresh = 200L,
    control = list(adapt_delta = 0.95, max_treedepth = 13L)
  )
  for (nm in names(stan_options)) {
    if (identical(nm, "control") && is.list(stan_options[[nm]])) {
      default_stan$control <- utils::modifyList(
        default_stan$control, stan_options[[nm]], keep.null = TRUE)
    } else {
      default_stan[[nm]] <- stan_options[[nm]]
    }
  }
  ## Keep the chain count needed for the default core policy even when a
  ## caller explicitly supplies chains = NULL.  A non-NULL cores entry is
  ## validated and takes precedence over this policy.
  if (is.null(default_stan$chains)) default_stan$chains <- 4L
  default_stan$cores <- .resolve_stan_cores(
    stan_options = stan_options,
    chains = default_stan$chains
  )

  # Convenience: allow adapt_delta and max_treedepth at top level
  control_params <- c("adapt_delta", "max_treedepth")
  found <- intersect(names(default_stan), control_params)
  if (length(found) > 0L) {
    if (is.null(default_stan$control)) default_stan$control <- list()
    for (p in found) {
      default_stan$control[[p]] <- default_stan[[p]]
      default_stan[[p]] <- NULL
    }
  }

  threads_per_chain <- default_stan$threads_per_chain
  if (is.null(threads_per_chain)) {
    threads_per_chain <- getOption("antitrustBayes.threads_per_chain", 1L)
  }
  target_chunks <- max(1L, as.integer(default_stan$chains) * as.integer(threads_per_chain))
  grainsize <- if (!is.null(default_stan$grainsize)) {
    as.integer(default_stan$grainsize)
  } else {
    max(1L, ceiling(n_obs / target_chunks))
  }
  default_stan$threads_per_chain <- threads_per_chain
  default_stan$grainsize <- NULL
  list(options = default_stan, grainsize = grainsize)
}

.resolve_stan_kernel <- function(stan_kernel, stan_data) {
  if (stan_data$share_basis == 1L && stan_data$likelihood_mode != 3L) {
    if (stan_kernel == "logit_stackelberg" && .uses_balanced_panel_kernel(stan_data)) {
      stan_kernel <- "logit_ordered_panel"
    } else {
      stan_kernel <- paste0(stan_kernel, "_relative_panel")
    }
  }
  if (stan_kernel %in% .bayes_ordered_k_kernels && any(stan_data$partition_prior_probability == 0)) {
    stan_kernel <- paste0(stan_kernel, "_sparse")
  }
  stan_kernel
}

.run_estimation_backend <- function(stan_kernel, stan_data, backend, inference,
                                    default_stan, nutpie_options, pathfinder_options) {
  # Both backends receive the exact declared data from the unchanged kernel.
  # CmdStan follows its existing compile/sample path, including Pathfinder.
  if (backend == "cmdstanr") {
    stan_mod <- .cmdstan_model_for_kernel(stan_kernel)
    stan_data_names <- names(stan_mod$variables()$data)
  } else {
    stan_data_names <- .nutpie_stan_data_fields(stan_kernel)
    stan_mod <- .nutpie_model_for_kernel(stan_kernel)
  }
  missing_stan_data <- setdiff(stan_data_names, names(stan_data))
  if (length(missing_stan_data)) {
    stop("Prepared data are missing Stan field(s): ",
         paste(missing_stan_data, collapse = ", "), ".", call. = FALSE)
  }
  cmdstan_data <- stan_data[stan_data_names]
  if (backend == "nutpie") {
    stanfit <- .nutpie_sample(stan_mod, cmdstan_data, default_stan, nutpie_options)
  } else if (identical(inference, "hmc")) {
    stanfit <- do.call(stan_mod$sample, c(
      list(data = cmdstan_data), .cmdstan_sample_options(default_stan)
    ))
  } else {
    stanfit <- do.call(stan_mod$pathfinder, c(
      list(data = cmdstan_data),
      .cmdstan_pathfinder_options(pathfinder_options)
    ))
  }
  .bayes_backend_sampling_contract(stanfit,
    requested_chains = default_stan$chains, inference = inference)
  # Materialize retained draws so saveRDS() survives removal of sampler files.
  retained_shape <- dim(.bayes_backend_draws(stanfit))
  native_metadata <- .bayes_backend_provenance(stanfit)$metadata
  list(fit = stanfit, fields = stan_data_names, data = cmdstan_data,
       retained_shape = retained_shape, native_metadata = native_metadata)
}
