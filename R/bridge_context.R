.bayes_bridge_data <- function(fit, fields = fit@metadata$stan_data_fields) {
  if (!is.character(fields) || !length(fields) || anyNA(fields) ||
      anyDuplicated(fields) || !all(fields %in% names(fit@stan_data))) {
    stop("Saved fit has no valid Stan data field contract for bridge sampling.",
         call. = FALSE)
  }
  data <- fit@stan_data[fields]
  saved_hash <- fit@metadata$stan_data_hash
  if (!is.character(saved_hash) || length(saved_hash) != 1L ||
      !identical(saved_hash, digest::digest(data, algo = "sha256"))) {
    stop("Saved Stan data differ from the data used for fitting; bridge evidence is unavailable.",
         call. = FALSE)
  }
  data
}

## These two wrappers keep the restoration boundary testable without compiling
## a model or loading a native library in ordinary tests.
.bayes_nutpie_bridge_client_version <- function() {
  if (!requireNamespace("bridgestan", quietly = TRUE)) {
    stop("Nutpie bridge target evaluation requires the optional 'bridgestan' R package.",
         call. = FALSE)
  }
  as.character(utils::packageVersion("bridgestan"))
}

.bayes_nutpie_bridge_model <- function(lib, data_file, seed) {
  bridgestan::StanModel$new(lib, data_file, as.integer(seed))
}

.bayes_nutpie_bridge_library_alias <- function(lib, expected_hash) {
  if (!is.character(expected_hash) || length(expected_hash) != 1L ||
      is.na(expected_hash) || !grepl("^[0-9a-f]{64}$", expected_hash) ||
      !identical(expected_hash, digest::digest(file = lib, algo = "sha256"))) {
    stop("Nutpie evidence library changed before native loading.", call. = FALSE)
  }
  directory <- file.path(.nutpie_cache_base(), "bridge-evidence", "loaded", expected_hash)
  if (!dir.exists(directory) && !dir.create(directory, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create the Nutpie evidence loader cache: ", directory, call. = FALSE)
  }
  ## BridgeStan R resolves C symbols by DLL basename. Every library, including
  ## a valid saved library, needs a content-specific name to avoid stale images.
  ## Keep copies in the external cache; the source artifact may be read only.
  alias <- file.path(directory, paste0("antitrustBayes_", expected_hash, ".", tools::file_ext(lib)))
  if (!file.exists(alias)) {
    staging <- tempfile("library-", tmpdir = directory)
    on.exit(unlink(staging), add = TRUE)
    if (!file.copy(lib, staging) ||
        !identical(expected_hash, digest::digest(file = staging, algo = "sha256"))) {
      stop("Cannot retain a verified Nutpie evidence library copy.", call. = FALSE)
    }
    if (!file.exists(alias) && !file.rename(staging, alias) && !file.exists(alias)) {
      stop("Cannot publish the verified Nutpie evidence library copy in the external cache.",
           call. = FALSE)
    }
  }
  if (!identical(expected_hash, digest::digest(file = alias, algo = "sha256"))) {
    stop("Nutpie evidence loader-cache library failed its integrity check.", call. = FALSE)
  }
  normalizePath(alias, mustWork = TRUE)
}

.bayes_nutpie_bridge_load <- function(lib, data_file, seed, client_version, expected_hash) {
  alias <- .bayes_nutpie_bridge_library_alias(lib, expected_hash)
  model <- .bayes_nutpie_bridge_model(alias, data_file, seed)
  version <- model$model_version()
  native_version <- paste(version$major, version$minor, version$patch, sep = ".")
  if (!identical(native_version, client_version)) {
    stop("Normalized Nutpie target evaluation requires a 'bridgestan' R package matching ",
         "the restored model ABI (", native_version, "); installed client is ",
         client_version, ".", call. = FALSE)
  }
  list(model = model, path = alias, hash = expected_hash, bridgestan_version = native_version,
       model_info = tryCatch(model$model_info(), error = function(e) NA_character_))
}

## Rebuild through the ordinary external cache. Integrity/load failures use a
## fresh cache namespace so nutpieR cannot return the rejected cached binary.
.bayes_nutpie_bridge_rebuild <- function(kernel, fresh = FALSE,
                                         model_spec_version = NULL) {
  base <- file.path(.nutpie_cache_base(), "bridge-evidence")
  if (!dir.exists(base) && !dir.create(base, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create Nutpie evidence restoration cache: ", base, call. = FALSE)
  }
  if (fresh) base <- tempfile("rebuild-", tmpdir = base)
  old <- options(antitrustBayes.nutpie_cache = base)
  on.exit(options(old), add = TRUE)
  compiled <- if (is.null(model_spec_version)) .nutpie_model_for_kernel(kernel) else
    .nutpie_model_for_kernel(kernel, model_spec_version)
  lib <- compiled$metadata$lib_path
  hash <- compiled$metadata$lib_hash
  if (!is.character(lib) || length(lib) != 1L || is.na(lib) || !file.exists(lib) ||
      !identical(hash, digest::digest(file = lib, algo = "sha256"))) {
    stop("Reconstructed Nutpie evidence library failed its integrity check.", call. = FALSE)
  }
  compiled$metadata$compiled_lib_path <- lib
  compiled
}

## Restore a normalized target from a verified binary, or reconstruct the same
## installed Stan kernel when the saved artifact cannot be used. Source/data
## validation always precedes native loading or compilation. No sampling occurs.
.bayes_nutpie_bridge_context <- function(fit, contract = NULL) {
  checked <- .bayes_nutpie_evidence_contract(fit)
  if (!is.null(contract) && !identical(contract, checked)) {
    stop("Supplied Nutpie evidence contract differs from current verified provenance.",
         call. = FALSE)
  }
  contract <- checked
  .nutpie_assert_fit(fit@stanfit, "hmc")
  native <- fit@stanfit$metadata
  data <- .bayes_bridge_data(fit)
  if (!identical(native$stan_data_hash, fit@metadata$stan_data_hash)) {
    stop("Nutpie draw provenance and saved Stan data hashes differ.",
         call. = FALSE)
  }
  data_file <- tempfile("antitrustBayes-nutpie-bridge-", fileext = ".json")
  on.exit(unlink(data_file), add = TRUE)
  cmdstanr::write_stan_json(data, file = data_file)
  json <- paste(readLines(data_file, warn = FALSE), collapse = "\n")
  if (!identical(native$data_json, json) ||
      !identical(native$data_json_hash, digest::digest(json, algo = "sha256"))) {
    stop("Nutpie serialized Stan data differ from the data used for fitting.",
         call. = FALSE)
  }
  seed <- native$seed
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != as.integer(seed)) {
    stop("Nutpie fit has no valid saved model-construction seed.", call. = FALSE)
  }
  client_version <- .bayes_nutpie_bridge_client_version()
  lib <- native$lib_path
  usable_path <- is.character(lib) && length(lib) == 1L && !is.na(lib) &&
    file.exists(lib) && grepl("\\.(so|dll|dylib)$", lib)
  actual_hash <- if (usable_path) digest::digest(file = lib, algo = "sha256") else NA_character_
  reason <- if (!usable_path) "saved_library_unavailable" else
    if (!identical(native$lib_hash, actual_hash)) "saved_library_hash_mismatch" else
      if (is.character(native$platform) && length(native$platform) == 1L &&
          !is.na(native$platform) && !identical(native$platform, R.version$platform))
        "saved_library_platform_mismatch" else NULL
  original <- list(path = lib, expected_hash = native$lib_hash,
    observed_hash = actual_hash, platform = native$platform,
    bridgestan_version = native$bridgestan_version,
    nutpieR_version = native$nutpie_version,
    compile_args = native$compile_args, stanc_args = native$stanc_args)
  loaded <- NULL
  if (is.null(reason)) {
    loaded <- tryCatch(.bayes_nutpie_bridge_load(lib, data_file, seed, client_version, native$lib_hash),
      error = function(e) {
        reason <<- paste0("saved_library_load_failed: ", conditionMessage(e))
        NULL
      })
  }
  rebuilt <- is.null(loaded)
  artifact <- native
  if (rebuilt) {
    rebuild_args <- list(kernel = contract$kernel,
      fresh = !identical(reason, "saved_library_unavailable"))
    if (identical(as.integer(contract$model_spec_version), 14L))
      rebuild_args$model_spec_version <- 14L
    model <- do.call(.bayes_nutpie_bridge_rebuild, rebuild_args)
    artifact <- model$metadata
    rebuilt_lib <- artifact$lib_path
    if (!identical(artifact$source_hash, contract$current_hash) ||
        !is.character(rebuilt_lib) || length(rebuilt_lib) != 1L ||
        is.na(rebuilt_lib) || !file.exists(rebuilt_lib) ||
        !identical(artifact$lib_hash, digest::digest(file = rebuilt_lib, algo = "sha256"))) {
      stop("Reconstructed Nutpie evidence artifact failed source/library integrity checks.",
           call. = FALSE)
    }
    loaded <- .bayes_nutpie_bridge_load(rebuilt_lib, data_file, seed, client_version, artifact$lib_hash)
  }
  context <- .bayes_nutpie_bridge_context_from_model(fit, loaded$model, contract,
    verify_sampler_density = TRUE)
  context$migration <- rebuilt
  context$restoration <- list(method = if (rebuilt) "reconstructed" else "saved_library",
    reason = if (rebuilt) reason else "saved_library_verified",
    original_artifact = original,
    restored_artifact = list(path = loaded$path,
      compiled_path = artifact$compiled_lib_path %||% artifact$lib_path, hash = loaded$hash,
      platform = R.version$platform, source_hash = artifact$source_hash,
      bridgestan_version = loaded$bridgestan_version,
      bridgestan_client_version = client_version, model_info = loaded$model_info,
      nutpieR_version = artifact$nutpie_version,
      nutpie_remote_sha = artifact$nutpie_remote_sha,
      compile_args = artifact$compile_args, stanc_args = artifact$stanc_args,
      compile_lookup_seconds = if (rebuilt) artifact$compile_time else NA_real_))
  context
}

.bayes_nutpie_bridge_context_from_model <- function(fit, model, contract,
                                                     verify_sampler_density = FALSE) {
  raw_names <- as.character(unlist(model$param_names(
    include_tp = FALSE, include_gq = FALSE), use.names = FALSE))
  ## BridgeStan uses dots for indices; retained draws use Stan bracket names.
  bracket_name <- function(x) vapply(strsplit(x, ".", fixed = TRUE), function(y) {
    if (length(y) == 1L) y else paste0(y[[1L]], "[",
                                      paste(y[-1L], collapse = ","), "]")
  }, character(1))
  parameter_names <- bracket_name(raw_names)
  unc_names <- as.character(unlist(model$param_unc_names(), use.names = FALSE))
  if (!length(parameter_names) || anyNA(parameter_names) ||
      any(!nzchar(parameter_names)) ||
      anyDuplicated(parameter_names) || !length(unc_names) ||
      anyNA(unc_names) || any(!nzchar(unc_names)) || anyDuplicated(unc_names) ||
      length(unc_names) != model$param_unc_num()) {
    stop("BridgeStan returned an invalid parameter-coordinate contract.", call. = FALSE)
  }
  draws <- as.array(.bayes_backend_draws(fit@stanfit, format = "draws_array"))
  columns <- dimnames(draws)[[3L]]
  if (anyNA(columns) || anyDuplicated(columns) ||
      !all(parameter_names %in% columns)) {
    stop("Nutpie posterior is missing required Stan parameter coordinates.", call. = FALSE)
  }
  constrained <- matrix(draws[, , match(parameter_names, columns), drop = FALSE],
                        ncol = length(parameter_names))
  unconstrained <- t(matrix(vapply(seq_len(nrow(constrained)), function(i) {
    q <- as.numeric(model$param_unconstrain(constrained[i, ]))
    if (length(q) != length(unc_names) || any(!is.finite(q))) {
      stop("BridgeStan produced invalid unconstrained posterior coordinates.",
           call. = FALSE)
    }
    restored <- as.numeric(model$param_constrain(
      q, include_tp = FALSE, include_gq = FALSE))
    if (!isTRUE(all.equal(restored, constrained[i, ],
                          tolerance = 1e-8, check.attributes = FALSE))) {
      stop("Nutpie constrained/unconstrained parameter round trip failed.",
           call. = FALSE)
    }
    q
  }, numeric(length(unc_names))), nrow = length(unc_names)))
  colnames(unconstrained) <- unc_names
  log_posterior <- function(q, data) {
    value <- model$log_density(as.numeric(q), propto = FALSE, jacobian = TRUE)
    if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
        value == Inf) {
      stop("BridgeStan returned an invalid normalized log density.", call. = FALSE)
    }
    as.numeric(value)
  }
  values <- vapply(seq_len(nrow(unconstrained)), function(i)
    log_posterior(unconstrained[i, ], NULL), numeric(1))
  if (any(!is.finite(values))) {
    stop("Normalized BridgeStan density is non-finite at retained posterior draws.",
         call. = FALSE)
  }
  sampler_check <- NULL
  if (isTRUE(verify_sampler_density)) {
    if (!"lp__" %in% columns) {
      stop("Reconstructed Nutpie target requires saved sampler log densities for verification.",
           call. = FALSE)
    }
    recorded <- as.numeric(draws[, , "lp__"])
    evaluated <- vapply(seq_len(nrow(unconstrained)), function(i)
      as.numeric(model$log_density(unconstrained[i, ], propto = TRUE, jacobian = TRUE)), numeric(1))
    tolerance <- 1e-7 + 1e-9 * pmax(1, abs(recorded), abs(evaluated))
    if (any(!is.finite(recorded)) || any(!is.finite(evaluated)) ||
        any(abs(recorded - evaluated) > tolerance)) {
      stop("Reconstructed Nutpie target disagrees with saved sampler log densities.",
           call. = FALSE)
    }
    sampler_check <- list(points = length(recorded),
      max_absolute_difference = max(abs(recorded - evaluated)),
      tolerance = "1e-7 + 1e-9 * max(1, abs(saved), abs(restored))",
      propto = TRUE, jacobian = TRUE)
  }
  bounds <- stats::setNames(rep(Inf, length(unc_names)), unc_names)
  list(
    samples = unconstrained,
    bridge_args = list(log_posterior = log_posterior, data = NULL,
                       lb = -bounds, ub = bounds, cores = 1L),
    log_posterior = log_posterior,
    sampler_density_verification = sampler_check,
    constrained_parameter_names = parameter_names,
    draw_index = data.frame(
      iteration = rep(seq_len(dim(draws)[[1L]]), dim(draws)[[2L]]),
      chain = rep(seq_len(dim(draws)[[2L]]), each = dim(draws)[[1L]])),
    source = "nutpie_bridgestan_normalized_unconstrained",
    backend = "nutpie", kernel = contract$kernel,
    saved_hash = contract$saved_hash, current_hash = contract$current_hash,
    migration = FALSE, cleanup = function() invisible(NULL)
  )
}

.bayes_bridge_restore_context <- function(fit, contract = NULL) {
  if (inherits(fit@stanfit, "NutpieFit")) {
    return(.bayes_nutpie_bridge_context(fit, contract))
  }
  if (is.null(contract)) contract <- .bayes_cmdstan_evidence_contract(fit)
  fields <- fit@metadata$stan_data_fields
  if (is.null(fields)) {
    model <- if (identical(as.integer(contract$model_spec_version), 14L))
      .cmdstan_model_for_kernel(contract$kernel, 14L) else
      .cmdstan_model_for_kernel(contract$kernel)
    fields <- names(model$variables()$data)
  }
  if (!is.character(fields) || !length(fields) || anyNA(fields) ||
      anyDuplicated(fields) || !all(fields %in% names(fit@stan_data))) {
    stop("Saved fit has no valid Stan data field contract for bridge sampling.",
         call. = FALSE)
  }
  stan_data <- fit@stan_data[fields]
  saved_data_hash <- fit@metadata$stan_data_hash
  if (!is.null(saved_data_hash) &&
      !identical(saved_data_hash,
                 digest::digest(stan_data, algo = "sha256"))) {
    stop("Saved Stan data differ from the data used for fitting; bridge evidence is unavailable.",
         call. = FALSE)
  }
  data_file <- tempfile("antitrustBayes-bridge-data-", fileext = ".json")
  tryCatch(cmdstanr::write_stan_json(stan_data, file = data_file),
           error = function(e) {
             unlink(data_file)
             stop("Cannot reconstruct CmdStan bridge data: ",
                  conditionMessage(e), call. = FALSE)
           })
  ## CmdStanR's saved fit still points at its original temporary JSON. Use an
  ## independent copy so bridge evaluation cannot mutate the user's fit.
  samples <- unserialize(serialize(fit@stanfit, NULL))
  samples$runset$args$data_file <- data_file
  list(
    samples = samples,
    backend = "cmdstanr",
    source = "cmdstanr_saved_fit_reconstructed_data",
    kernel = contract$kernel,
    saved_hash = contract$saved_hash,
    current_hash = contract$current_hash,
    migration = FALSE,
    cleanup = function() unlink(data_file)
  )
}

# Each bridge uses fresh proposals and the same posterior evaluation
# rows. Cache only exact coordinate matches and successful, warning-free scores.
# Keep separate bridge objects, RNG order, MCSEs and failure handling.
.bayes_shared_bridge_inputs <- function(context, method) {
  setup_warned <- FALSE
  draws <- context$samples
  args <- context$bridge_args
  if (inherits(draws, "CmdStanMCMC")) {
    fit <- draws
    draws <- withCallingHandlers(fit$unconstrain_draws(format = "matrix"),
      warning = function(w) setup_warned <<- TRUE)
    bounds <- stats::setNames(rep(Inf, ncol(draws)), colnames(draws))
    # CmdStan's bridge adapter evaluates the unconstrained target with its
    # Jacobian; it maps invalid proposal evaluations to negative infinity.
    args <- list(lb = -bounds, ub = bounds, data = fit,
      log_posterior = function(q, data) {
        if ("lp__" %in% names(q)) q <- q[names(q) != "lp__"]
        value <- tryCatch(data$log_prob(q, jacobian = TRUE), error = function(e) {
          print(e)
          -Inf
        })
        if (is.na(value)) -Inf else value
      })
  }
  if (!is.matrix(draws) || !is.function(args$log_posterior)) return(NULL)
  target <- args$log_posterior
  count <- nrow(draws) - round(nrow(draws) / 2)
  # Warp-III also scores the deterministic reflection of each posterior point.
  if (method == "warp3") count <- 2L * count
  points <- vector("list", count)
  scores <- rep(NA_real_, count)
  next_row <- 0L
  args$log_posterior <- function(q, data) {
    next_row <<- next_row + 1L
    i <- next_row
    if (i > count) return(target(q, data))
    if (is.finite(scores[i]) && identical(q, points[[i]])) return(scores[i])
    warned <- FALSE
    value <- withCallingHandlers(target(q, data), warning = function(w) warned <<- TRUE)
    if (!warned && length(value) == 1L && is.finite(value)) {
      points[[i]] <<- q
      scores[i] <<- value
    }
    value
  }
  list(samples = draws, bridge_args = args, setup_warned = setup_warned,
       reset = function() next_row <<- 0L)
}
