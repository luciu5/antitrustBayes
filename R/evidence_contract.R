.bayes_ordered_k_kernels <- c("ces_stackelberg", "logit_stackelberg", "logit_ordered_panel",
  "logit_stackelberg_relative_panel", "ces_stackelberg_relative_panel"
)
.bayes_bridge_kernel_names <- c(
  "ces_supply", "logit_supply", "logit_stackelberg_panel",
  "logit_supply_relative_panel", "ces_supply_relative_panel",
  .bayes_ordered_k_kernels, paste0(.bayes_ordered_k_kernels, "_sparse")
)

.bayes_stan_source_text <- function(code) {
  if (!is.character(code) || !length(code) || anyNA(code) ||
      !nzchar(paste(code, collapse = ""))) {
    stop("Stan source code is unavailable.", call. = FALSE)
  }
  code <- paste(code, collapse = "\n")
  lines <- strsplit(code, "\r?\n", perl = TRUE)[[1L]]
  paste0(paste(lines, collapse = "\n"), "\n")
}

## Version 1 normalizes CRLF only. Keep the original byte hash as a separate
## seal; a canonical identity must never make substantive source edits reusable.
.bayes_stan_source_identity <- function(source_file) {
  text <- readChar(source_file, file.info(source_file)$size, useBytes = TRUE)
  text <- gsub("\r\n", "\n", text, fixed = TRUE)
  list(version = "lf-v1", sha256 = digest::digest(
    text, algo = "sha256", serialize = FALSE
  ))
}

.bayes_stan_source_contract <- function(metadata, source_code,
                                        require_hmc = TRUE,
                                        backend = "cmdstanr") {
  if (!is.list(metadata)) {
    stop("Fit provenance metadata is unavailable.", call. = FALSE)
  }
  if (!identical(metadata$backend, backend)) {
    stop("Evidence requires a fit produced by the ",
         if (backend == "cmdstanr") "CmdStanR" else "Nutpie", " backend.",
         call. = FALSE)
  }
  inference <- metadata$inference
  if (length(inference) != 1L || is.na(inference) ||
      !inference %in% c("hmc", "pathfinder")) {
    stop("Fit provenance does not identify a supported inference method.",
         call. = FALSE)
  }
  if (isTRUE(require_hmc) && !identical(inference, "hmc")) {
    stop("LOO and bridge evidence require HMC posterior draws.",
         call. = FALSE)
  }
  kernel <- metadata$stan_kernel
  if (length(kernel) != 1L || is.na(kernel) ||
      !kernel %in% .bayes_bridge_kernel_names) {
    stop("Fit provenance does not identify a supported Stan kernel.",
         call. = FALSE)
  }
  saved_hash <- metadata$stan_source_hash
  if (!is.character(saved_hash) || length(saved_hash) != 1L ||
      !grepl("^[0-9a-f]{64}$", saved_hash)) {
    stop("Fit provenance has no valid Stan source SHA-256 hash.",
         call. = FALSE)
  }
  source_spec <- metadata$model_spec_version %||%
    metadata$prior_normalization$model_spec_version
  source_file <- tryCatch(if (identical(as.integer(source_spec), 14L))
    .cmdstan_kernel_file(kernel, model_spec_version = 14L) else
    .cmdstan_kernel_file(kernel), error = function(e) {
    stop("Cannot locate the current Stan source for ", kernel, ": ",
         conditionMessage(e), call. = FALSE)
  })
  current_hash <- digest::digest(file = source_file, algo = "sha256")
  current_identity <- .bayes_stan_source_identity(source_file)
  saved_identity <- metadata$stan_source_identity
  if (!is.null(saved_identity) &&
      !identical(saved_identity, current_identity)) {
    stop("Saved and installed canonical Stan source identities differ for ",
         kernel, "; evidence is unavailable for this fit.", call. = FALSE)
  }
  ## Legacy fits have only a raw SHA. Prove that it seals one of the two
  ## line-ending serializations of this exact source, then also verify the
  ## fit's embedded source below. Do not change any saved metadata or seal.
  raw_code <- readChar(source_file, file.info(source_file)$size, useBytes = TRUE)
  lf_code <- gsub("\r\n", "\n", raw_code, fixed = TRUE)
  line_ending_hashes <- vapply(c(lf_code, gsub("\n", "\r\n", lf_code,
                                             fixed = TRUE)),
    digest::digest, character(1), algo = "sha256", serialize = FALSE,
    USE.NAMES = FALSE)
  if (!saved_hash %in% c(current_hash, line_ending_hashes)) {
    stop("Saved and installed Stan source hashes differ for ", kernel,
         "; evidence is unavailable for this fit.", call. = FALSE)
  }
  current_code <- paste0(paste(readLines(source_file, warn = FALSE),
                               collapse = "\n"), "\n")
  fit_code <- .bayes_stan_source_text(source_code)
  current_code <- .bayes_stan_source_text(current_code)
  code_hash <- digest::digest(fit_code, algo = "sha256", serialize = FALSE)
  current_code_hash <- digest::digest(current_code, algo = "sha256",
                                      serialize = FALSE)
  if (!identical(code_hash, current_code_hash)) {
    stop("Saved ", if (backend == "cmdstanr") "CmdStan" else "Nutpie",
         " fit source does not match the current kernel source; ",
         "evidence is unavailable for this fit.", call. = FALSE)
  }
  list(
    backend = backend,
    kernel = kernel,
    inference = inference,
    source_file = source_file,
    saved_hash = saved_hash,
    current_hash = current_hash,
    source_identity = current_identity,
    line_ending_compatible = !identical(saved_hash, current_hash),
    code_hash = code_hash,
    model_spec_version = source_spec
  )
}

.bayes_cmdstan_source_contract <- function(metadata, source_code,
                                           require_hmc = TRUE) {
  .bayes_stan_source_contract(metadata, source_code, require_hmc, "cmdstanr")
}

.bayes_cmdstan_evidence_contract <- function(fit, require_hmc = TRUE) {
  stanfit <- fit@stanfit
  if (!inherits(stanfit, "CmdStanMCMC")) {
    stop("Evidence requires a CmdStanR CmdStanMCMC fit.", call. = FALSE)
  }
  source_code <- tryCatch(stanfit$code(), error = function(e) NULL)
  .bayes_cmdstan_source_contract(
    fit@metadata, source_code, require_hmc = require_hmc
  )
}

.bayes_nutpie_evidence_contract <- function(fit, require_hmc = TRUE) {
  if (!inherits(fit@stanfit, "NutpieFit")) {
    stop("Evidence requires a retained NutpieFit object.", call. = FALSE)
  }
  native <- fit@stanfit$metadata
  contract <- .bayes_stan_source_contract(
    fit@metadata, native$source_code, require_hmc, "nutpie"
  )
  if (!identical(native$inference, fit@metadata$inference)) {
    stop("Nutpie draw provenance and saved inference methods differ.", call. = FALSE)
  }
  if (!identical(native$source_hash, contract$saved_hash)) {
    stop("Nutpie draw provenance and saved Stan source hashes differ.",
         call. = FALSE)
  }
  contract
}

.bayes_evidence_contract <- function(fit, require_hmc = TRUE) {
  if (inherits(fit@stanfit, "NutpieFit")) {
    .bayes_nutpie_evidence_contract(fit, require_hmc)
  } else {
    .bayes_cmdstan_evidence_contract(fit, require_hmc)
  }
}

.bayes_comparison_backend <- function(fit) {
  if (inherits(fit@stanfit, "NutpieFit")) return("nutpie")
  if (inherits(fit@stanfit, "CmdStanFit")) return("cmdstanr")
  fit@metadata$backend %||% "unavailable"
}

.bayes_comparison_backends <- function(fits, require_evidence = TRUE) {
  # A sampler is computational provenance, not part of a model hypothesis.
  # Each fit still satisfies its own normalized-target/scientific contracts.
  vapply(fits, .bayes_comparison_backend, character(1))
}
