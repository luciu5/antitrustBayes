## The independent measurement component is identified only by the relative
## Gaussian observation contract. Legacy absolute/Student-t targets stay combined.
.resolve_share_residual_model <- function(
    share_residual_model = c("auto", "demand_shock", "combined"),
    share_basis = "relative", share_likelihood = "gaussian",
    margin_likelihood = NULL) {
  requested <- match.arg(share_residual_model)
  gaussian <- identical(share_likelihood[[1L]], "gaussian") &&
    (is.null(margin_likelihood) || identical(margin_likelihood[[1L]], "gaussian"))
  supported <- identical(share_basis, "relative") && gaussian
  effective <- if (requested == "auto") {
    if (supported) "demand_shock" else "combined"
  } else requested
  if (effective == "demand_shock" && !supported)
    stop("share_residual_model = 'demand_shock' requires relative Gaussian shares and Gaussian margins.", call. = FALSE)
  list(requested = requested, effective = effective,
       code = if (effective == "demand_shock") 2L else 1L)
}

# Internal helper used by both data-preparation routines.
safe_sd <- function(x, floor = 1e-8) {
  s <- stats::sd(x)
  if (!is.finite(s) || s < floor) 1.0 else s
}

## Resolve the statistical likelihood contract shared by bayes_est() and the
## two direct Stan-data preparation entry points.  Codes are deliberately
## stable and are passed as data to Stan: 1 = Student-t, 2 = Gaussian;
## 1 = sampled quality, 2 = collapsed quality.  New fits default to the
## Gaussian/collapsed/market contract; explicit legacy values remain valid.
.resolve_likelihood_modes <- function(share_likelihood = c("gaussian", "student_t"),
                                      quality_parameterization = c("collapsed", "sampled"),
                                      margin_likelihood = NULL,
                                      use_rho = TRUE,
                                      use_market_resid_scale = FALSE,
                                      estimate_df = FALSE,
                                      N_market = NULL,
                                      N_margin = NULL,
                                      likelihood_mode = 1L,
                                      exact_k = FALSE,
                                      quality_scope = c("market", "global"),
                                      market_intercept_parameterization = "sampled") {
  share_likelihood <- match.arg(share_likelihood)
  quality_parameterization <- match.arg(quality_parameterization)
  quality_scope <- match.arg(quality_scope)
  market_intercept_parameterization <- match.arg(
    market_intercept_parameterization, c("sampled", "collapsed", "derived_market_year")
  )
  if (is.null(margin_likelihood)) margin_likelihood <- share_likelihood
  margin_likelihood <- match.arg(margin_likelihood, c("student_t", "gaussian"))
  if (quality_parameterization == "collapsed" && share_likelihood != "gaussian") {
    stop("quality_parameterization = 'collapsed' requires share_likelihood = 'gaussian'.")
  }
  if (quality_parameterization == "collapsed" && use_market_resid_scale &&
      !market_intercept_parameterization %in% c("collapsed", "derived_market_year")) {
    stop("Collapsed Gaussian quality does not support use_market_resid_scale = TRUE.")
  }
  if (share_likelihood == "student_t" && margin_likelihood == "gaussian") {
    stop("Student-t shares cannot be combined with Gaussian margins.")
  }
  if (share_likelihood == "gaussian" && margin_likelihood == "student_t" &&
      !(quality_parameterization == "collapsed" && !isTRUE(use_rho))) {
    stop("The Gaussian-share/Student-t-margin hybrid requires collapsed quality and use_rho = FALSE.")
  }
  ## Gaussian shares and margins contain no Student-t degrees-of-freedom
  ## coordinate. The existing validation still rejects an explicit request to
  ## estimate df with Gaussian shares; callers that leave estimation off get
  ## an inactive coordinate in the returned contract.
  df_active <- !(share_likelihood == "gaussian" && margin_likelihood == "gaussian")
  if (isTRUE(estimate_df) && share_likelihood == "gaussian") {
    stop("df = 'estimate' is only available for Student-t shares.")
  }
  if (isTRUE(estimate_df) && margin_likelihood == "gaussian") {
    stop("df = 'estimate' is unavailable with Gaussian margins.")
  }
  if (share_likelihood == "gaussian" && margin_likelihood == "student_t" &&
      isTRUE(estimate_df)) {
    stop("The collapsed Gaussian-share/Student-t-margin hybrid requires fixed df.")
  }
  if (share_likelihood == "gaussian" && margin_likelihood == "student_t" &&
      isTRUE(use_rho)) {
    stop("Gaussian-share/Student-t-margin hybrids require use_rho = FALSE.")
  }
  if (!is.null(N_market) && !is.null(N_margin) &&
      quality_scope == "global" && quality_parameterization == "collapsed" && isTRUE(use_rho) &&
      likelihood_mode == 1L && N_market > 1L && N_margin > 0L && exact_k) {
    stop("Global collapsed Gaussian quality with active rho and exact ordered-k ",
         "is supported only for one market; use quality_scope = 'market' ",
         "for multi-market exact-k.")
  }
  list(
    share_likelihood = share_likelihood,
    margin_likelihood = margin_likelihood,
    quality_parameterization = quality_parameterization,
    quality_scope = quality_scope,
    market_intercept_parameterization = market_intercept_parameterization,
    quality_scope_code = if (quality_scope == "global") 1L else 2L,
    df_active = isTRUE(df_active),
    share_likelihood_code = if (share_likelihood == "student_t") 1L else 2L,
    margin_likelihood_code = if (margin_likelihood == "student_t") 1L else 2L,
    quality_parameterization_code = if (quality_parameterization == "sampled") 1L else 2L,
    mode = paste(share_likelihood, quality_parameterization, margin_likelihood,
                 sep = "/")
  )
}

## Resolve the sampler coordinates used for the two Gaussian share-variance
## components.  Code 1 preserves the historical coordinates
## (log(sigma_share), sigma_quality).  Code 2 samples log total scale and the
## logit share-noise variance fraction, while evaluating exactly the same
## normalized priors on the reconstructed historical parameters.
.resolve_quality_scale_parameterization <- function(
    quality_scale_parameterization = c("legacy", "total_fraction"),
    quality_parameterization = c("collapsed", "sampled"),
    share_likelihood = c("gaussian", "student_t"),
    use_market_resid_scale = FALSE,
    market_intercept_parameterization = "sampled") {
  quality_scale_parameterization <- match.arg(quality_scale_parameterization)
  quality_parameterization <- match.arg(quality_parameterization)
  share_likelihood <- match.arg(share_likelihood)
  market_intercept_parameterization <- match.arg(
    market_intercept_parameterization, c("sampled", "collapsed", "derived_market_year")
  )
  if (identical(quality_scale_parameterization, "total_fraction") &&
      (!identical(quality_parameterization, "collapsed") ||
       !identical(share_likelihood, "gaussian") ||
       isTRUE(use_market_resid_scale))) {
    if (identical(market_intercept_parameterization, "collapsed") &&
        isTRUE(use_market_resid_scale)) {
      stop("Market-specific residual scales with ",
           "market_intercept_parameterization = 'collapsed' require ",
           "quality_scale_parameterization = 'legacy'.", call. = FALSE)
    }
    stop("quality_scale_parameterization = 'total_fraction' requires ",
         "Gaussian shares, collapsed quality, and a common residual scale.",
         call. = FALSE)
  }
  list(
    requested = quality_scale_parameterization,
    effective = quality_scale_parameterization,
    code = if (identical(quality_scale_parameterization, "legacy")) 1L else 2L,
    coordinate_convention = if (identical(quality_scale_parameterization,
                                           "legacy")) {
      "log_sigma_share_and_positive_sigma_quality"
    } else {
      "log_total_scale_and_logit_share_variance_fraction"
    }
  )
}

## Resolve the optional Gaussian market-intercept integration.  Code 1 is the
## sampled path; code 2 removes the multi-market Gaussian
## intercept from the Stan target and reconstructs it after sampling.
.resolve_market_intercept_parameterization <- function(
    market_intercept_parameterization = NULL,
    N_market,
    share_likelihood = c("gaussian", "student_t"),
    margin_likelihood = NULL,
    quality_parameterization = c("collapsed", "sampled"),
    quality_scope = c("market", "global"),
    likelihood_mode = 1L,
    market_s0_parameterization = c("legacy", "rotated", "joint"),
    use_market_resid_scale = FALSE,
    quality_scale_parameterization = c("legacy", "total_fraction"),
    share_basis = "absolute") {
  if (identical(share_basis, "relative")) {
    if (!is.null(market_intercept_parameterization))
      stop("Relative shares derive the market-year intercept; explicit intercept coordinates require absolute shares.", call. = FALSE)
    return(list(requested = NULL, effective = "derived_market_year", code = 1L,
                no_op = FALSE, coordinate_convention = "derived_market_year_calibration"))
  }
  if (is.null(market_intercept_parameterization)) market_intercept_parameterization <- "sampled"
  requested <- match.arg(market_intercept_parameterization,
                         c("sampled", "collapsed"))
  if (length(N_market) != 1L || !is.numeric(N_market) ||
      !is.finite(N_market) || N_market < 1 || N_market != floor(N_market)) {
    stop("'N_market' must be a positive integer for intercept resolution.",
         call. = FALSE)
  }
  ## A single market (Logit or CES) samples its N(0,1) intercept directly, with
  ## no between-market SD. Collapsing the hierarchy is therefore a coordinate no-op.
  if (as.integer(N_market) == 1L) {
    return(list(requested = requested, effective = "sampled", code = 1L,
                no_op = identical(requested, "collapsed"),
                coordinate_convention = "sampled_single_market_coordinates"))
  }
  if (identical(requested, "sampled")) {
    return(list(requested = requested, effective = "sampled", code = 1L,
                no_op = FALSE,
                coordinate_convention = "sampled_market_intercept"))
  }

  share_likelihood <- match.arg(share_likelihood)
  if (is.null(margin_likelihood)) margin_likelihood <- share_likelihood
  margin_likelihood <- match.arg(margin_likelihood,
                                 c("student_t", "gaussian"))
  quality_parameterization <- match.arg(quality_parameterization)
  quality_scope <- match.arg(quality_scope)
  market_s0_parameterization <- match.arg(
    market_s0_parameterization, c("legacy", "rotated", "joint")
  )
  quality_scale_parameterization <- match.arg(
    quality_scale_parameterization, c("legacy", "total_fraction")
  )
  if (share_likelihood != "gaussian" || margin_likelihood != "gaussian") {
    stop("market_intercept_parameterization = 'collapsed' requires ",
         "Gaussian shares and Gaussian margins.", call. = FALSE)
  }
  if (quality_parameterization != "collapsed") {
    stop("market_intercept_parameterization = 'collapsed' requires ",
         "quality_parameterization = 'collapsed'.", call. = FALSE)
  }
  if (quality_scope != "market") {
    stop("market_intercept_parameterization = 'collapsed' requires ",
         "quality_scope = 'market'.", call. = FALSE)
  }
  if (length(likelihood_mode) != 1L || !is.numeric(likelihood_mode) ||
      !is.finite(likelihood_mode) || likelihood_mode != 1L) {
    stop("market_intercept_parameterization = 'collapsed' requires ",
         "likelihood = 'joint'.", call. = FALSE)
  }
  if (market_s0_parameterization != "legacy") {
    stop("market_intercept_parameterization = 'collapsed' requires ",
         "market_s0_parameterization = 'legacy'; rotated and joint s0 ",
         "coordinates contain the intercept being integrated out.",
         call. = FALSE)
  }
  if (isTRUE(use_market_resid_scale) &&
      quality_scale_parameterization != "legacy") {
    stop("Market-specific residual scales with ",
         "market_intercept_parameterization = 'collapsed' require ",
         "quality_scale_parameterization = 'legacy'.", call. = FALSE)
  }
  list(requested = requested, effective = "collapsed", code = 2L,
       no_op = FALSE,
       coordinate_convention = "integrated_gaussian_market_intercept")
}

## Compatibility reader for fitted objects. A missing field on an old object
## means the historical sampled-intercept path; this does not alter the
## stricter validate_fit_spec() version check used before package operations.
.market_intercept_parameterization_from_fit <- function(fit) {
  if (methods::is(fit, "BayesSpecifiedFit")) return("sampled")
  if (identical(.share_basis_from_fit(fit), "relative")) return("derived_market_year")
  stan_data <- fit@stan_data
  metadata <- fit@metadata
  decode <- function(value, field) {
    if (is.null(value) || !length(value)) return(NULL)
    if (length(value) != 1L || is.na(value))
      stop("Fitted object has malformed '", field,
           "' intercept metadata.", call. = FALSE)
    if (is.numeric(value)) {
      if (!is.finite(value) || value != floor(value) || !value %in% c(1, 2))
        stop("Fitted object has malformed '", field,
             "' intercept code.", call. = FALSE)
      return(if (as.integer(value) == 1L) "sampled" else "collapsed")
    }
    value <- as.character(value)
    if (!value %in% c("sampled", "collapsed"))
      stop("Fitted object has malformed '", field,
           "' intercept mode.", call. = FALSE)
    value
  }
  candidates <- list(
    metadata = decode(metadata$market_intercept_parameterization_effective %||%
                        metadata$market_intercept_parameterization,
                      "metadata$market_intercept_parameterization"),
    attribute = decode(attr(stan_data,
                            "market_intercept_parameterization_effective",
                            exact = TRUE) %||%
                         attr(stan_data, "market_intercept_parameterization",
                              exact = TRUE),
                       "attr(market_intercept_parameterization)"),
    stan = decode(stan_data$market_intercept_parameterization,
                  "stan_data$market_intercept_parameterization")
  )
  candidates <- candidates[!vapply(candidates, is.null, logical(1))]
  if (length(candidates) > 1L &&
      length(unique(unlist(candidates, use.names = FALSE))) != 1L) {
    stop("Fitted market-intercept metadata disagree; clear and refit it.",
         call. = FALSE)
  }
  if (length(candidates)) unname(candidates[[1L]]) else "sampled"
}

## Build the separate quality incidence and contiguous centering-block map.
## `group` remains the economic ownership/ranking identifier.  The returned
## `obs_to_quality` map is the only index used by the quality prior.  Pair keys
## are numeric codes, so user labels never get concatenated into an ambiguous
## identifier.
.build_quality_incidence <- function(market_int, group_int, market_levels,
                                     group_levels,
                                     quality_scope = c("global", "market"),
                                     margin_idx = integer()) {
  quality_scope <- match.arg(quality_scope)
  n <- length(market_int)
  if (length(group_int) != n || !length(market_int) ||
      anyNA(market_int) || anyNA(group_int)) {
    stop("Quality incidence requires matching non-missing market and group maps.",
         call. = FALSE)
  }
  n_market <- length(market_levels)
  if (!n_market || any(market_int < 1L | market_int > n_market)) {
    stop("Quality incidence has an invalid market index.", call. = FALSE)
  }
  if (quality_scope == "global") {
    if (any(group_int < 1L | group_int > length(group_levels))) {
      stop("Quality incidence has an invalid group index.", call. = FALSE)
    }
    n_quality <- length(group_levels)
    quality_index <- as.integer(group_int)
    block_start <- 1L
    block_n <- n_quality
    block_market <- 1L
    lookup <- data.frame(
      quality_index = seq_len(n_quality),
      market_index = rep(NA_integer_, n_quality),
      group_index = seq_len(n_quality),
      market = rep(NA_character_, n_quality),
      group = as.character(group_levels),
      market_label = rep(NA_character_, n_quality),
      group_label = as.character(group_levels),
      quality_unit = as.character(group_levels),
      stringsAsFactors = FALSE
    )
  } else {
    if (any(group_int < 1L | group_int > length(group_levels))) {
      stop("Quality incidence has an invalid group index.", call. = FALSE)
    }
    ## Sort by integer market then original integer group.  This is stable
    ## across labels and makes each market's Helmert block contiguous.
    pair_key <- (as.numeric(market_int) - 1) * length(group_levels) +
      as.numeric(group_int)
    pair_keys <- sort(unique(pair_key))
    quality_index <- match(pair_key, pair_keys)
    pair_market <- ((pair_keys - 1) %/% length(group_levels)) + 1
    pair_group <- ((pair_keys - 1) %% length(group_levels)) + 1
    block_n <- tabulate(pair_market, nbins = n_market)
    if (any(block_n < 1L)) {
      stop("Quality incidence requires every encoded market to have observations.",
           call. = FALSE)
    }
    block_start <- cumsum(c(1L, utils::head(block_n, -1L)))
    block_market <- seq_len(n_market)
    quality_unit <- if (n_market == 1L) {
      as.character(group_levels[pair_group])
    } else {
      paste0("m", pair_market, "_g", pair_group)
    }
    lookup <- data.frame(
      quality_index = seq_along(pair_keys),
      market_index = as.integer(pair_market),
      group_index = as.integer(pair_group),
      market = as.character(market_levels[pair_market]),
      group = as.character(group_levels[pair_group]),
      market_label = as.character(market_levels[pair_market]),
      group_label = as.character(group_levels[pair_group]),
      quality_unit = quality_unit,
      stringsAsFactors = FALSE
    )
  }
  coord_n <- pmax(as.integer(block_n) - 1L, 0L)
    coord_start <- cumsum(c(1L, utils::head(coord_n, -1L)))
  n_coord <- sum(coord_n)
  market_obs_n <- tabulate(as.integer(market_int), nbins = n_market)
  market_obs_order <- order(as.integer(market_int), seq_len(n))
  market_obs_start <- cumsum(c(1L, utils::head(market_obs_n, -1L)))

  margin_idx <- as.integer(margin_idx)
  if (length(margin_idx)) {
    if (anyNA(margin_idx) || any(margin_idx < 1L | margin_idx > n)) {
      stop("Quality incidence has an invalid margin index.", call. = FALSE)
    }
    margin_market <- as.integer(market_int[margin_idx])
    margin_position <- seq_along(margin_idx)
    market_margin_order <- order(margin_market, margin_position)
  } else {
    margin_market <- integer()
    market_margin_order <- integer()
  }
  market_margin_n <- tabulate(margin_market, nbins = n_market)
  market_margin_start <- cumsum(c(1L, utils::head(market_margin_n, -1L)))

  list(
    quality_scope = quality_scope,
    quality_scope_code = if (quality_scope == "global") 1L else 2L,
    N_quality = as.integer(length(lookup$quality_index)),
    obs_to_quality = as.integer(quality_index),
    N_quality_block = as.integer(length(block_n)),
    quality_block_start = as.integer(block_start),
    quality_block_n = as.integer(block_n),
    N_quality_coord = as.integer(n_coord),
    quality_coord_start = as.integer(coord_start),
    quality_block_market = as.integer(block_market),
    market_obs_order = as.integer(market_obs_order),
    market_obs_start = as.integer(market_obs_start),
    market_obs_n = as.integer(market_obs_n),
    market_margin_order = as.integer(market_margin_order),
    market_margin_start = as.integer(market_margin_start),
    market_margin_n = as.integer(market_margin_n),
    quality_lookup = lookup
  )
}

## Resolve the quality scope from a fitted object.  Specification 9 and older
## objects had only the centered global group effect, so absence of the new
## field is an explicit global interpretation.  A version-10 object without
## the field is incomplete and must be refit rather than guessed to be market
## scoped.
.quality_scope_from_fit <- function(fit, strict = TRUE) {
  if (methods::is(fit, "BayesSpecifiedFit")) return("global")
  if (!methods::is(fit, "BayesLogit")) {
    stop("Quality scope requires a BayesLogit fit.", call. = FALSE)
  }
  md <- fit@metadata
  sd <- fit@stan_data
  decode <- function(x, name) {
    if (is.null(x) || !length(x)) return(NULL)
    if (length(x) != 1L) stop("Malformed fitted quality scope field '", name, "'.", call. = FALSE)
    if (is.numeric(x)) {
      if (!is.finite(x) || x != floor(x) || !x %in% c(1, 2))
        stop("Malformed fitted quality scope field '", name, "'.", call. = FALSE)
      return(if (as.integer(x) == 1L) "global" else "market")
    }
    x <- as.character(x)
    if (!x %in% c("global", "market"))
      stop("Malformed fitted quality scope field '", name, "'.", call. = FALSE)
    x
  }
  candidates <- list(
    metadata = decode(md$quality_scope, "metadata$quality_scope"),
    attribute = decode(attr(sd, "quality_scope", exact = TRUE), "attr(quality_scope)"),
    stan = decode(sd$quality_scope, "stan_data$quality_scope"),
    incidence = decode((md$quality_incidence %||%
      attr(sd, "quality_incidence", exact = TRUE))$quality_scope,
      "quality_incidence$quality_scope")
  )
  candidates <- candidates[!vapply(candidates, is.null, logical(1))]
  if (length(candidates) > 1L && length(unique(unlist(candidates))) != 1L) {
    stop("Fitted quality scope metadata disagree; clear the object and refit.",
         call. = FALSE)
  }
  if (length(candidates)) return(unname(candidates[[1L]]))
  normalization <- md$prior_normalization
  normalization_version <- if (is.list(normalization))
    normalization$model_spec_version else NULL
  version <- md$model_spec_version %||% normalization_version %||%
    attr(sd, "model_spec_version", exact = TRUE)
  version <- if (length(version)) suppressWarnings(as.integer(version[[1L]])) else NA_integer_
  ## `strict` is retained for callers serialized against the earlier helper
  ## signature. It must not turn an incomplete specification-10 object into a
  ## guessed global fit: only pre-10 objects have an implicit global scope.
  if (is.na(version) || version < 10L) return("global")
  stop("Specification-10 fit is missing quality_scope; clear and refit it explicitly with quality_scope = 'global' or 'market'.",
       call. = FALSE)
}

## Return the canonical incidence contract attached to a fit, reconstructing
## historical global incidence when serialized metadata pre-dates the pair
## map.  The economic group/ownership vector remains the Stan `group` field.
.quality_incidence_from_fit <- function(fit, strict = TRUE) {
  if (methods::is(fit, "BayesSpecifiedFit")) return(NULL)
  scope <- .quality_scope_from_fit(fit, strict = strict)
  sd <- fit@stan_data
  incidence <- attr(sd, "quality_incidence", exact = TRUE) %||%
    fit@metadata$quality_incidence
  if (is.list(incidence) && !is.null(incidence$obs_to_quality)) {
    if (!identical(as.character(incidence$quality_scope), scope))
      stop("Quality incidence scope disagrees with fitted scope.", call. = FALSE)
    return(incidence)
  }
  market <- sd$market
  group <- sd$group
  if (is.null(group)) {
    stop("Fitted object is missing market/group fields needed to rebuild quality incidence.",
         call. = FALSE)
  }
  if (is.null(market)) {
    if (identical(scope, "market"))
      stop("Market-scoped quality incidence cannot be reconstructed without market indices; clear and refit.", call. = FALSE)
    market <- rep.int(1L, length(group))
  }
  market <- as.integer(market); group <- as.integer(group)
  market_levels <- attr(sd, "market_levels", exact = TRUE) %||%
    fit@metadata$market_levels %||% if ("market" %in% names(fit@data))
      sort(unique(as.character(fit@data$market))) else "unit_1"
  group_levels <- attr(sd, "group_levels", exact = TRUE) %||%
    fit@metadata$group_levels %||% sort(unique(as.character(fit@data$group)))
  .build_quality_incidence(
    market_int = market, group_int = group,
    market_levels = as.character(market_levels),
    group_levels = as.character(group_levels), quality_scope = scope,
    margin_idx = as.integer(sd$margin_idx %||% integer())
  )
}

## Stack data historically carries the same market observation CSR used by
## the quality likelihood. Keep one canonical copy when the two builders are
## combined, while allowing its exact-structure cutoff_scale placeholder to
## be filled by the Stack append (the base builder intentionally leaves it
## NULL for ordered-k).
.merge_stan_stack_data <- function(stan_data, stack_data) {
  overlap <- intersect(names(stan_data), names(stack_data))
  for (nm in overlap) {
    left <- stan_data[[nm]]
    right <- stack_data[[nm]]
    if (is.null(left) && !is.null(right)) {
      stan_data[[nm]] <- right
    } else if (!is.null(left) && !is.null(right) &&
               !isTRUE(all.equal(unname(left), unname(right),
                                 check.attributes = FALSE))) {
      stop("Stack and quality data disagree for shared field '", nm, "'.",
           call. = FALSE)
    }
  }
  stack_data <- stack_data[setdiff(names(stack_data), overlap)]
  c(stan_data, stack_data)
}

## Resolve the outside-share pooling ladder.  `s0_pooling` is the public
## interface used by bayes_est(); direct preparation helpers continue to take
## the two legacy booleans and therefore resolve only their explicit mode.
.resolve_s0_pooling <- function(s0_pooling = "auto",
                                s0_pooling_supplied = FALSE,
                                use_s0_market_pool = FALSE,
                                use_s0_market_year_pool = FALSE,
                                legacy_supplied = FALSE,
                                N_market = NULL,
                                N_market_year = NULL) {
  if (!is.logical(s0_pooling_supplied) || length(s0_pooling_supplied) != 1L ||
      is.na(s0_pooling_supplied)) {
    stop("'s0_pooling_supplied' must be a non-missing logical scalar.")
  }
  if (!is.logical(legacy_supplied) || length(legacy_supplied) != 1L ||
      is.na(legacy_supplied)) {
    stop("'legacy_supplied' must be a non-missing logical scalar.")
  }
  if (!is.logical(use_s0_market_pool) || length(use_s0_market_pool) != 1L ||
      is.na(use_s0_market_pool) ||
      !is.logical(use_s0_market_year_pool) ||
      length(use_s0_market_year_pool) != 1L ||
      is.na(use_s0_market_year_pool)) {
    stop("The legacy outside-share pooling flags must be non-missing logical scalars.")
  }
  if (isTRUE(s0_pooling_supplied) && isTRUE(legacy_supplied)) {
    stop("'s0_pooling' cannot be supplied together with either legacy outside-share pooling flag.")
  }

  if (isTRUE(s0_pooling_supplied)) {
    requested <- match.arg(s0_pooling, c("auto", "none", "market", "market_year"))
    source <- "s0_pooling"
  } else if (isTRUE(legacy_supplied)) {
    if (use_s0_market_pool && use_s0_market_year_pool) {
      stop("Use at most one of 'use_s0_market_pool' (one outside share per ",
           "market) and 'use_s0_market_year_pool' (one per market-year).")
    }
    requested <- if (use_s0_market_year_pool) {
      "market_year"
    } else if (use_s0_market_pool) {
      "market"
    } else {
      "none"
    }
    source <- "legacy_flags"
  } else {
    requested <- "auto"
    source <- "auto_data"
  }

  if (identical(requested, "auto")) {
    if (is.null(N_market) || is.null(N_market_year)) {
      resolved <- "auto"
    } else if (N_market == 1L && N_market_year == 1L) {
      resolved <- "none"
    } else if (N_market == 1L) {
      resolved <- "market"
    } else {
      resolved <- "market"
    }
  } else {
    resolved <- requested
  }

  list(
    requested = requested,
    resolved = resolved,
    source = source,
    use_s0_market_pool = identical(resolved, "market"),
    use_s0_market_year_pool = identical(resolved, "market_year")
  )
}

## Resolve the market/outside-share coordinate convention.  The Stan data code
## is deliberately stable: 1 = legacy coordinates, 2 = the historical shifted
## rotation, and 3 = the joint orthogonal rotation.  The joint rotation is an
## exact, deliberately narrow experiment for a noncentered market-level s0
## hierarchy; rejecting other uses avoids a silent change of coordinates.
.resolve_market_s0_parameterization <- function(market_s0_parameterization =
                                                 c("legacy", "rotated", "joint"),
                                                 N_market = NULL,
                                                 use_s0_market_pool = NULL,
                                                 use_centered_s0_pool = NULL) {
  market_s0_parameterization <- match.arg(
    market_s0_parameterization, c("legacy", "rotated", "joint")
  )
  if (!is.null(N_market) &&
      (!is.numeric(N_market) || length(N_market) != 1L ||
       !is.finite(N_market) || N_market < 1)) {
    stop("'N_market' must be a positive numeric scalar.")
  }
  if (identical(market_s0_parameterization, "joint")) {
    if (!is.null(N_market) && N_market <= 1L) {
      stop("market_s0_parameterization = 'joint' requires more than one market.")
    }
    if (!is.null(use_s0_market_pool) && !isTRUE(use_s0_market_pool)) {
      stop("market_s0_parameterization = 'joint' requires market-level s0 pooling.")
    }
    if (!is.null(use_centered_s0_pool) && isTRUE(use_centered_s0_pool)) {
      stop("market_s0_parameterization = 'joint' requires a noncentered s0 hierarchy.")
    }
  }
  shifted_active <- identical(market_s0_parameterization, "rotated") &&
    (is.null(N_market) || N_market > 1)
  joint_active <- identical(market_s0_parameterization, "joint")
  active <- shifted_active || joint_active
  list(
    requested = market_s0_parameterization,
    code = switch(market_s0_parameterization,
                  legacy = 1L, rotated = 2L, joint = 3L),
    effective = if (isTRUE(joint_active)) "joint" else
      if (isTRUE(shifted_active)) "rotated" else "legacy",
    active = isTRUE(active),
    joint_active = isTRUE(joint_active),
    coordinate_convention = if (isTRUE(joint_active)) {
      "joint_orthogonal_market_outside_share"
    } else if (isTRUE(shifted_active)) {
      "rotated_market_outside_share"
    } else {
      "legacy_market_outside_share"
    }
  )
}

bounded01 <- function(x, eps = 1e-6) {
  pmin(pmax(x, eps), 1 - eps)
}

# Resolve a scalar or market-year vector of outside-good prices.
resolve_outside_price <- function(outside_price, N_market_year) {
  if (!is.numeric(outside_price) ||
      !length(outside_price) %in% c(1L, N_market_year) ||
      any(!is.finite(outside_price)) || any(outside_price <= 0)) {
    stop("'outside_price' must be a positive finite scalar or have one value per market-year.")
  }
  if (length(outside_price) == 1L) {
    rep(as.numeric(outside_price), N_market_year)
  } else {
    as.numeric(outside_price)
  }
}

validate_priors <- function(priors) {
  if (!is.list(priors) || is.null(names(priors))) {
    stop("'priors' must be a named list.")
  }
  for (nm in names(priors)) {
    value <- priors[[nm]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
      stop("Prior '", nm, "' must be a finite numeric scalar.")
    }
  }
  for (name in intersect(c("prior_sigma_b_market_family",
                           "prior_sigma_alpha_family", "prior_sigma_s0_pool_family",
                           "prior_sigma_resid_market_family"),
                         names(priors))) {
    if (!priors[[name]] %in% c(1L, 2L))
      stop("Prior '", name, "' must use code 1 or 2.")
  }
  positive <- setdiff(
    names(priors),
    c("prior_alpha_mean", "s0_prior_mean", "bargaining_prior_lower")
  )
  bad <- positive[vapply(priors[positive], function(x) x <= 0, logical(1))]
  if (length(bad)) {
    stop("Prior scale/shape parameters must be strictly positive: ",
         paste(bad, collapse = ", "), ".")
  }
  if (all(c("bargaining_prior_lower", "bargaining_prior_upper") %in%
          names(priors))) {
    if (priors$bargaining_prior_lower < 0 ||
        priors$bargaining_prior_upper >= 1 ||
        priors$bargaining_prior_lower >= priors$bargaining_prior_upper) {
      stop("Bargaining prior bounds must define an increasing interval in [0, 1).")
    }
  }
  if ("resid_df_fixed" %in% names(priors) && priors$resid_df_fixed <= 2) {
    stop("'resid_df_fixed' must exceed 2.")
  }
  invisible(TRUE)
}

compositional_share_data <- function(shares, mky_int, N_market_year) {
  log_share <- log(pmax(shares, 1e-12))
  clr_share <- numeric(length(shares))
  for (m in seq_len(N_market_year)) {
    idx <- which(mky_int == m)
    clr_share[idx] <- log_share[idx] - mean(log_share[idx])
  }
  obs_order <- order(mky_int, seq_along(mky_int))
  mky_n <- tabulate(mky_int, nbins = N_market_year)
  mky_start <- cumsum(c(1L, utils::head(mky_n, -1L)))
  list(
    log_share = log_share,
    clr_share = clr_share,
    obs_order = as.integer(obs_order),
    mky_n = as.integer(mky_n),
    mky_start = as.integer(mky_start)
  )
}

## Preserve the quantity scale that conditional shares intentionally remove.
## N_mt is indexed by the canonical market-year factor and is repeated over
## observations through observation_to_market_year.  This is provenance for
## future cross-market portfolio calculations; it is not a Stan likelihood
## input.
.market_year_quantity_size <- function(quantities, observation_to_market_year,
                                       market_year_labels = NULL) {
  if (!is.numeric(quantities) || !length(quantities) ||
      any(!is.finite(quantities)) || any(quantities <= 0)) {
    stop("'quantities' must be positive and finite to compute market-year sizes.")
  }
  observation_to_market_year <- as.integer(observation_to_market_year)
  if (length(observation_to_market_year) != length(quantities) ||
      anyNA(observation_to_market_year) ||
      any(observation_to_market_year < 1L)) {
    stop("'observation_to_market_year' must map every observation to a valid market-year.")
  }
  n_market_year <- max(observation_to_market_year)
  if (any(observation_to_market_year > n_market_year)) {
    stop("'observation_to_market_year' contains an invalid market-year index.")
  }
  N_mt <- vapply(seq_len(n_market_year), function(m) {
    sum(quantities[observation_to_market_year == m])
  }, numeric(1))
  if (any(!is.finite(N_mt)) || any(N_mt <= 0)) {
    stop("Market-year inside quantity totals must be positive and finite.")
  }
  if (is.null(market_year_labels)) {
    market_year_labels <- as.character(seq_len(n_market_year))
  }
  if (length(market_year_labels) != n_market_year) {
    stop("'market_year_labels' must have one value per market-year.")
  }
  structure(
    list(
      N_mt = as.numeric(N_mt),
      inside_quantity_total = as.numeric(N_mt),
      observation_to_market_year = observation_to_market_year,
      market_year_labels = as.character(market_year_labels),
      units = "original input quantity units",
      source = "sum of original inside quantities by market-year before conditional-share normalization",
      definition = "N_mt = sum of inside quantities over products in market-year mt"
    ),
    class = "bayes_market_year_size"
  )
}

.attach_market_year_quantity_size <- function(stan_data, market_year_size) {
  attr(stan_data, "market_year_size") <- market_year_size
  ## Short aliases make the canonical vector and row mapping easy to consume
  ## without adding unknown fields to the Stan data list.
  attr(stan_data, "N_mt") <- market_year_size$N_mt
  attr(stan_data, "inside_quantity_total") <- market_year_size$inside_quantity_total
  attr(stan_data, "N_mt_by_observation") <-
    market_year_size$N_mt[market_year_size$observation_to_market_year]
  attr(stan_data, "market_year_size_units") <- market_year_size$units
  attr(stan_data, "market_year_size_source") <- market_year_size$source
  stan_data
}

#' Convert Positive Draws to Log-Normal Prior Parameters
#'
#' Computes prior mean and SD from FOC-implied parameter draws. By default uses
#' weighted mean and SD when weights are provided (emphasizing large products),
#' or robust quantiles (10th and 90th percentiles) when unweighted.
#'
#' @param x Numeric vector of positive draws (e.g., FOC-implied alphas).
#' @param weights Optional numeric vector of non-negative weights (e.g., market shares).
#'   If provided, uses weighted mean and SD directly. Must have same length as x
#'   after filtering to valid values - no vector recycling. Default NULL uses
#'   robust quantiles.
#' @param fallback_mean Fallback prior mean if draws are insufficient.
#' @param fallback_sd Fallback prior SD if draws are insufficient.
#' @return A list with elements \code{mean} and \code{sd} on log scale.
#' @keywords internal
log_prior_from_positive_draws <- function(x, weights = NULL,
                                          fallback_mean = 1.0,
                                          fallback_sd = 1.0) {
  # Filter to valid x first
  valid <- is.finite(x) & x > 0
  x <- x[valid]

  if (length(x) < 2L) {
    return(list(mean = log(fallback_mean), sd = fallback_sd))
  }

  # Handle and validate weights
  if (!is.null(weights)) {
    # Filter weights to match filtered x
    weights <- weights[valid]

    # Validation: length must match (no recycling)
    if (length(weights) != length(x)) {
      stop("length(weights) must equal length(x) after filtering. ",
           "Got ", length(weights), " weights and ", length(x), " valid x values.")
    }

    # Validation: must be non-negative
    if (any(weights < 0, na.rm = TRUE)) {
      stop("weights must be non-negative. Found negative values.")
    }

    # Normalize weights to sum to 1
    weights <- pmax(weights, 0)
    weight_sum <- sum(weights, na.rm = TRUE)
    if (weight_sum > 0) {
      weights <- weights / weight_sum
    } else {
      # All weights are zero - fall back to unweighted
      weights <- NULL
    }
  }

  # Compute weighted mean and SD if weights provided
  if (!is.null(weights)) {
    log_x <- log(x)
    mean_val <- sum(log_x * weights, na.rm = TRUE)

    # Weighted variance
    var_val <- sum(weights * (log_x - mean_val)^2, na.rm = TRUE)
    sd_val <- max(sqrt(var_val), 0.15)

    return(list(mean = mean_val, sd = sd_val))
  }

  # Unweighted fallback: use robust quantiles (original behavior)
  # Only used when weights explicitly NULL or all zero
  qs <- stats::quantile(log(x), c(0.10, 0.90), na.rm = TRUE, names = FALSE)
  if (!all(is.finite(qs)) || qs[2] <= qs[1]) {
    return(list(mean = mean(log(x), na.rm = TRUE), sd = fallback_sd))
  }

  list(
    mean = mean(qs),
    sd = max((qs[2] - qs[1]) / 2.56, 0.15)
  )
}

.resolve_price_standardization <- function(prices, specification = NULL) {
  if (is.null(specification))
    return(list(center = mean(prices), scale = safe_sd(prices), source = "within_sample"))
  if (!is.list(specification) || length(specification) != 2L ||
      !setequal(names(specification), c("center", "scale")) ||
      anyDuplicated(names(specification)) ||
      !all(vapply(specification, function(x)
        is.numeric(x) && length(x) == 1L && is.finite(x), logical(1))) ||
      specification$scale <= 0)
    stop("'price_standardization' must be list(center = finite_number, scale = positive_number).")
  list(center = specification$center, scale = specification$scale, source = "supplied")
}

#' Prepare Stan Data for Logit Demand
#'
#' Transforms user-supplied vectors into the list expected by the Logit Stan
#' model. Computes conditional quantity shares and inverse normalized margins.
#'
#' @param prices Numeric vector of product prices.
#' @param quantities Numeric vector of product quantities.
#' @param margins Numeric vector of positive price-normalized margins. Values
#'   greater than 1 are valid for input-market markdowns.
#' @param market Factor or vector identifying markets.
#' @param year Factor or vector identifying time periods.
#' @param group Factor or vector identifying product groups (e.g., firms).
#' @param supply_model Integer 1--5.
#' @param market_side Character: \code{"input"} or \code{"output"}.
#' @param use_cutoff Logical.
#' @param use_rho Logical. If \code{TRUE} (default), jointly model share and
#'   margin residuals with a cross-equation residual correlation when
#'   \code{likelihood_mode = 1} and a margin is observed. The default Gaussian
#'   mode uses Gaussian residual correlation; explicit Student-t modes retain
#'   their Student-t conditional factorization. Collapsed quality may induce
#'   additional dependence through integrated group effects. The correlation
#'   coordinate is inactive for share-only or margin-only data and when no
#'   margin is observed.
#' @param share_likelihood Share residual family: \code{"gaussian"}
#'   (default) or \code{"student_t"}.
#' @param quality_parameterization Quality effects are \code{"collapsed"}
#'   (default) or \code{"sampled"}; collapsed quality integrates Gaussian
#'   group effects. Relative shares also support market residual scales.
#' @param quality_scale_parameterization Sampler coordinates for the Gaussian
#'   share-noise and quality scales. \code{"legacy"} (default) samples
#'   \code{log(sigma_share)} and the positive quality scale directly.
#'   \code{"total_fraction"} is an exact experimental reparameterization that
#'   samples the log total scale and logit share-noise variance fraction; it
#'   requires Gaussian shares, collapsed quality, and a common residual scale.
#' @param share_residual_model Share residual decomposition. \code{"auto"}
#'   uses \code{"demand_shock"} for relative Gaussian shares and margins,
#'   estimating independent measurement SD alongside economic demand shocks.
#'   \code{"combined"} preserves the historical residual target. Explicit
#'   demand-shock decomposition requires relative Gaussian shares and margins.
#' @param share_basis \code{"relative"} (default) uses J-1 orthonormal
#'   conditional quantity-share contrasts per market-year and Gaussian residuals.
#'   \code{"absolute"} retains the absolute log-share likelihood.
#' @param market_intercept_parameterization Leave \code{NULL} for relative
#'   shares, which derive a market-year intercept without an intercept prior.
#'   For absolute shares \code{NULL} resolves to \code{"sampled"}; the
#'   optional \code{"collapsed"} mode integrates the existing Gaussian
#'   multi-market hierarchy subject to its existing restrictions.
#' @param margin_likelihood Margin residual family: \code{"student_t"} or
#'   \code{"gaussian"}; \code{NULL} (default) follows
#'   \code{share_likelihood}, so the resolved default is Gaussian.
#' @param quality_scope Quality incidence is \code{"market"} (default), which
#'   centers persistent quality separately within each market while retaining
#'   the original ownership/ranking \code{group} field. \code{"global"}
#'   retains the historical pooled scope.
#' @param use_market_resid_scale Logical.
#' @param use_alpha_market_pool Logical.
#' @param use_s0_market_year_pool Logical.
#' @param use_s0_market_pool Logical. If true, use one latent outside quantity
#'   share per market before any market-year \code{X_s0} adjustment.
#'   The preparation helpers retain these explicit legacy controls; resolved
#'   pooling mode is recorded in the returned list attributes.
#' @param use_hmt Logical.
#' @param use_centered_alpha Logical.
#' @param use_centered_s0_pool Logical. Select the centered parameterization
#'   for either outside-share pooling mode.
#' @param market_s0_parameterization Character string selecting legacy,
#'   shifted rotated, or joint orthogonal market/outside-share Stan
#'   coordinates. The shifted rotation is a no-op for single-market data. The
#'   joint rotation requires multiple markets and a noncentered market-level
#'   outside-share hierarchy.
#' @param price_standardization Optional explicit price center and scale for relative-share Logit.
#' @param priors Named list of prior hyperparameters.
#' @param X_s0 Optional model matrix for s0 covariates.
#' @param outside_price Positive scalar or one value per market-year.
#' @param grainsize Positive integer reduce-sum chunk size.
#' @param margin_observed Optional logical margin-observation mask.
#' @param likelihood_mode Integer: 1 joint, 2 share only, 3 margin only.
#' @param loo_cluster Optional natural predictive-cluster identifier.
#' @param estimate_df Logical; estimate the Student-t degrees of freedom.
#' @param resid_df_fixed Fixed Student-t degrees of freedom when
#'   \code{estimate_df = FALSE}.
#' @param k_support Explicit unique integer leader counts. Fringe supports may
#'   include zero; Stackelberg supports must be positive.
#' @param k_prior Positional probabilities corresponding to \code{k_support};
#'   \code{NULL} gives a uniform prior.
#' @return A list suitable for passing to a CmdStanR model. The returned
#'   list has provenance attributes \code{market_year_size}, \code{N_mt}, and
#'   \code{N_mt_by_observation}. \code{N_mt} is the positive total of the
#'   original inside quantities in each market-year, in the input quantity
#'   units; it is not a likelihood input.
#' @keywords internal
prepare_stan_data <- function(prices, quantities, margins, market, year, group,
                              supply_model, use_cutoff = FALSE,
                              market_side = "input",
                              use_rho = TRUE,
                              use_market_resid_scale = FALSE,
                              use_hmt = FALSE,
                              use_alpha_market_pool = TRUE,
                              use_s0_market_year_pool = FALSE,
                              use_s0_market_pool = FALSE,
                              use_centered_alpha = FALSE,
                              use_centered_s0_pool = FALSE,
                              market_s0_parameterization = c("legacy", "rotated", "joint"),
                              priors = list(), X_s0 = NULL,
                              grainsize = 1L,
                              margin_observed = NULL,
                              outside_price = 1,
                              likelihood_mode = 1L,
                              loo_cluster = market,
                              estimate_df = FALSE,
                              resid_df_fixed = NULL,
                              structure = NULL,
                              cutoff_scale = NULL,
                              partition_prior = "cutoff",
                              k_support = NULL,
                              k_prior = NULL,
                              k_scope = "market",
                              share_likelihood = c("gaussian", "student_t"),
                              quality_parameterization = c("collapsed", "sampled"),
                              quality_scale_parameterization = c("legacy", "total_fraction"),
                              market_intercept_parameterization = NULL,
                              margin_likelihood = NULL,
                              quality_scope = c("market", "global"),
                              share_basis = c("relative", "absolute"),
                              price_standardization = NULL,
                              share_residual_model = c("auto", "demand_shock", "combined")) {
  .prepare_demand_data(
    demand_model = "logit",
    partition_prior_supplied = !missing(partition_prior),
    prices = prices,
    quantities = quantities,
    margins = margins,
    market = market,
    year = year,
    group = group,
    supply_model = supply_model,
    use_cutoff = use_cutoff,
    market_side = market_side,
    use_rho = use_rho,
    use_market_resid_scale = use_market_resid_scale,
    use_hmt = use_hmt,
    use_alpha_market_pool = use_alpha_market_pool,
    use_s0_market_year_pool = use_s0_market_year_pool,
    use_s0_market_pool = use_s0_market_pool,
    use_centered_alpha = use_centered_alpha,
    use_centered_s0_pool = use_centered_s0_pool,
    market_s0_parameterization = market_s0_parameterization,
    priors = priors,
    X_s0 = X_s0,
    grainsize = grainsize,
    margin_observed = margin_observed,
    outside_price = outside_price,
    likelihood_mode = likelihood_mode,
    loo_cluster = loo_cluster,
    estimate_df = estimate_df,
    resid_df_fixed = resid_df_fixed,
    structure = structure,
    cutoff_scale = cutoff_scale,
    partition_prior = partition_prior,
    k_support = k_support,
    k_prior = k_prior,
    k_scope = k_scope,
    share_likelihood = share_likelihood,
    quality_parameterization = quality_parameterization,
    quality_scale_parameterization = quality_scale_parameterization,
    market_intercept_parameterization = market_intercept_parameterization,
    margin_likelihood = margin_likelihood,
    quality_scope = quality_scope,
    share_basis = share_basis,
    price_standardization = price_standardization,
    share_residual_model = share_residual_model
  )
}

#' Prepare Stan Data for CES Demand
#'
#' Transforms user-supplied vectors into the list expected by the CES Stan
#' model. The likelihood uses the same conditional quantity-share and inverse
#' normalized-margin outcomes as the Logit model; revenue shares are retained
#' for the CES supply first-order conditions.
#'
#' @inheritParams prepare_stan_data
#' @return A list suitable for passing to a CmdStanR model. The returned
#'   list has provenance attributes \code{market_year_size}, \code{N_mt}, and
#'   \code{N_mt_by_observation}. \code{N_mt} is the positive total of the
#'   original inside quantities in each market-year, in the input quantity
#'   units; it is not a likelihood input.
#' @keywords internal
prepare_ces_stan_data <- function(prices, quantities, margins, market, year,
                                  group, supply_model, use_cutoff, use_rho,
                                  use_hmt, priors, X_s0 = NULL,
                                  market_side = "output",
                                  grainsize = 1L,
                                  use_market_resid_scale = FALSE,
                                  use_alpha_market_pool = FALSE,
                                  use_s0_market_year_pool = FALSE,
                                  use_s0_market_pool = FALSE,
                                  use_centered_alpha = FALSE,
                                  use_centered_s0_pool = FALSE,
                                  market_s0_parameterization = c("legacy", "rotated", "joint"),
                                  margin_observed = NULL,
                                  outside_price = 1,
                                  likelihood_mode = 1L,
                                  loo_cluster = market,
                                  estimate_df = FALSE,
                                  resid_df_fixed = NULL,
                                  structure = NULL,
                                  cutoff_scale = NULL,
                                  partition_prior = "cutoff",
                                  k_support = NULL,
                                  k_prior = NULL,
                                  k_scope = "market",
                                  share_likelihood = c("gaussian", "student_t"),
                                  quality_parameterization = c("collapsed", "sampled"),
                                  quality_scale_parameterization = c("legacy", "total_fraction"),
                                  market_intercept_parameterization = NULL,
                                  margin_likelihood = NULL,
                                  quality_scope = c("market", "global"),
                                  share_basis = c("relative", "absolute"),
                                  share_residual_model = c("auto", "demand_shock", "combined")) {
  .prepare_demand_data(
    demand_model = "ces",
    partition_prior_supplied = !missing(partition_prior),
    prices = prices,
    quantities = quantities,
    margins = margins,
    market = market,
    year = year,
    group = group,
    supply_model = supply_model,
    use_cutoff = use_cutoff,
    market_side = market_side,
    use_rho = use_rho,
    use_market_resid_scale = use_market_resid_scale,
    use_hmt = use_hmt,
    use_alpha_market_pool = use_alpha_market_pool,
    use_s0_market_year_pool = use_s0_market_year_pool,
    use_s0_market_pool = use_s0_market_pool,
    use_centered_alpha = use_centered_alpha,
    use_centered_s0_pool = use_centered_s0_pool,
    market_s0_parameterization = market_s0_parameterization,
    priors = priors,
    X_s0 = X_s0,
    grainsize = grainsize,
    margin_observed = margin_observed,
    outside_price = outside_price,
    likelihood_mode = likelihood_mode,
    loo_cluster = loo_cluster,
    estimate_df = estimate_df,
    resid_df_fixed = resid_df_fixed,
    structure = structure,
    cutoff_scale = cutoff_scale,
    partition_prior = partition_prior,
    k_support = k_support,
    k_prior = k_prior,
    k_scope = k_scope,
    share_likelihood = share_likelihood,
    quality_parameterization = quality_parameterization,
    quality_scale_parameterization = quality_scale_parameterization,
    market_intercept_parameterization = market_intercept_parameterization,
    margin_likelihood = margin_likelihood,
    quality_scope = quality_scope,
    share_basis = share_basis,
    price_standardization = NULL,
    share_residual_model = share_residual_model
  )
}

#' Compute Alpha Prior from Data and Supply FOC
#'
#' Uses **share-weighted mean and SD** of observation-level FOC-implied
#' alphas to derive a log-scale prior for the price coefficient. Large products
#' receive more weight in calibration, reducing sensitivity to small-product outliers.
#'
#' @param shares Numeric vector of within-market-year quantity shares.
#' @param margins_abs Numeric vector of absolute price-cost margins (not Lerner indices).
#' @param s0_reference Probability-scale outside share used to calibrate the
#'   FOC prior. Conditional inside shares do not identify this quantity.
#' @param mky_int Integer vector mapping observations to market-years.
#' @param supply_model Integer 1--5.
#' @param price_sd Standard deviation of prices used by the standardized Stan
#'   coefficient. The FOC-implied structural alpha is multiplied by this
#'   value before taking logs.
#' @return A list with elements \code{mean} and \code{sd} on log scale.
#' @keywords internal
compute_alpha_prior <- function(shares, margins_abs, s0_reference, mky_int,
                                supply_model, price_sd = 1.0) {
  shares <- bounded01(shares)
  margins_abs <- pmax(margins_abs, 1e-12)
  s0 <- if (length(s0_reference) == 1L) {
    rep(bounded01(s0_reference), length(shares))
  } else {
    bounded01(s0_reference[mky_int])
  }
  margin_inv <- 1.0 / margins_abs

  conduct <- if (supply_model == 1L) {
    1.0 - shares * (1.0 - s0)
  } else if (supply_model == 2L) {
    rep(1.0, length(shares))
  } else if (supply_model == 3L) {
    s0 / (s0 + shares)
  } else {
    denom <- pmin(0.99, shares * (1.0 - s0))
    denom / (-log1p(-denom))
  }

  alpha_draws <- margin_inv / pmax(conduct, 1e-12)
  # Stan estimates a = alpha * sd(price), not structural alpha.
  alpha_draws <- alpha_draws * max(price_sd, 1e-8)

  # Pass shares as weights for share-weighted calibration
  log_prior_from_positive_draws(alpha_draws, weights = shares)
}

#' Compute CES Gamma Prior from Data and Supply FOC
#'
#' Uses **revenue-share-weighted mean and SD** of observation-level
#' FOC-implied CES coefficients to derive a log-scale prior for the standardized
#' elasticity coefficient.
#'
#' @param revShare Numeric vector of revenue shares.
#' @param margins Numeric vector of Lerner indices (p-c)/p.
#' @param s0_reference Probability-scale outside revenue share used to
#'   convert conditional inside shares to unconditional shares.
#' @param mky_int Integer vector mapping observations to market-years.
#' @param supply_model Integer 1--5.
#' @param log_price_sd Scale used to convert structural gamma to the
#'   standardized coefficient estimated by the Stan model.
#' @return A list with elements \code{mean} and \code{sd} on log scale.
#' @keywords internal
compute_gamma_prior <- function(revShare, margins, s0_reference, mky_int,
                                supply_model, log_price_sd = 1.0) {
  revShare <- bounded01(revShare)
  margins <- bounded01(margins)
  s0 <- if (length(s0_reference) == 1L) {
    rep(bounded01(s0_reference), length(revShare))
  } else {
    bounded01(s0_reference[mky_int])
  }
  rev_share_uncond <- revShare * (1.0 - s0)

  gamma_draws <- if (supply_model == 1L) {
    (1 / margins - rev_share_uncond) / (1 - rev_share_uncond)
  } else if (supply_model == 2L) {
    1 / margins
  } else if (supply_model == 3L) {
    denom <- margins - rev_share_uncond
    out <- rep(NA_real_, length(margins))
    ## Solve the full CES Marshallian Cournot FOC for gamma.  With q the
    ## unconditional firm revenue share and s0 the outside revenue share,
    ## L = [1 + (gamma - 1)(s0 + q)] /
    ##     [gamma {1 + (gamma - 1)s0}].
    A <- margins * s0
    B <- margins * (1 - s0) - (s0 + rev_share_uncond)
    C <- -(1 - s0 - rev_share_uncond)
    disc <- B^2 - 4 * A * C
    ok <- is.finite(A) & is.finite(B) & is.finite(C) &
      is.finite(disc) & disc >= 0 & A > 0
    out[ok] <- (-B[ok] + sqrt(disc[ok])) / (2 * A[ok])
    out
  } else {
    1.0 + log1p(-rev_share_uncond) / log1p(-margins)
  }

  # Filter to finite, valid gamma values
  valid <- is.finite(gamma_draws) & gamma_draws > 1.0
  gamma_draws_valid <- gamma_draws[valid]
  revShare_valid <- revShare[valid]

  a_draws <- (gamma_draws_valid - 1.0) * max(log_price_sd, 1e-8)

  # Pass revenue shares as weights for share-weighted calibration
  log_prior_from_positive_draws(a_draws, weights = revShare_valid)
}

#' Validate Inputs for bayes_est
#' @keywords internal
validate_inputs <- function(prices, quantities, margins, market, year, group,
                             margin_observed = NULL) {
  N <- length(prices)

  if (N == 0L) {
    stop("At least one observation is required.")
  }
  if (!is.numeric(prices) || !is.numeric(quantities) || !is.numeric(margins)) {
    stop("'prices', 'quantities', and 'margins' must be numeric vectors.")
  }

  if (length(quantities) != N) {
    stop("'quantities' must have the same length as 'prices'.")
  }
  if (length(margins) != N) {
    stop("'margins' must have the same length as 'prices'.")
  }
  if (is.null(margin_observed)) {
    if (any(margins <= 0 | !is.finite(margins))) {
      stop("'margins' must be positive and finite.")
    }
  } else {
    if (length(margin_observed) != N) {
      stop("'margin_observed' must have the same length as 'prices'.")
    }
    observed <- as.logical(margin_observed) & !is.na(margin_observed)
    observed_margins <- margins[observed]
    if (any(observed_margins <= 0 | !is.finite(observed_margins))) {
      stop("'margins' must be positive and finite for observed (margin_observed == TRUE) rows.")
    }
  }
  if (any(quantities <= 0 | !is.finite(quantities))) {
    stop("'quantities' must be positive and finite.")
  }
  if (any(prices <= 0 | !is.finite(prices))) {
    stop("'prices' must be positive and finite.")
  }
  if (length(market) != N) {
    stop("'market' must have the same length as 'prices'.")
  }
  if (length(year) != N) {
    stop("'year' must have the same length as 'prices'.")
  }
  if (length(group) != N) {
    stop("'group' must have the same length as 'prices'.")
  }
  if (anyNA(market) || anyNA(year) || anyNA(group)) {
    stop("'market', 'year', and 'group' identifiers may not be missing.")
  }

  invisible(TRUE)
}
# Current fitted-object/model contract. Increment whenever the Stan likelihood
# changes in a way that makes serialized fits unsuitable for comparison or
# simulation under the current package.
.antitrust_bayes_model_spec_version <- 15L

# Arithmetic mean of a logistic-normal random variable. The outside-share
# prior is parameterized on the logit scale in Stan, while FOC prior
# calibration needs a probability-scale reference.
logit_normal_mean <- function(location, scale) {
  if (!is.finite(location) || !is.finite(scale) || scale < 0) {
    stop("Logistic-normal location and scale must be finite, with scale >= 0.")
  }
  if (scale == 0) return(stats::plogis(location))

  stats::integrate(
    function(z) stats::plogis(location + scale * z) * stats::dnorm(z),
    lower = -Inf,
    upper = Inf,
    rel.tol = 1e-10
  )$value
}

validate_fit_spec <- function(fit) {
  fit_version <- attr(fit@stan_data, "model_spec_version", exact = TRUE)
  if (is.null(fit_version) ||
      length(fit_version) != 1L || is.na(fit_version) ||
      !as.integer(fit_version) %in% c(14L, .antitrust_bayes_model_spec_version)) {
    found <- if (is.null(fit_version)) "pre-versioned" else as.character(fit_version)
    stop(
      "This fit uses antitrustBayes model specification ", found,
      "; the current specification is ", .antitrust_bayes_model_spec_version,
      ". Refit it with bayes_est() before comparison or simulation.",
      call. = FALSE
    )
  }
  metadata_version <- fit@metadata$model_spec_version
  if (!is.null(metadata_version) &&
      !identical(as.integer(metadata_version), as.integer(fit_version)))
    stop("Fitted model specification metadata disagree.", call. = FALSE)
  if (as.integer(fit_version) == 14L &&
      ((!is.null(fit@stan_data$share_residual_model) &&
        !isTRUE(fit@stan_data$share_residual_model == 1L)) ||
       (!is.null(fit@metadata$share_residual_model) &&
        !identical(fit@metadata$share_residual_model, "combined"))))
    stop("Specification-14 fits cannot contain the new demand-shock model.", call. = FALSE)
  invisible(TRUE)
}
