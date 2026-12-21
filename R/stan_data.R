# Conditional quantity shares enter both likelihoods. CES supply and
# ordered-k rankings use revenue shares instead of quantity shares.
.stan_market_shares <- function(prices, quantities, mky, group, n_cells, ces) {
  quantity <- numeric(length(prices))
  firm <- numeric(length(prices))
  if (ces) {
    revenue <- prices * quantities
    rev_share <- numeric(length(prices))
    price_index <- numeric(n_cells)
  }
  for (m in seq_len(n_cells)) {
    idx <- which(mky == m)
    quantity[idx] <- quantities[idx] / sum(quantities[idx])
    if (ces) {
      rev_share[idx] <- revenue[idx] / sum(revenue[idx])
      price_index[m] <- sum(prices[idx] * quantity[idx])
    }
    for (g in unique(group[idx])) {
      products <- idx[group[idx] == g]
      firm[products] <- if (ces) sum(rev_share[products]) else sum(quantity[products])
    }
  }
  list(quantity = quantity, firm = firm,
       ranking = if (ces) rev_share else quantity,
       price_index = if (ces) price_index else NULL)
}

# Keep each caller's defaults and positional arguments at its entry point.
# In particular an omitted partition_prior differs from an explicit "cutoff".
.prepare_demand_data <- function(
    demand_model, partition_prior_supplied, prices, quantities, margins, market, year,
    group, supply_model, use_cutoff, market_side, use_rho, use_market_resid_scale,
    use_hmt, use_alpha_market_pool, use_s0_market_year_pool, use_s0_market_pool,
    use_centered_alpha, use_centered_s0_pool, market_s0_parameterization, priors, X_s0,
    grainsize, margin_observed, outside_price, likelihood_mode, loo_cluster,
    estimate_df, resid_df_fixed, structure, cutoff_scale, partition_prior, k_support,
    k_prior, k_scope, share_likelihood, quality_parameterization,
    quality_scale_parameterization, market_intercept_parameterization,
    margin_likelihood, quality_scope, share_basis, price_standardization,
    share_residual_model) {
  ces <- demand_model == "ces"
  basis <- .resolve_share_basis(share_basis, share_likelihood, margin_likelihood,
                                market_intercept_parameterization, market_s0_parameterization)
  share_basis <- basis$name
  residual_model <- .resolve_share_residual_model(share_residual_model,
    share_basis, share_likelihood, margin_likelihood)
  N <- length(prices)
  quality_scope <- match.arg(quality_scope, c("market", "global"))
  n_market_requested <- nlevels(droplevels(as.factor(market)))
  market_intercept_resolution <- .resolve_market_intercept_parameterization(
    market_intercept_parameterization = market_intercept_parameterization,
    N_market = n_market_requested,
    share_basis = share_basis,
    share_likelihood = share_likelihood,
    margin_likelihood = margin_likelihood,
    quality_parameterization = quality_parameterization,
    quality_scope = quality_scope,
    likelihood_mode = likelihood_mode,
    market_s0_parameterization = market_s0_parameterization,
    use_market_resid_scale = use_market_resid_scale,
    quality_scale_parameterization = quality_scale_parameterization
  )
  likelihood_modes <- .resolve_likelihood_modes(
    share_likelihood = share_likelihood,
    quality_parameterization = quality_parameterization,
    margin_likelihood = margin_likelihood,
    use_rho = use_rho,
    use_market_resid_scale = use_market_resid_scale,
    estimate_df = estimate_df,
    likelihood_mode = likelihood_mode,
    quality_scope = quality_scope,
    market_intercept_parameterization = market_intercept_resolution$effective
  )
  share_likelihood <- likelihood_modes$share_likelihood
  margin_likelihood <- likelihood_modes$margin_likelihood
  quality_parameterization <- likelihood_modes$quality_parameterization
  quality_scale_resolution <- .resolve_quality_scale_parameterization(
    quality_scale_parameterization = quality_scale_parameterization,
    quality_parameterization = quality_parameterization,
    share_likelihood = share_likelihood,
    use_market_resid_scale = use_market_resid_scale,
    market_intercept_parameterization = market_intercept_resolution$effective
  )
  estimate_df <- isTRUE(estimate_df) && isTRUE(likelihood_modes$df_active)
  if (!estimate_df && identical(likelihood_modes$share_likelihood, "gaussian") &&
      identical(likelihood_modes$margin_likelihood, "gaussian")) {
    resid_df_fixed <- NULL
  }
  market_side <- match.arg(market_side, c("input", "output"))
  if (ces && market_side != "output") {
    stop("CES estimation currently supports output markets only; use ",
         "demand_model = \"logit\" for input markets.")
  }
  market_sign <- if (market_side == "input") 1L else -1L
  resolved_structure <- .stack_resolve_structure(
    structure = structure, use_cutoff = use_cutoff,
    use_cutoff_supplied = FALSE
  )
  exact_structure <- resolved_structure$supplied &&
    resolved_structure$name %in% c("fringe", "stackelberg")
  if (exact_structure) {
    if (!partition_prior_supplied) partition_prior <- "ordered_k"
    partition_prior <- match.arg(partition_prior, c("cutoff", "ordered_k"))
    if (resolved_structure$name == "stackelberg" && partition_prior != "ordered_k") {
      stop("Explicit Stackelberg requires partition_prior = 'ordered_k'.")
    }
    if (partition_prior == "ordered_k") {
      if (is.null(k_support)) stop("Explicit ordered-k structures require 'k_support'.")
      if (!identical(k_scope, "market")) {
        stop("Exact ordered-k uses one partition per market; 'k_scope' must be 'market'.")
      }
      if (is.list(k_prior)) {
        stop("Exact ordered-k requires a positional numeric 'k_prior' vector.")
      }
    } else if (!is.null(k_support) || !is.null(k_prior)) {
      stop("'k_support' and 'k_prior' require partition_prior = 'ordered_k'.")
    }
  } else {
    ## Omitted structure retains legacy simultaneous/smooth-fringe behavior.
    partition_prior <- "cutoff"
    k_support <- NULL
    k_prior <- NULL
  }
  k_scope <- match.arg(k_scope, c("market", "period"))
  .stack_validate_public_k(k_support, k_prior, resolved_structure$name)
  if (resolved_structure$name %in% c("stackelberg", "fringe") &&
      partition_prior == "ordered_k" && !(supply_model %in% c(1L, 3L))) {
    stop("Exact ordered-k fringe/Stackelberg supports only Bertrand and Cournot supply models.")
  }
  cutoff_scale_supplied <- !is.null(cutoff_scale)
  if (identical(resolved_structure$name, "simultaneous") && cutoff_scale_supplied) {
    stop("'cutoff_scale' is only defined for fringe and Stackelberg structures.")
  }
  if (identical(resolved_structure$name, "stackelberg") &&
      identical(partition_prior, "ordered_k") && cutoff_scale_supplied) {
    stop("'cutoff_scale' is not defined for partition_prior = 'ordered_k'.")
  }
  if (exact_structure && identical(partition_prior, "ordered_k") &&
      cutoff_scale_supplied) {
    stop("'cutoff_scale' is not defined for exact ordered-k structures.")
  }
  if (exact_structure && identical(partition_prior, "ordered_k")) {
    cutoff_scale <- NULL
  } else {
    cutoff_scale <- .stack_resolve_scale(resolved_structure$name, cutoff_scale)
  }

  if (is.null(margin_observed)) {
    margin_observed <- rep(TRUE, N)
  }
  margin_observed <- as.logical(margin_observed) & !is.na(margin_observed)

  if (ces) {
    # Masked rows may carry NA/invalid margins -- their likelihood term is
    # never read by Stan, so substitute a dummy placeholder before validating
    # and computing the inverse normalized margin.
    margins[!margin_observed] <- 0.5

    # CES FOCs require L < 1 (positive marginal costs), checked on observed rows.
    if (any(margins[margin_observed] >= 1)) {
      stop("CES demand requires Lerner indices strictly less than 1. ",
           "Found ", sum(margins[margin_observed] >= 1), " observation(s) with L >= 1. ",
           "Use demand_model = \"logit\" for input markets with L >= 1.")
    }
  }

  # Encode factors
  market_f <- droplevels(as.factor(market))
  year_f <- droplevels(as.factor(year))
  group_f <- droplevels(as.factor(group))

  market_int <- as.integer(market_f)
  year_int <- as.integer(year_f)
  group_int <- as.integer(group_f)

  N_market <- nlevels(market_f)
  N_year <- nlevels(year_f)
  N_group <- nlevels(group_f)

  is_single_market <- as.integer(N_market == 1L)

  # Market-year indexing
  mky_labels <- paste(market_int, year_int, sep = "_")
  mky_f <- as.factor(mky_labels)
  mky_int <- as.integer(mky_f)
  N_market_year <- nlevels(mky_f)
  s0_resolution <- .resolve_s0_pooling(
    s0_pooling_supplied = FALSE,
    use_s0_market_pool = use_s0_market_pool,
    use_s0_market_year_pool = use_s0_market_year_pool,
    legacy_supplied = TRUE,
    N_market = N_market,
    N_market_year = N_market_year
  )
  use_s0_market_pool <- s0_resolution$use_s0_market_pool
  use_s0_market_year_pool <- s0_resolution$use_s0_market_year_pool
  market_s0_resolution <- .resolve_market_s0_parameterization(
    market_s0_parameterization, N_market,
    use_s0_market_pool = use_s0_market_pool,
    use_centered_s0_pool = use_centered_s0_pool
  )
  outside_price <- resolve_outside_price(outside_price, N_market_year)
  cluster_f <- droplevels(as.factor(loo_cluster))
  if (length(cluster_f) != N || anyNA(cluster_f)) {
    stop("'loo_cluster' must have one non-missing value per observation.")
  }
  cluster_int <- as.integer(cluster_f)
  N_cluster <- nlevels(cluster_f)
  margin_idx <- which(margin_observed)
  N_margin <- length(margin_idx)
  quality_incidence <- .build_quality_incidence(
    market_int = market_int, group_int = group_int,
    market_levels = levels(market_f), group_levels = levels(group_f),
    quality_scope = quality_scope, margin_idx = margin_idx
  )
  if (quality_parameterization == "collapsed" && isTRUE(use_rho) &&
      likelihood_mode == 1L && N_market > 1L && N_margin > 0L) {
    .resolve_likelihood_modes(
      share_likelihood = likelihood_modes$share_likelihood,
      quality_parameterization = likelihood_modes$quality_parameterization,
      margin_likelihood = likelihood_modes$margin_likelihood,
      use_rho = use_rho,
      use_market_resid_scale = use_market_resid_scale,
      estimate_df = estimate_df,
      N_market = N_market, N_margin = N_margin,
      likelihood_mode = likelihood_mode,
      exact_k = exact_structure && identical(partition_prior, "ordered_k"),
      quality_scope = quality_scope,
      market_intercept_parameterization = market_intercept_resolution$effective
    )
  }
  if (any(vapply(split(cluster_int, mky_int), function(x) length(unique(x)) > 1L,
                 logical(1)))) {
    stop("'loo_cluster' must be constant within each market-year equilibrium.")
  }

  # Build market_year -> market and market_year -> year maps
  mky_to_market <- integer(N_market_year)
  mky_to_year <- integer(N_market_year)
  for (i in seq_len(N)) {
    mky_to_market[mky_int[i]] <- market_int[i]
    mky_to_year[mky_int[i]] <- year_int[i]
  }

  market_year_size <- .market_year_quantity_size(
    quantities = quantities,
    observation_to_market_year = mky_int,
    market_year_labels = levels(mky_f)
  )

  shares <- .stan_market_shares(prices, quantities, mky_int, group_int, N_market_year, ces)
  if (ces) {
    log_prices <- log(prices)
    log_price_sd <- safe_sd(log_prices)
    price_fields <- list(
      log_price_std = array((log_prices - mean(log_prices)) / log_price_sd, dim = N),
      log_price_sd = log_price_sd
    )
    supply_fields <- list(revShare = array(shares$ranking, dim = N),
                          firm_revShare = array(shares$firm, dim = N))
  } else {
    if (!is.null(price_standardization) && share_basis != "relative")
      stop("Supplied price standardization currently requires relative-share Logit.")
    price_standardization <- .resolve_price_standardization(prices, price_standardization)
    price_fields <- list(
      price_std = array((prices - price_standardization$center) / price_standardization$scale,
                        dim = N),
      price_sd = price_standardization$scale
    )
    supply_fields <- list(firm_shareIn = array(shares$firm, dim = N))
    margins[!margin_observed] <- 1.0
  }
  marginNormInv <- 1.0 / margins
  share_comp <- compositional_share_data(shares$quantity, mky_int, N_market_year)
  log_shareIn <- share_comp$log_share
  clr_shareIn <- share_comp$clr_share
  log_marginNormInv <- log(pmax(marginNormInv, 1e-12))

  # S0 covariates
  if (is.null(X_s0)) {
    K_s0 <- 0L
    X_s0_mat <- matrix(0, nrow = N_market_year, ncol = 0)
  } else {
    X_s0_mat <- as.matrix(X_s0)
    if (nrow(X_s0_mat) != N_market_year) {
      stop("'X_s0' must have one row per market-year.")
    }
    if (!is.numeric(X_s0_mat) || any(!is.finite(X_s0_mat))) {
      stop("'X_s0' must be a finite numeric matrix.")
    }
    K_s0 <- ncol(X_s0_mat)
  }

  # Default outside-share prior is logistic-normal with arithmetic mean 20%
  # and 5th percentile 10%: location = -1.4467864, scale = 0.4562340.
  default_priors <- bayes_prior_manifest("baseline")
  # Override with user priors
  for (nm in names(priors)) {
    if (nm %in% names(default_priors)) {
      default_priors[[nm]] <- priors[[nm]]
    } else {
      warning("Unknown prior parameter '", nm, "' ignored.")
    }
  }

  default_priors <- .normalize_hierarchical_sd_priors(default_priors)
  s0_prior_reference <- logit_normal_mean(
    default_priors$s0_prior_mean,
    default_priors$s0_prior_sd
  )
  if (ces) {
    R0_prior_reference <- stats::plogis(
      stats::qlogis(s0_prior_reference) + log(outside_price) -
        log(shares$price_index)
    )
  }
  if (!is.null(resid_df_fixed)) default_priors$resid_df_fixed <- resid_df_fixed
  validate_priors(default_priors)
  if (!likelihood_mode %in% 1:3) {
    stop("'likelihood_mode' must be 1 (joint), 2 (share), or 3 (margin).")
  }

  # HMT data use a dimensionless normalized margin, matching the elasticity.
  avg_price_hmt <- mean(prices)
  avg_margin_hmt <- if (any(margin_observed)) {
    mean(margins[margin_observed])
  } else {
    0.0
  }
  ssnip_hmt <- 0.05

  stan_data <- c(
    list(N = N, shareIn = array(shares$quantity, dim = N)),
    supply_fields,
    list(
      marginNormInv = array(marginNormInv, dim = N),
      log_shareIn = array(log_shareIn, dim = N),
      clr_shareIn = array(clr_shareIn, dim = N),
      log_marginNormInv = array(log_marginNormInv, dim = N),
      price = array(as.numeric(prices), dim = N)
    ),
    price_fields,
    list(outside_price = array(outside_price, dim = N_market_year)),
    if (ces) list(inside_price_index = array(shares$price_index, dim = N_market_year)),
    list(
      market_sign = market_sign,
      N_market = N_market,
      market = array(market_int, dim = N),
      N_group = N_group,
      group = array(group_int, dim = N),
      N_year = N_year,
      year = array(year_int, dim = N),
      supply_model = supply_model,
      use_cutoff = as.integer(use_cutoff),
      cutoff_scale = cutoff_scale,
      grainsize = as.integer(max(1L, grainsize)),
      N_market_year = N_market_year,
      market_year_idx = array(mky_int, dim = N),
      mky_n = array(share_comp$mky_n, dim = N_market_year),
      mky_start = array(share_comp$mky_start, dim = N_market_year),
      obs_order = array(share_comp$obs_order, dim = N),
      N_cluster = N_cluster,
      cluster = array(cluster_int, dim = N),
      likelihood_mode = as.integer(likelihood_mode),
      margin_obs = array(as.integer(margin_observed), dim = N),
      N_margin = as.integer(N_margin),
      margin_idx = array(as.integer(margin_idx), dim = N_margin),
      share_likelihood = likelihood_modes$share_likelihood_code,
      share_residual_model = residual_model$code,
      margin_likelihood = likelihood_modes$margin_likelihood_code,
      quality_parameterization = likelihood_modes$quality_parameterization_code,
      quality_scale_parameterization = quality_scale_resolution$code,
      market_intercept_parameterization = market_intercept_resolution$code,
      quality_scope = quality_incidence$quality_scope_code,
      N_quality = quality_incidence$N_quality,
      obs_to_quality = array(quality_incidence$obs_to_quality, dim = N),
      N_quality_block = quality_incidence$N_quality_block,
      quality_block_start = array(quality_incidence$quality_block_start),
      quality_block_n = array(quality_incidence$quality_block_n),
      N_quality_coord = quality_incidence$N_quality_coord,
      quality_coord_start = array(quality_incidence$quality_coord_start),
      market_obs_order = array(quality_incidence$market_obs_order, dim = N),
      market_obs_start = array(quality_incidence$market_obs_start),
      market_obs_n = array(quality_incidence$market_obs_n),
      market_margin_order = array(quality_incidence$market_margin_order,
                                  dim = N_margin),
      market_margin_start = array(quality_incidence$market_margin_start),
      market_margin_n = array(quality_incidence$market_margin_n),
      K_s0 = K_s0,
      X_s0 = X_s0_mat,
      mky_to_market = array(mky_to_market),
      mky_to_year = array(mky_to_year),
      is_single_market = is_single_market,
      use_rho = as.integer(use_rho),
      use_market_resid_scale = as.integer(use_market_resid_scale),
      use_alpha_market_pool = as.integer(use_alpha_market_pool),
      use_s0_market_year_pool = as.integer(use_s0_market_year_pool),
      use_s0_market_pool = as.integer(use_s0_market_pool),
      market_s0_parameterization = market_s0_resolution$code,
      use_centered_alpha = as.integer(use_centered_alpha),
      use_centered_s0_pool = as.integer(use_centered_s0_pool),
      use_hmt = as.integer(use_hmt),
      avg_price_hmt = avg_price_hmt,
      avg_margin_hmt = avg_margin_hmt,
      ssnip_hmt = ssnip_hmt,
      estimate_df = as.integer(estimate_df)
    ),
    default_priors
  )

  # The ordered-k builder reads market labels. Combining its list with
  # the base inputs drops attributes, so attach provenance after merging.
  ordered <- resolved_structure$name == "stackelberg" ||
    (exact_structure && identical(resolved_structure$name, "fringe") &&
     identical(partition_prior, "ordered_k"))
  if (ordered) {
    attr(stan_data, "market_levels") <- levels(market_f)
    stack_data <- .stack_append_data(
      stan_data = stan_data, mky_int = mky_int, market_int = market_int,
      group_int = group_int, group_levels = levels(group_f), shares = shares$quantity,
      revShare = shares$ranking, structure = resolved_structure,
      demand_model = demand_model, partition_prior = partition_prior,
      k_support = k_support, k_prior = k_prior, k_scope = k_scope,
      cutoff_scale = cutoff_scale
    )
    ranking_metadata <- attr(stack_data, "firm_market_ranking", exact = TRUE)
    partition_metadata <- attr(stack_data, "partition_metadata", exact = TRUE)
    stan_data <- .merge_stan_stack_data(stan_data, stack_data)
    if (!is.null(cutoff_scale)) stan_data$cutoff_scale <- cutoff_scale
  }

  attr(stan_data, "market_levels") <- levels(market_f)
  # Preserve the attribute set and order of existing saved fits.
  if (!ces && !ordered) attr(stan_data, "price_standardization") <- price_standardization
  attr(stan_data, "year_levels") <- levels(year_f)
  attr(stan_data, "group_levels") <- levels(group_f)
  attr(stan_data, "mky_levels") <- levels(mky_f)
  attr(stan_data, "cluster_levels") <- levels(cluster_f)
  attr(stan_data, "market_year_idx") <- mky_int
  attr(stan_data, "model_spec_version") <- .antitrust_bayes_model_spec_version
  attr(stan_data, "s0_prior_reference") <- s0_prior_reference
  if (ces) attr(stan_data, "R0_prior_reference") <- R0_prior_reference
  attr(stan_data, "structure") <- resolved_structure$name
  attr(stan_data, "structure_code") <- resolved_structure$code
  attr(stan_data, "cutoff_scale") <- cutoff_scale
  attr(stan_data, "partition_prior") <- partition_prior
  attr(stan_data, "k_scope") <- k_scope
  attr(stan_data, "k_support") <- k_support
  attr(stan_data, "k_prior") <- k_prior
  attr(stan_data, "share_residual_model") <- residual_model$effective
  attr(stan_data, "share_residual_model_requested") <- residual_model$requested
  attr(stan_data, "share_likelihood") <- likelihood_modes$share_likelihood
  attr(stan_data, "margin_likelihood") <- likelihood_modes$margin_likelihood
  attr(stan_data, "quality_parameterization") <- likelihood_modes$quality_parameterization
  attr(stan_data, "market_intercept_parameterization") <-
    market_intercept_resolution$requested
  attr(stan_data, "market_intercept_parameterization_requested") <-
    market_intercept_resolution$requested
  attr(stan_data, "market_intercept_parameterization_effective") <-
    market_intercept_resolution$effective
  attr(stan_data, "market_intercept_parameterization_no_op") <-
    market_intercept_resolution$no_op
  attr(stan_data, "market_intercept_coordinate_convention") <-
    market_intercept_resolution$coordinate_convention
  if (!ordered) {
    attr(stan_data, "quality_scale_parameterization") <-
      quality_scale_resolution$requested
    attr(stan_data, "quality_scale_parameterization_effective") <-
      quality_scale_resolution$effective
    attr(stan_data, "quality_scale_coordinate_convention") <-
      quality_scale_resolution$coordinate_convention
  }
  attr(stan_data, "quality_scope") <- quality_incidence$quality_scope
  attr(stan_data, "quality_scope_code") <- quality_incidence$quality_scope_code
  attr(stan_data, "quality_lookup") <- quality_incidence$quality_lookup
  attr(stan_data, "quality_incidence") <- quality_incidence
  attr(stan_data, "likelihood_mode_metadata") <- likelihood_modes
  attr(stan_data, "s0_pooling") <- s0_resolution$resolved
  attr(stan_data, "s0_pooling_requested") <- s0_resolution$requested
  attr(stan_data, "s0_pooling_resolved") <- s0_resolution$resolved
  attr(stan_data, "s0_pooling_source") <- s0_resolution$source
  attr(stan_data, "market_s0_parameterization") <-
    market_s0_resolution$requested
  attr(stan_data, "market_s0_parameterization_requested") <-
    market_s0_resolution$requested
  attr(stan_data, "market_s0_parameterization_effective") <-
    market_s0_resolution$effective
  attr(stan_data, "market_s0_rotation_active") <- market_s0_resolution$active
  attr(stan_data, "market_s0_joint_active") <- market_s0_resolution$joint_active
  attr(stan_data, "market_s0_coordinate_convention") <-
    market_s0_resolution$coordinate_convention
  if (ordered) {
    attr(stan_data, "firm_market_ranking") <- ranking_metadata
    attr(stan_data, "partition_metadata") <- partition_metadata
  }

  stan_data <- .attach_market_year_quantity_size(stan_data, market_year_size)
  stan_data <- .attach_share_basis(stan_data, basis)

  stan_data
}
