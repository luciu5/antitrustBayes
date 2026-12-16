#' Simulate counterfactuals over Bayesian structural draws
#'
#' Applies an \pkg{antitrust} counterfactual to draws stored in a
#' \code{BayesFit}. Legacy structures delegate to \code{antitrust::simulate()}.
#' Exact Stackelberg and ordered-k core-fringe structures reconstruct native
#' coordination models. Builds of \pkg{coordination} with path support solve
#' ordered ownership, cost, role, and exit changes for each selected draw.
#' A named ownership change identifies the affected products by their labels.
#'
#' \code{bayes_sim()} is retained as a convenience wrapper around this S4
#' method. New code may call \code{simulate()} directly.
#'
#' @param object,fit A \code{BayesFit}: either a Stan-estimated
#'   \code{BayesLogit} from \code{bayes_est()} or a fit created by
#'   \code{bayes_specify()}.
#' @param ownerPost A post-counterfactual ownership vector or matrix, an
#'   \code{antitrust::Counterfactual}, or a named list of either, one per
#'   simulation unit. It may be omitted for native exact hard-role cost-only
#'   counterfactuals supplied through \code{mcDelta}. An unnamed vector gives
#'   one firm ID per product in row order. A named vector updates only the
#'   products it names, in any order. Names must match unique, nonempty product
#'   labels in every selected unit. Supply \code{labels} when firm IDs repeat
#'   and the default labels are ambiguous. Use a list keyed by unit or market
#'   for different updates across units.
#' @param n_draws Number of posterior draws to simulate. By default, uses at
#'   most 200 draws.
#' @param mcDelta Optional vector of proportional marginal-cost changes for
#'   the legacy ownership interface. Put cost changes in \code{ownerPost} when
#'   it is a \code{Counterfactual}.
#' @param subset Optional logical vector selecting products for the legacy
#'   ownership interface. Put exits in \code{ownerPost} when it is a
#'   \code{Counterfactual}.
#' @param insideSize Total inside quantity. For an estimated fit the default is
#'   one, preserving the historical \code{bayes_sim()} behavior. A specified
#'   fit defaults to the value stored by \code{bayes_market()}.
#' @param priceOutside Optional positive outside-good price. The fitted or
#'   specified market value is used by default.
#' @param labels Optional product labels.
#' @param market Which markets to simulate. The specified-fit unit is named
#'   \code{"unit_1"}.
#' @param year Which years to simulate. Panel fits require an explicit year;
#'   the specified-fit year is \code{"1"}.
#' @param role_mapping Exact role realization: posterior mixture draw,
#'   posterior MAP, or legacy cutoff threshold. The default is
#'   \code{"mixture"}; threshold is unavailable for ordered-k fringe.
#' @param fixed_k Optional explicit leader or strategic-core count (scalar or
#'   named by simulation unit). Fringe permits zero.
#' @param role_offset Integer adjacent-partition sensitivity offset.
#' @param leadersPost Optional Stackelberg post-counterfactual leader override.
#' @param corePost Optional exact-fringe post-counterfactual strategic-core
#'   override. An empty vector gives a wholly MonCom post state.
#' @param demand_anchoring Demand baseline for policy simulation. If omitted
#'   (\code{NULL}), estimated fits use \code{"latent_quality"}; supplied
#'   \code{BayesSpecifiedFit} primitives retain \code{"observed"} anchoring.
#'   Explicit \code{"observed"} retains the historical observed-share reconstruction.
#'   \code{"latent_quality"} uses the fitted scoped quality state plus
#'   recovered period demand for demand-shock fits, excluding independent
#'   measurement noise. It normalizes latent relative shares while retaining
#'   the posterior outside share, and
#'   solves a new pre-policy equilibrium using the observed-share FOC cost
#'   primitive. It supports output Logit/CES and input Logit. For input Logit,
#'   the native positive dollar markdown is retained and the observed
#'   value/procurement-price primitive is held fixed.
#'   Smooth-cutoff Logit auctions have no latent value-index reconstruction
#'   and fail explicitly; \code{"observed"} retains their conditional calibration.
#' @param price_domain Eligible input Logit games default to finite real counterfactual rates.
#'   Use \code{price_domain = "positive"} to require positive rates.
#'   Output markets and CES use the positive domain. Use level changes for zero baseline rates.
#' @param draw_plan Optional object returned by
#'   \code{\link{posterior_policy_draws}}. A plan fixes posterior draw,
#'   quality, period demand, and exact-k role realizations so multiple scenarios can reuse one
#'   fit-level draw plan.
#' @param allow_experimental Explicitly allow exploratory Pathfinder draws
#'   for policy simulation.
#' @param mc.cores Number of parallel fork workers. The default is the number
#'   of detected cores capped at four; Windows always uses one.
#' @param ... Additional arguments passed to \code{antitrust::simulate()}.
#'
#' @return A \code{BayesSim} containing one \pkg{antitrust} result (or
#'   \code{CounterfactualPath}) per selected draw and simulation unit.
#'   Use \code{antitrust::calcPrices()} on a stored path to inspect its
#'   trajectory. The price arrays and welfare methods on \code{BayesSim}
#'   report the terminal step's comparison.
#'
#' @seealso \code{bayes_est()}, \code{bayes_specify()},
#'   \code{\link[antitrust]{counterfactual}},
#'   \code{\link[antitrust]{simulate}}
#'
#' @examples
#' data(pnb, package = "antitrustBayes")
#' params <- bayes_params(alpha = 0.65, s0 = 0.015, supply_model = 1L)
#' market <- bayes_market(
#'   prices = pnb$prices, quantities = pnb$quantities, margins = pnb$margins,
#'   group = pnb$group, outside_price = 1,
#'   insideSize = attr(pnb, "insideSize"), labels = pnb$bank
#' )
#' fit <- bayes_specify(params, market)
#' owner_post <- pnb$group
#' owner_post[owner_post == attr(pnb, "target")] <- attr(pnb, "acquirer")
#' result <- simulate(fit, antitrust::counterfactual(ownership = owner_post))
#'
#' @name simulate-BayesFit
NULL

## Keep parallel defaults conservative on shared machines. mclapply() cannot
## fork on Windows, so explicitly normalize that platform to one worker.
.default_mc_cores <- function() {
  if (identical(.Platform$OS.type, "windows")) return(1L)
  cores <- tryCatch(
    parallel::detectCores(logical = TRUE),
    error = function(e) NA_integer_
  )
  if (is.na(cores) || cores < 1L) cores <- 1L
  min(4L, cores)
}

.validate_mc_cores <- function(mc.cores) {
  if (length(mc.cores) != 1L || !is.finite(mc.cores) || mc.cores < 1 ||
      mc.cores != as.integer(mc.cores)) {
    stop("'mc.cores' must be a positive integer.")
  }
  if (identical(.Platform$OS.type, "windows")) return(1L)
  as.integer(mc.cores)
}

## Estimated policy states include posterior quality. Specified primitives have
## no fitted quality distribution and keep their supplied calibration by default.
.resolve_demand_anchoring <- function(fit, demand_anchoring = NULL) {
  if (is.null(demand_anchoring)) {
    return(if (methods::is(fit, "BayesSpecifiedFit")) "observed" else
      "latent_quality")
  }
  match.arg(demand_anchoring, c("observed", "latent_quality"))
}

.select_unit_arg <- function(x, idx, unit_id, market_id, n_rows,
                             scalar = FALSE, arg = "argument") {
  if (is.list(x) && !methods::is(x, "Counterfactual")) {
    keys <- c(unit_id, market_id)
    keys <- keys[nzchar(keys)]
    named_key <- intersect(keys, names(x))
    if (length(named_key)) return(x[[named_key[[1L]]]])
    if (length(x) == 1L && is.null(names(x))) return(x[[1L]])
    stop("No value for simulation unit '", unit_id, "' in '", arg, "'.")
  }
  if (is.matrix(x)) return(x)
  if (scalar && length(x) == 1L) return(x)
  if (length(x) == n_rows) return(x[idx])
  x
}

.estimated_simulation_units <- function(object, market, year) {
  validate_fit_spec(object)
  df <- object@data
  required <- c("prices", "quantities", "margins", "market", "year",
                "group", "outside_price")
  missing_fields <- setdiff(required, names(df))
  if (length(missing_fields)) {
    stop("The fitted data are missing required field(s): ",
         paste(missing_fields, collapse = ", "), ".")
  }

  market_factor <- as.factor(df$market)
  selected_markets <- levels(market_factor)
  if (!is.null(market)) {
    selected_markets <- intersect(as.character(market), selected_markets)
    if (!length(selected_markets)) {
      stop("None of the specified markets found in the fitted data.")
    }
  }

  year_factor <- as.factor(df$year)
  selected_years <- levels(year_factor)
  if (!is.null(year)) {
    selected_years <- intersect(as.character(year), selected_years)
    if (!length(selected_years)) {
      stop("None of the specified years found in the fitted data.")
    }
  }

  if (is.null(year)) {
    year_counts <- tapply(as.character(df$year), as.character(df$market),
                          function(x) length(unique(x)))
    if (any(year_counts[selected_markets] > 1L, na.rm = TRUE)) {
      stop("year must be supplied when simulating a panel fit; otherwise ",
           "different years would be treated as simultaneous products.",
           call. = FALSE)
    }
    units <- data.frame(
      unit_id = selected_markets,
      market = selected_markets,
      year = NA_character_,
      stringsAsFactors = FALSE
    )
  } else {
    units <- unique(data.frame(
      market = as.character(df$market),
      year = as.character(df$year),
      stringsAsFactors = FALSE
    ))
    units <- units[
      units$market %in% selected_markets & units$year %in% selected_years,
      , drop = FALSE
    ]
    if (!nrow(units)) {
      stop("No market-year cells match the requested market/year filters.")
    }
    units$unit_id <- paste(units$market, units$year, sep = "_")
    units <- units[, c("unit_id", "market", "year"), drop = FALSE]
    rownames(units) <- NULL
  }

  market_year_labels <- paste(
    as.integer(market_factor), as.integer(year_factor), sep = "_"
  )
  market_year_factor <- as.factor(market_year_labels)
  unit_info <- lapply(seq_len(nrow(units)), function(i) {
    idx <- if (is.na(units$year[[i]])) {
      which(as.character(df$market) == units$market[[i]])
    } else {
      which(as.character(df$market) == units$market[[i]] &
              as.character(df$year) == units$year[[i]])
    }
    list(
      unit_id = units$unit_id[[i]],
      market_id = units$market[[i]],
      year_id = units$year[[i]],
      idx = idx,
      market_index = as.integer(market_factor)[idx[[1L]]],
      market_year_index = as.integer(market_year_factor)[idx[[1L]]]
    )
  })
  list(data = df, units = units, info = unit_info)
}

.specified_simulation_units <- function(object, market, year) {
  if (!is.null(market) && !"unit_1" %in% as.character(market)) {
    stop("None of the specified markets found in the specified fit.")
  }
  if (!is.null(year) && !"1" %in% as.character(year)) {
    stop("None of the specified years found in the specified fit.")
  }
  list(
    data = object@data,
    units = data.frame(
      unit_id = "unit_1", market = "unit_1", year = "1",
      stringsAsFactors = FALSE
    ),
    info = list(list(
      unit_id = "unit_1", market_id = "unit_1", year_id = "1",
      idx = seq_len(object@market$n_prod),
      market_index = NA_integer_, market_year_index = NA_integer_
    ))
  )
}

.posterior_draw_count <- function(object, draws = NULL) {
  if (methods::is(object, "BayesSpecifiedFit")) {
    return(as.integer(object@params$n_draws))
  }
  a_market <- draws$a_market
  n <- if (is.null(dim(a_market))) length(a_market) else dim(a_market)[[1L]]
  if (length(n) != 1L || !is.finite(n) || n < 1L) {
    stop("The fitted object contains no posterior draws.", call. = FALSE)
  }
  as.integer(n)
}

.indexed_draw <- function(x, draw, index) {
  if (is.null(dim(x))) x[[draw]] else x[draw, index]
}

.estimated_draw_params <- function(object, draws, draw, unit) {
  is_ces <- identical(object@demand_model, "ces")
  a_raw <- .indexed_draw(draws$a_market, draw, unit$market_index)
  mky <- unit$market_year_index
  s0 <- if ("s0_prob" %in% names(draws)) {
    .indexed_draw(draws$s0_prob, draw, mky)
  } else if ("s0" %in% names(draws)) {
    stats::plogis(.indexed_draw(draws$s0, draw, mky))
  } else {
    stats::plogis(.indexed_draw(draws$s0_logit, draw, mky))
  }
  structure <- object@metadata$structure %||%
    attr(object@stan_data, "structure", exact = TRUE) %||%
    if (isTRUE(object@stan_data$use_cutoff == 1L)) "fringe" else "simultaneous"
  use_cutoff <- identical(structure, "fringe") || identical(structure, "stackelberg")
  cutoff_mode <- identical(object@metadata$partition_prior %||%
    attr(object@stan_data, "partition_prior", exact = TRUE) %||% "cutoff", "cutoff")
  cutoff <- if (use_cutoff && cutoff_mode) {
    .indexed_draw(draws$cutoff_share, draw, unit$market_index)
  } else {
    0
  }
  bargaining <- if (object@supply_model == 5L) {
    as.numeric(draws$bargaining_power[[draw]])
  } else {
    0
  }
  slope <- if (is_ces) {
    1 + a_raw / object@price_sd
  } else {
    a_raw / object@price_sd
  }
  .bayes_params_raw(
    alpha = if (is_ces) NULL else slope,
    gamma = if (is_ces) slope else NULL,
    s0 = as.numeric(s0),
    bargaining_power = bargaining,
    cutoff_share = as.numeric(cutoff),
    cutoff_scale = object@metadata$cutoff_scale %||%
      attr(object@stan_data, "cutoff_scale", exact = TRUE) %||%
      if (identical(structure, "stackelberg")) 0.01 else 0.2,
    use_cutoff = use_cutoff,
    supply_model = object@supply_model,
    structure = structure,
    partition_prior = object@metadata$partition_prior %||%
      attr(object@stan_data, "partition_prior", exact = TRUE) %||% "cutoff",
    k_support = .stack_whole_or(object@metadata$k_support, NULL),
    k_prior = .stack_whole_or(object@metadata$k_prior, NULL),
    k_scope = object@metadata$k_scope %||%
      attr(object@stan_data, "k_scope", exact = TRUE) %||% "market"
  )
}

.antitrust_simulation_unit <- function(unit) {
  unit_id <- unit$info$unit_id
  scenario <- unit$scenario
  n <- unit$market$n_prod
  if (methods::is(scenario, "Counterfactual")) {
    if (!is.null(unit$mc_delta) || !is.null(unit$subset)) {
      stop("cannot combine a Counterfactual with legacy scenario argument(s): ",
           paste(c(if (!is.null(unit$mc_delta)) "mcDelta",
                   if (!is.null(unit$subset)) "subset"), collapse = ", "))
    }
    return(unit)
  }
  if (is.null(scenario)) {
    stop("No post-counterfactual ownership supplied for simulation unit '", unit_id, "'.")
  }
  if (is.matrix(scenario)) {
    if (!identical(dim(scenario), c(n, n))) {
      stop("An ownership matrix for '", unit_id, "' must be ", n, " by ", n, ".")
    }
  }
  if (is.null(unit$mc_delta)) unit$mc_delta <- rep(0, n)
  if (is.null(unit$subset)) unit$subset <- rep(TRUE, n)
  unit$subset <- as.logical(unit$subset)
  if (length(unit$mc_delta) != n || any(!is.finite(unit$mc_delta)) ||
      any(unit$mc_delta <= -1)) {
    stop("'mcDelta' must contain finite proportional changes greater than -1 ",
         "for every product in '", unit_id, "'.")
  }
  if (length(unit$subset) != n || anyNA(unit$subset) || !any(unit$subset)) {
    stop("'subset' must select at least one product in '", unit_id, "'.")
  }
  unit
}

.antitrust_simulation_draw <- function(object, draws, plan, policy, unit, draw_index,
                                       draw_pos, context) {
  params <- .simulation_params(object, draws, draw_index, unit$info)
  index <- if (methods::is(object, "BayesSpecifiedFit")) draw_index else 1L
  market <- unit$market
  baseline <- build_conduct_object(params, index, market,
                                   ownerPre = market$group, ownerPost = market$group)
  fit <- as_antitrust_fit(baseline)
  if (policy$latent) {
    context$stage <- "latent_pre_equilibrium"
    score <- .lq_reference_score(object, draws, draw_index, unit$info, plan, market, params)
    latent <- .lq_apply_to_fit(fit, score, plan, price_domain = policy$price_domain)
    fit <- latent$fit
  }
  context$stage <- "scenario_construction"
  args <- list(fit, unit$scenario)
  if (!methods::is(unit$scenario, "Counterfactual")) {
    args$mcDelta <- unit$mc_delta
    args$subset <- unit$subset
  }
  args <- c(args, policy$dots)
  if (policy$atomic_input_logit) args$price_domain <- policy$price_domain
  context$stage <- "post_equilibrium"
  result <- do.call(antitrust::simulate, args)
  if (policy$atomic_input_logit) .check_atomic_price_domain(result, policy$price_domain)
  if (policy$latent) attr(result, "bayes_latent_quality") <- latent$metadata
  result
}

.simulate_bayes_fit <- function(object, ownerPost = NULL, n_draws = NULL,
                                mcDelta = NULL, subset = NULL,
                                insideSize = NULL, priceOutside = NULL,
                                labels = NULL, market = NULL, year = NULL,
                                mc.cores = .default_mc_cores(),
                                role_mapping = c("mixture", "map", "threshold"),
                                fixed_k = NULL, role_offset = 0L,
                                leadersPost = NULL, corePost = NULL,
                                demand_anchoring = NULL,
                                draw_plan = NULL,
                                price_domain = NULL,
                                allow_experimental = FALSE, ..., .call) {
  .cmdstan_require_policy_inference(object, allow_experimental)
  price_domain <- .validate_simulation_price_domain(object, price_domain)
  if (!is.null(.native_ordered_structure(object))) {
    .require_real_rate_coordination(price_domain, object@supply_model)
  }
  demand_anchoring <- .resolve_demand_anchoring(object, demand_anchoring)
  if (identical(demand_anchoring, "latent_quality")) {
    if (identical(as.character(object@demand_model), "logit") &&
        identical(as.integer(object@supply_model), 4L) &&
        identical(.posterior_contract_structure(object), "fringe") &&
        identical(.posterior_contract_partition(object), "cutoff") &&
        (!methods::is(object, "BayesSpecifiedFit") ||
         isTRUE(object@params$use_cutoff))) {
      stop("Latent-quality smooth-cutoff Logit auctions have no implemented cost-based value-index reconstruction; explicit demand_anchoring = 'observed' retains the conditional calibration.",
           call. = FALSE)
    }
    if (!identical(as.character(object@market_side), "output") &&
        !identical(as.character(object@demand_model), "logit")) {
      stop("demand_anchoring = 'latent_quality' currently supports input Logit and output CES/Logit markets only.",
           call. = FALSE)
    }
  }
  mc.cores <- .validate_mc_cores(mc.cores)
  specified <- methods::is(object, "BayesSpecifiedFit")
  legacy_plan <- !is.null(draw_plan) &&
    (!is.list(draw_plan) || !is.list(draw_plan$fit_signature) ||
     is.null(draw_plan$fit_signature$fit_signature_version) ||
     as.integer(draw_plan$fit_signature$fit_signature_version) == 1L)
  draws <- if (specified) NULL else if (legacy_plan) {
    ## Version-1 plans hash the old unrestricted extract.  This is the one
    ## deliberate compatibility exception to the selective draw contract.
    .bayes_backend_extract(object@stanfit)
  } else .posterior_extract(
    object,
    if (!is.null(draw_plan) || identical(demand_anchoring, "latent_quality"))
      "policy_plan" else "simulation"
  )
  setup <- if (specified) {
    .specified_simulation_units(object, market, year)
  } else {
    .estimated_simulation_units(object, market, year)
  }
  n_total <- .posterior_draw_count(object, draws)
  plan <- draw_plan
  role_mapping_selected <- match.arg(role_mapping,
                                      c("mixture", "map", "threshold"))
  if (!is.null(plan)) {
    plan <- .lq_validate_plan(object, plan, n_draws = n_draws,
                              role_mapping = role_mapping,
                              fixed_k = fixed_k, role_offset = role_offset,
                              draws = draws)
    draw_indices <- as.integer(plan$draw_indices)
    n_draws <- length(draw_indices)
  } else if (identical(demand_anchoring, "latent_quality")) {
    plan <- .lq_make_policy_plan(
      object, draws, n_draws = n_draws,
      role_mapping = role_mapping_selected, fixed_k = fixed_k,
      role_offset = role_offset)
    draw_indices <- as.integer(plan$draw_indices)
    n_draws <- length(draw_indices)
  } else {
    if (is.null(n_draws)) n_draws <- min(200L, n_total)
    if (length(n_draws) != 1L || !is.finite(n_draws) || n_draws < 1 ||
        n_draws != as.integer(n_draws)) {
      stop("'n_draws' must be a positive integer.")
    }
    n_draws <- min(as.integer(n_draws), n_total)
    draw_indices <- if (n_total == 1L) {
      1L
    } else {
      sample.int(n_total, n_draws)
    }
  }

  native_structure <- .native_ordered_structure(object)
  native <- !is.null(native_structure)
  policy <- list(structure = native_structure, price_domain = price_domain,
                 latent = identical(demand_anchoring, "latent_quality"), dots = list(...))
  if (native) {
    policy$roles <- .native_simulation_roles(
      object, native_structure, draws, setup, draw_indices, plan, role_mapping_selected,
      fixed_k, role_offset, leadersPost, corePost, policy$dots)
    simulate_draw <- .native_simulation_draw
  } else {
    policy$atomic_input_logit <- identical(as.character(object@market_side), "input") &&
      identical(as.character(object@demand_model), "logit") &&
      as.integer(object@supply_model) %in% 1:5
    simulate_draw <- .antitrust_simulation_draw
  }
  units <- lapply(setup$info, function(info) {
    unit <- .simulation_unit(object, setup, info, native, ownerPost, mcDelta,
                             subset, insideSize, priceOutside, labels, leadersPost, corePost)
    raw <- .run_simulation_draws(draw_indices, mc.cores, function(index, pos, context) {
      simulate_draw(object, draws, plan, policy, unit, index, pos, context)
    })
    .assemble_unit(raw, unit$market, draw_indices)
  })
  names(units) <- setup$units$unit_id
  .assemble_simulation(object, units, draw_indices, n_total, policy,
                       demand_anchoring, plan, .call)
}

#' @rdname simulate-BayesFit
#' @exportMethod simulate
setMethod(
  "simulate", "BayesFit",
  function(object, ownerPost = NULL, n_draws = NULL, mcDelta = NULL, subset = NULL,
           insideSize = NULL, priceOutside = NULL, labels = NULL,
           market = NULL, year = NULL,
           mc.cores = .default_mc_cores(),
           role_mapping = c("mixture", "map", "threshold"), fixed_k = NULL,
           role_offset = 0L, leadersPost = NULL, corePost = NULL,
           demand_anchoring = NULL,
           draw_plan = NULL, price_domain = NULL,
           allow_experimental = FALSE, ...) {
    native_structure <- .native_ordered_structure(object)
    if (missing(ownerPost) && is.null(native_structure)) {
      stop("'ownerPost' must be supplied for simulate().")
    }
    .simulate_bayes_fit(
      object = object, ownerPost = ownerPost, n_draws = n_draws,
      mcDelta = mcDelta, subset = subset, insideSize = insideSize,
      priceOutside = priceOutside, labels = labels, market = market,
      year = year, mc.cores = mc.cores, role_mapping = role_mapping,
      fixed_k = fixed_k, role_offset = role_offset, leadersPost = leadersPost,
      corePost = corePost, demand_anchoring = demand_anchoring,
      draw_plan = draw_plan, price_domain = price_domain,
      allow_experimental = allow_experimental,
      ..., .call = match.call()
    )
  }
)

#' @rdname simulate-BayesFit
#' @export
bayes_sim <- function(fit, ownerPost = NULL, n_draws = NULL, mcDelta = NULL,
                      subset = NULL, insideSize = NULL,
                      priceOutside = NULL, labels = NULL,
                      market = NULL, year = NULL,
                      mc.cores = .default_mc_cores(),
                      role_mapping = c("mixture", "map", "threshold"),
                      fixed_k = NULL, role_offset = 0L, leadersPost = NULL,
                      corePost = NULL,
                      demand_anchoring = NULL,
                      draw_plan = NULL, price_domain = NULL,
                      allow_experimental = FALSE, ...) {
  native_structure <- .native_ordered_structure(fit)
  if (missing(ownerPost) && is.null(native_structure)) {
    stop("'ownerPost' must be supplied for bayes_sim().")
  }
  result <- simulate(
    fit, ownerPost = ownerPost, n_draws = n_draws,
    mcDelta = mcDelta, subset = subset, insideSize = insideSize,
    priceOutside = priceOutside, labels = labels,
    market = market, year = year, mc.cores = mc.cores,
    role_mapping = role_mapping, fixed_k = fixed_k,
    role_offset = role_offset, leadersPost = leadersPost,
    corePost = corePost, demand_anchoring = demand_anchoring,
    draw_plan = draw_plan, price_domain = price_domain,
    allow_experimental = allow_experimental, ...
  )
  result@call <- match.call()
  result
}
