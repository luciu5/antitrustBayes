## Translate the one-step antitrust counterfactual contract into the native
## coordination Stackelberg simulator.  The native API works with firm IDs,
## product-level proportional cost changes, and an active-product mask.
.stack_native_subset <- function(value, labels, n) {
  if (is.null(value)) return(rep(TRUE, n))
  if (is.logical(value)) {
    if (length(value) != n || anyNA(value)) {
      stop("'exit' must be a logical vector matching the product count.",
           call. = FALSE)
    }
    return(as.logical(value))
  }
  if (is.character(value)) {
    if (anyNA(value) || any(!value %in% labels)) {
      stop("Character 'exit' values must match product labels.", call. = FALSE)
    }
    value <- match(value, labels)
  }
  if (!is.numeric(value) || anyNA(value) || any(value != as.integer(value)) ||
      any(value < 1L) || any(value > n)) {
    stop("'exit' must contain valid product indices or labels.", call. = FALSE)
  }
  out <- rep(TRUE, n)
  out[as.integer(value)] <- FALSE
  out
}

.stack_native_cost_delta <- function(value, labels, n) {
  if (is.null(value)) return(rep(0, n))
  if (!is.numeric(value) || anyNA(value) || any(!is.finite(value))) {
    stop("Stackelberg costs must be finite numeric proportional changes.",
         call. = FALSE)
  }
  if (!is.null(names(value))) {
    if (any(!nzchar(names(value))) || anyDuplicated(names(value)) ||
        any(!names(value) %in% labels)) {
      stop("Named Stackelberg costs must use unique product labels.",
           call. = FALSE)
    }
    out <- stats::setNames(rep(0, n), labels)
    out[names(value)] <- as.numeric(value)
    return(unname(out))
  }
  if (length(value) != n) {
    stop("Un-named Stackelberg costs must match the product count.",
         call. = FALSE)
  }
  as.numeric(value)
}

.stack_native_leaders <- function(value, owner_post, labels, default, active = NULL) {
  n <- length(owner_post)
  if (is.null(value)) return(unique(as.character(default)))
  if (is.logical(value)) {
    if (!is.null(names(value))) {
      if (any(!names(value) %in% labels) || anyDuplicated(names(value))) {
        stop("Named post-leader indicators must use product labels.", call. = FALSE)
      }
      mark <- rep(FALSE, n); names(mark) <- labels
      mark[names(value)] <- value
      value <- mark
    }
    if (length(value) != n || anyNA(value)) {
      stop("Logical post-leader indicators must match the product count.",
           call. = FALSE)
    }
    return(unique(owner_post[which(value)]))
  }
  if (is.numeric(value)) {
    if (anyNA(value) || any(value != as.integer(value)) ||
        any(value < 1L) || any(value > n)) {
      stop("Numeric post-leader roles must be valid product indices.",
           call. = FALSE)
    }
    return(unique(owner_post[as.integer(value)]))
  }
  value <- as.character(value)
  if (!length(value) || anyNA(value) || any(!nzchar(value))) {
    stop("Post-leader roles must identify at least one firm.", call. = FALSE)
  }
  if (all(value %in% unique(owner_post))) return(unique(value))
  if (all(value %in% labels)) return(unique(owner_post[match(value, labels)]))
  stop("Post-leader roles must be firm IDs or product labels.", call. = FALSE)
}

.stack_native_scenario <- function(native, scenario = NULL, mc_delta = NULL, subset = NULL,
                                   leaders_post = NULL) {
  pre_owner <- as.character(native@firmOwnerPre)
  labels <- as.character(native@labels)
  n <- length(pre_owner)
  if (length(labels) != n || anyNA(labels) || any(!nzchar(labels)) ||
      anyDuplicated(labels)) {
    stop("Native Stackelberg counterfactuals require unique product labels.",
         call. = FALSE)
  }
  if (methods::is(scenario, "Counterfactual")) {
    if (length(scenario@steps) != 1L) {
      stop("Multi-step Bayesian Stackelberg simulation requires a coordination build with counterfactual path support.",
           call. = FALSE)
    }
    changes <- scenario@steps[[1L]]@changes
    supported <- c("ownership", "costs", "exit", "leader")
    unsupported <- setdiff(names(changes), supported)
    if (length(unsupported)) {
      stop("Native Stackelberg simulation does not support counterfactual field(s): ",
           paste(unsupported, collapse = ", "), call. = FALSE)
    }
    if (!is.null(mc_delta) || !is.null(subset) || !is.null(leaders_post)) {
      stop("A Counterfactual cannot be combined with legacy scenario arguments.",
           call. = FALSE)
    }
    owner_value <- changes$ownership
    cost_value <- changes$costs
    exit_value <- changes$exit
    leader_value <- changes$leader
  } else {
    owner_value <- scenario
    cost_value <- mc_delta
    exit_value <- NULL
    leader_value <- leaders_post
  }
  owner_changed <- !is.null(owner_value)
  owner <- .simulation_owners(owner_value, pre_owner, labels)
  active <- if (is.null(exit_value)) {
    if (is.null(subset)) rep(TRUE, n) else .stack_native_subset(subset, labels, n)
  } else .stack_native_subset(exit_value, labels, n)
  costs <- .stack_native_cost_delta(cost_value, labels, n)
  if (is.null(leader_value)) {
    if (owner_changed && !identical(owner, pre_owner)) {
      pre_leaders <- as.character(native@leadersPre)
      ## A merged post-merger owner leads whenever it contains a pre-merger
      ## leader product.  This preserves all constituent leader roles.
      leaders <- unique(owner[pre_owner %in% pre_leaders & active])
    } else {
      leaders <- as.character(native@leadersPre)
    }
  } else {
    leaders <- .stack_native_leaders(leader_value, owner, labels,
                                     native@leadersPre, active)
  }
  if (any(!leaders %in% unique(owner[active]))) {
    stop("Post-leader roles must identify active post-counterfactual firms.",
         call. = FALSE)
  }
  if (!any(active)) stop("The counterfactual must retain at least one product.", call. = FALSE)
  list(ownerPost = owner, leadersPost = leaders, mcDelta = costs, subset = active)
}

.core_native_roles <- function(value, owner_post, labels) {
  n <- length(owner_post)
  if (is.logical(value)) {
    if (!is.null(names(value))) {
      if (any(!names(value) %in% labels) || anyDuplicated(names(value))) {
        stop("Named post-core indicators must use product labels.", call. = FALSE)
      }
      mark <- rep(FALSE, n); names(mark) <- labels
      mark[names(value)] <- value
      value <- mark
    }
    if (length(value) != n || anyNA(value)) {
      stop("Logical post-core indicators must match the product count.",
           call. = FALSE)
    }
    return(unique(owner_post[which(value)]))
  }
  if (is.numeric(value)) {
    if (!length(value)) return(character())
    if (anyNA(value) || any(value != as.integer(value)) ||
        any(value < 1L) || any(value > n)) {
      stop("Numeric post-core roles must be valid product indices.",
           call. = FALSE)
    }
    return(unique(owner_post[as.integer(value)]))
  }
  value <- as.character(value)
  if (!length(value)) return(character())
  if (anyNA(value) || any(!nzchar(value))) {
    stop("Post-core roles must contain non-missing firm IDs.", call. = FALSE)
  }
  if (all(value %in% unique(owner_post))) return(unique(value))
  if (all(value %in% labels)) return(unique(owner_post[match(value, labels)]))
  stop("Post-core roles must be firm IDs or product labels.", call. = FALSE)
}

.core_native_scenario <- function(native, scenario = NULL, mc_delta = NULL,
                                  subset = NULL, core_post = NULL) {
  pre_owner <- as.character(native@firmOwnerPre)
  labels <- as.character(native@labels)
  n <- length(pre_owner)
  if (length(labels) != n || anyNA(labels) || any(!nzchar(labels)) ||
      anyDuplicated(labels)) {
    stop("Native core-fringe counterfactuals require unique product labels.",
         call. = FALSE)
  }
  if (methods::is(scenario, "Counterfactual")) {
    if (length(scenario@steps) != 1L) {
      stop("Multi-step Bayesian core-fringe simulation requires a coordination build with counterfactual path support.",
           call. = FALSE)
    }
    changes <- scenario@steps[[1L]]@changes
    supported <- c("ownership", "costs", "exit", "core")
    unsupported <- setdiff(names(changes), supported)
    if (length(unsupported)) {
      stop("Native core-fringe simulation does not support counterfactual field(s): ",
           paste(unsupported, collapse = ", "), call. = FALSE)
    }
    if (!is.null(mc_delta) || !is.null(subset) || !is.null(core_post)) {
      stop("A Counterfactual cannot be combined with legacy scenario arguments.",
           call. = FALSE)
    }
    owner_value <- changes$ownership
    cost_value <- changes$costs
    exit_value <- changes$exit
    core_value <- changes$core
  } else {
    owner_value <- scenario
    cost_value <- mc_delta
    exit_value <- NULL
    core_value <- core_post
  }
  owner_changed <- !is.null(owner_value)
  owner <- .simulation_owners(owner_value, pre_owner, labels)
  active <- if (is.null(exit_value)) {
    if (is.null(subset)) rep(TRUE, n) else .stack_native_subset(subset, labels, n)
  } else .stack_native_subset(exit_value, labels, n)
  if (!any(active)) stop("The counterfactual must retain at least one product.",
                         call. = FALSE)
  costs <- .stack_native_cost_delta(cost_value, labels, n)
  if (is.null(core_value)) {
    if (owner_changed && !identical(owner, pre_owner)) {
      core <- unique(owner[pre_owner %in% as.character(native@corePre) & active])
    } else {
      core <- as.character(native@corePre)
    }
  } else {
    core <- .core_native_roles(core_value, owner, labels)
  }
  if (any(!core %in% unique(owner[active]))) {
    stop("Post-core roles must identify active post-counterfactual firms.",
         call. = FALSE)
  }
  list(ownerPost = owner, corePost = core, mcDelta = costs, subset = active)
}

.native_role_has_path_method <- function(native) {
  method <- methods::selectMethod("simulate", class(native)[[1L]], optional = TRUE,
                                  fdef = antitrust::simulate)
  !is.null(method) && as.character(method@defined)[[1L]] != "ANY"
}

.simulate_native_role_scenario <- function(native, scenario, mc_delta, subset,
                                           leaders_post, core_post, structure, context) {
  context$stage <- "scenario_construction"
  if (methods::is(scenario, "Counterfactual") && length(scenario@steps) > 1L &&
      .native_role_has_path_method(native)) {
    if (!is.null(mc_delta) || !is.null(subset) || !is.null(leaders_post) || !is.null(core_post)) {
      stop("A Counterfactual cannot be combined with legacy scenario arguments.",
           call. = FALSE)
    }
    context$stage <- "post_equilibrium"
    return(antitrust::simulate(native, scenario))
  }
  if (identical(structure, "stackelberg")) {
    arguments <- .stack_native_scenario(native, scenario, mc_delta, subset, leaders_post)
    solve <- coordination::stackelberg_simulate
  } else {
    arguments <- .core_native_scenario(native, scenario, mc_delta, subset, core_post)
    solve <- coordination::core_fringe_simulate
  }
  context$stage <- "post_equilibrium"
  do.call(solve, c(list(native), arguments))
}

.native_ordered_structure <- function(object) {
  structure_name <- .stack_bridge_or(object@metadata$structure, "simultaneous")
  partition_prior <- .stack_bridge_or(object@metadata$partition_prior, "cutoff")
  if (identical(structure_name, "stackelberg")) return("stackelberg")
  if (identical(structure_name, "fringe") &&
      identical(partition_prior, "ordered_k")) return("fringe")
  NULL
}

.stack_fixed_k_value <- function(fixed_k, unit, n_rows) {
  if (is.null(fixed_k)) return(NULL)
  if (length(fixed_k) == 1L) return(fixed_k)
  if (!is.null(names(fixed_k))) {
    keys <- c(unit$unit_id, unit$market_id)
    hit <- keys[keys %in% names(fixed_k)]
    if (length(hit)) return(fixed_k[[hit[[1L]]]])
  }
  stop("'fixed_k' must be scalar or named by simulation market/unit.", call. = FALSE)
}

.stack_k_cache <- function(object, draws, setup, draw_indices,
                           role_mapping, fixed_k, role_offset) {
  info <- setup$info
  structure_name <- .native_ordered_structure(object)
  if (is.null(structure_name)) return(NULL)
  cache <- vector("list", length(draw_indices)); names(cache) <- as.character(draw_indices)
  for (di in seq_along(draw_indices)) {
    draw <- draw_indices[[di]]
    by_market <- split(seq_along(info), vapply(info, `[[`, character(1), "market_id"))
    one_draw <- integer(length(info)); names(one_draw) <- vapply(info, `[[`, character(1), "unit_id")
    for (market_units in by_market) {
      pscope <- .stack_bridge_or(object@metadata$partition_prior, "cutoff")
      kscope <- .stack_bridge_or(object@metadata$k_scope, "market")
      shared <- identical(pscope, "ordered_k") && identical(kscope, "market")
      groups <- if (shared) list(market_units) else lapply(market_units, identity)
      for (which_units in groups) {
        rep_unit <- info[[which_units[[1L]]]]
        bridge_unit <- list(
          data = setup$data[rep_unit$idx, , drop = FALSE],
          idx = rep_unit$idx, market = rep_unit$market_id,
          year = rep_unit$year_id, market_index = rep_unit$market_index,
          market_year_index = rep_unit$market_year_index
        )
        params <- if (methods::is(object, "BayesSpecifiedFit")) {
          .stack_bridge_params(object, bridge_unit, draw)
        } else .estimated_draw_params(object, draws, draw, rep_unit)
        sizes <- .stack_bridge_ranked_sizes(
          object, bridge_unit, bridge_unit$data, object@demand_model
        )
        comp <- .stack_bridge_component_prob(object, bridge_unit, params, sizes, draw,
                                             draws = draws)
        fk <- .stack_fixed_k_value(fixed_k, rep_unit, nrow(setup$data))
        ## The flattened component support is authoritative.  For a
        ## shared-market ordered-k unit it already reflects the minimum firm
        ## count across every market-year, including years omitted by the
        ## simulation selector.
        min_k <- min(comp$k)
        max_k <- max(comp$k)
        if (!is.null(fk) && (length(fk) != 1L || !is.finite(fk) ||
                             fk != as.integer(fk) ||
                             !as.integer(fk) %in% comp$k)) {
          stop("'fixed_k' must lie in the shared market support {",
               paste(comp$k, collapse = ", "), "}",
               " for simulation unit '", rep_unit$unit_id, "'.")
        }
        selected <- .stack_bridge_select_k(comp, params, sizes, role_mapping,
                                            fk, role_offset, support_min = min_k,
                                            support_max = max_k)
        if (selected > max_k) {
          stop("Selected role count ", selected,
               " exceeds the shared market support ", min_k, ":", max_k,
               " for simulation unit '", rep_unit$unit_id, "'.")
        }
        one_draw[which_units] <- selected
      }
    }
    cache[[di]] <- one_draw
  }
  cache
}

.native_simulation_roles <- function(object, structure_name, draws, setup, draw_indices,
                                     draw_plan, role_mapping, fixed_k, role_offset,
                                     leadersPost, corePost, dots) {
  if (length(dots)) {
    stop("Unsupported native hard-role simulation argument(s): ",
         paste(names(dots), collapse = ", "), call. = FALSE)
  }
  if (identical(structure_name, "fringe") && role_mapping == "threshold") {
    stop("role_mapping = 'threshold' is unavailable for exact ordered-k fringe.",
         call. = FALSE)
  }
  if (identical(structure_name, "fringe") && !is.null(leadersPost)) {
    stop("'leadersPost' is only available for Stackelberg simulation.",
         call. = FALSE)
  }
  if (identical(structure_name, "stackelberg") && !is.null(corePost)) {
    stop("'corePost' is only available for exact core-fringe simulation.",
         call. = FALSE)
  }
  if (length(role_offset) != 1L || !is.finite(role_offset) ||
      role_offset != as.integer(role_offset)) {
    stop("'role_offset' must be an integer scalar.", call. = FALSE)
  }
  cache <- if (!is.null(draw_plan)) draw_plan$k_cache else {
    .stack_k_cache(object, draws, setup, draw_indices, role_mapping,
                   fixed_k, role_offset)
  }
  if (is.null(cache)) {
    stop("The native role draw plan did not contain exact-k realizations.",
         call. = FALSE)
  }
  list(k_cache = cache, role_mapping = role_mapping,
       role_offset = as.integer(role_offset))
}

.native_simulation_draw <- function(object, draws, plan, policy, unit, draw_index,
                                    draw_pos, context) {
  structure_name <- policy$structure
  market <- unit$market
  k <- .lq_plan_k_for_unit(policy$roles, draw_pos, unit$info)
  constructor <- if (structure_name == "stackelberg") {
    .stack_bridge_model_draw
  } else .core_fringe_bridge_model_draw
  native <- constructor(
    object, unit = unit$bridge, draw = draw_index,
    fixed_k = k, role_mapping = "map", role_offset = 0L,
    insideSize = market$insideSize, priceOutside = market$outside_price,
    labels = market$labels, draws = draws, dots = list(),
    price_domain = policy$price_domain
  )
  if (policy$latent) {
    context$stage <- "latent_pre_equilibrium"
    params <- .simulation_params(object, draws, draw_index, unit$info)
    score <- .lq_reference_score(
      object, draws, draw_index, unit$bridge, plan, market, params)
    latent <- .lq_apply_to_native(native, score, plan)
    native <- latent$native
  }
  result <- .simulate_native_role_scenario(
    native, unit$scenario, unit$mc_delta, unit$subset, unit$leaders,
    unit$core, structure_name, context)
  if (policy$latent) {
    attr(result, "bayes_latent_quality") <- c(latent$metadata, list(k = as.integer(k)))
  }
  result
}
