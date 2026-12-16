#' Inspect sampler diagnostics without accessing backend slots
#'
#' @param fit An estimated BayesLogit fit from bayes_est().
#' @param variables Optional vector of posterior variable names. NULL selects all.
#' @return A list with posterior summaries (including R-hat and effective
#' sample sizes where available), per-chain diagnostics, backend, sampling
#' information and reasons for unavailable diagnostics. Missing transition
#' diagnostics do not imply zero divergences. Supplied draws have no sampler.
#' @export
posterior_diagnostics <- function(fit, variables = NULL) {
  if (!is(fit, "BayesLogit") || is.null(fit@stanfit))
    stop("Use an estimated fit with a retained sampler. Supplied draws have no sampler.")
  if (!is.null(variables) && (!is.character(variables) || !length(variables) ||
                              anyNA(variables) || any(!nzchar(variables))))
    stop("Supply nonempty posterior variable names.")
  .bayes_backend_diagnostic_summary(fit@stanfit, variables = variables)
}

#' Inspect simulated prices, retained draws and equilibrium checks
#'
#' @param object A BayesSim returned by simulate().
#' @param weights Optional nonnegative weights in requested draw order, common
#' to all market units. Defaults to equal weights. These are not model weights.
#' @return simulation_diagnostics() returns a list with a summary by market
#' unit and a draws table with the original posterior index, status, failure
#' stage, category and reason. Retained mass is the share of requested weight
#' with a stored result, before any further checks or estimand-specific exclusions.
#' For bayes_avg(), the pooled sample has already excluded unsuccessful draws.
#' Inspect sources for the original model weights and the fraction of source
#' draws eligible in every common market. source_retained_mass sums these
#' fractions weighted by the original model probabilities, independently of
#' resampling counts and the optional weights above. source_attrition contains
#' the underlying counts and failure messages.
#' calcPrices() returns one draw-by-product matrix per unit, preserving missing
#' rows. checkEquilibrium() returns the structural checks with unit, row and
#' posterior index. Missing results get a simulation error row. The checks
#' use stored results, never refit models and do not change posterior weights.
#' @details For a multi-step policy, prices refer to the final model's
#' baseline and outcome. Equilibrium checks retain all stages. Only
#' \code{pass} means that a check passed. A stored solution can fail a
#' check or have an undefined price index. Inspect \code{category} for
#' price-domain violations. A permitted negative input rate is not a failure.
#' @examples
#' m <- bayes_market(prices = c(1.1, 1.2, 1.3), quantities = c(40, 30, 20),
#'   margins = c(.50, .40, .30), group = letters[1:3], outside_price = 1,
#'   market_side = "output", insideSize = 90)
#' f <- bayes_specify(bayes_params(alpha = c(6, 7), s0 = .2, supply_model = 1L), m)
#' s <- simulate(f, c("a", "a", "c"), mc.cores = 1L)
#' simulation_diagnostics(s)$summary
#' calcPrices(s, FALSE)[[1]]
#' table(checkEquilibrium(s)$status)
#' @export
simulation_diagnostics <- function(object, weights = NULL) {
  if (!is(object, "BayesSim")) stop("Expected a BayesSim object.")
  n <- object@n_draws
  if (is.null(weights)) weights <- rep(1, n)
  if (!is.numeric(weights) || !is.null(dim(weights)) || length(weights) != n ||
      any(!is.finite(weights)) || any(weights < 0) || !any(weights > 0))
    stop("Use one finite nonnegative weight per requested draw with positive total.")
  weights <- weights / max(weights)
  weights <- weights / sum(weights)
  selection <- object@metadata$source_selection
  ids <- selection$draw_id %||% object@metadata$draw_indices %||% rep(NA_integer_, n)
  model <- selection$model_index %||% rep(NA_integer_, n)
  sources <- object@metadata$source_attrition
  source_summary <- NULL
  if (length(sources)) {
    source_summary <- do.call(rbind, lapply(seq_along(sources), function(i) {
      x <- sources[[i]]
      data.frame(model_index = i, model = names(sources)[i] %||% NA_character_,
        probability = unname(x$weight), requested = x$requested,
        common_eligible = x$common_eligible, eligible_fraction = x$common_eligible / x$requested)
    }))
  }
  draws <- lapply(seq_along(object@sims), function(i) {
    details <- object@metadata$failure_details[[i]]
    reason <- if (length(object@failures) >= i) object@failures[[i]] else rep(NA_character_, n)
    field <- function(key) vapply(seq_len(n), function(j)
      details[[j]][[key]] %||% NA_character_, character(1))
    data.frame(unit = object@market_ids[i], row = seq_len(n), draw = ids, model_index = model,
      weight = weights, success = !vapply(object@sims[[i]], is.null, logical(1)),
      stage = field("stage"), category = field("category"),
      reason = reason, row.names = NULL)
  })
  totals <- lapply(draws, function(x) data.frame(unit = x$unit[1], requested = n,
    successful = sum(x$success), failed = sum(!x$success),
    retained_mass = sum(x$weight[x$success]),
    conditioning = if (length(sources)) "eligible_within_models" else
      if (all(x$success)) "all_requested_draws" else "successful_draws_only"))
  list(summary = do.call(rbind, unname(totals)), draws = do.call(rbind, unname(draws)),
       sources = source_summary, source_attrition = sources,
       source_retained_mass = if (length(sources))
         sum(source_summary$probability * source_summary$eligible_fraction) else NULL)
}

#' @rdname simulation_diagnostics
#' @param preMerger TRUE for baseline prices, FALSE for final prices.
#' @exportMethod calcPrices
setMethod("calcPrices", "BayesSim", function(object, preMerger = TRUE) {
  if (!is.logical(preMerger) || length(preMerger) != 1L || is.na(preMerger))
    stop("preMerger must be TRUE or FALSE.")
  if (preMerger) object@price_pre else object@price_post
})

#' @rdname simulation_diagnostics
#' @param level Select basic or full checks as in antitrust::checkEquilibrium().
#' @param tolerance Positive tolerance for the structural checks.
#' @importFrom antitrust checkEquilibrium
#' @exportMethod checkEquilibrium
setMethod("checkEquilibrium", "BayesSim",
  function(object, level = c("basic", "full"), tolerance = 1e-6) {
    level <- match.arg(level)
    if (!is.numeric(tolerance) || length(tolerance) != 1L ||
        !is.finite(tolerance) || tolerance <= 0) stop("Invalid tolerance")
    d <- simulation_diagnostics(object)$draws
    problem <- function(stage, check, message) data.frame(stage, check,
      product = NA_character_, value = NA_real_, tolerance, status = "error", message)
    units <- lapply(seq_along(object@sims), function(i) {
      rows <- lapply(seq_len(object@n_draws), function(j) {
        id <- d[(i - 1L) * object@n_draws + j, , drop = FALSE]
        result <- object@sims[[i]][[j]]
        checks <- if (is.null(result)) {
          problem(id$stage, "simulation", id$reason)
        } else tryCatch(
          antitrust::checkEquilibrium(result, level = level, tolerance = tolerance),
          error = function(e) problem("evaluation", "evaluation", conditionMessage(e)))
        data.frame(unit = id$unit, row = j, draw = id$draw, model_index = id$model_index,
                   category = id$category, checks, row.names = NULL)
      })
      do.call(rbind, rows)
    })
    do.call(rbind, units)
  })
