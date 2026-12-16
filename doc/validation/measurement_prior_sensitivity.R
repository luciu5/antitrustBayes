# Reweight the sealed demand-shock fits and their fixed merger policies.
# The supplied output directory must be new. No sampling or policy solves.
source("doc/validation/merger_recovery.R")

measurement_weights <- function(sd, median, base, spread) {
  stopifnot(all(is.finite(sd)), all(sd > 0), median > 0, base > 0, spread > 0)
  # The Stan coordinate is log(sigma_measurement). Every other prior and
  # likelihood term, including the conditional latent recovery law, cancels.
  log_ratio <- dnorm(log(sd), log(median), spread, log = TRUE) -
    dnorm(log(sd), log(base), spread, log = TRUE)
  w <- exp(log_ratio - max(log_ratio))
  w / sum(w)
}

measurement_inputs <- function(case, inputs, cfg) {
  id <- paste0(case, "__demand_shock")
  path <- function(name) file.path(cfg$archive, id, name)
  seal <- inputs$seals[inputs$seals$id == id, ]
  stopifnot(nrow(seal) == 1L, rmi_hash(path("fit.rds"), TRUE) == seal$fit_sha256,
            rmi_hash(path("seal.rds"), TRUE) == seal$fit_seal_sha256,
            rmi_hash(path("policy_all_rows.csv"), TRUE) == seal$policy_rows_sha256)
  fit <- readRDS(path("fit.rds"))
  saved <- readRDS(path("seal.rds"))
  plan <- readRDS(path("policy_plan.rds"))
  contract <- rmi_internal(".bayes_evidence_contract")(fit)
  stopifnot(contract$model_spec_version == 15L, contract$saved_hash == saved$source_sha256,
            fit@metadata$share_residual_model == "demand_shock", fit@supply_model == 1L,
            fit@stan_data$prior_sigma_measurement == .10,
            fit@stan_data$prior_log_sigma_measurement_sd == .5,
            rmi_hash(fit@stan_data) == seal$actual_stan_data_sha256,
            rmi_hash(fit@metadata$resolved_priors) == inputs$manifest$resolved_call_prior_hashes[[id]])
  rmi_internal(".lq_validate_plan")(fit, plan)
  draws <- as.data.frame(fit@stanfit$draws(
    c("sigma_measurement", "sigma_demand_shock", "sigma_share"), format = "draws_df"))
  indices <- plan$draw_indices
  rows <- read.csv(path("policy_all_rows.csv"))
  expected <- names(inputs$fixtures[[case]]$generating_models)
  stopifnot(nrow(draws) == 2000L, identical(draws$.draw, seq_len(nrow(draws))),
            max(abs(draws$sigma_measurement^2 + draws$sigma_demand_shock^2 -
                      draws$sigma_share^2)) < 1e-10,
            length(indices) == 100L, !anyDuplicated(indices),
            all(draws$sigma_measurement[indices] == as.numeric(plan$measurement_sd_draws)),
            setequal(draws$.chain[indices], 1:4), setequal(rows$unit, expected),
            all(rows$status == "valid"), all(is.finite(as.matrix(rows[cfg$metrics]))),
            all(rows$posterior_row == indices[rows$draw_position]),
            all(table(rows$unit, factor(rows$draw_position, levels = seq_along(indices))) == 1))
  list(draws = draws, indices = indices, rows = rows,
       plan_hash = rmi_hash(path("policy_plan.rds"), TRUE))
}

measurement_case <- function(case, x, medians, cfg, reference) {
  sd <- x$draws$sigma_measurement
  fraction <- (sd / x$draws$sigma_share)^2
  chain <- x$draws$.chain[x$indices]
  weights <- lapply(medians, function(m) measurement_weights(sd, m, .10, .5))
  policy <- lapply(weights, function(w) w[x$indices] / sum(w[x$indices]))
  diagnostics <- do.call(rbind, lapply(seq_along(medians), function(i) {
    w <- weights[[i]]
    v <- policy[[i]]
    data.frame(case, prior_median = medians[i], mean_measurement_sd = sum(w * sd),
               mean_variance_fraction = sum(w * fraction),
               fit_weight_ess = 1 / sum(w^2), fit_max_weight = max(w),
               policy_weight_ess = 1 / sum(v^2), policy_max_weight = max(v),
               limited_overlap = 1 / sum(w^2) < 400 || 1 / sum(v^2) < 40 || max(v) > .10)
  }))
  metrics <- lapply(cfg$metrics, function(metric) {
    ref <- reference[reference$case == case & reference$metric == metric &
                       reference$residual == "demand_shock", ]
    stopifnot(setequal(ref$unit, x$rows$unit), !anyDuplicated(ref$unit), all(ref$valid == 100))
    # Columns are units, rows are shared posterior draws. Weight each draw
    # once, even in a panel. Express effects in percentage points.
    effects <- vapply(ref$unit, function(unit) {
      r <- x$rows[x$rows$unit == unit, ]
      100 * r[[metric]][order(r$draw_position)]
    }, numeric(length(chain)))
    stopifnot(max(abs(colMeans(effects) - ref$mean_pp)) < 1e-8)
    mae <- function(mu) mean(abs(mu - ref$truth_pp))
    do.call(rbind, lapply(seq_along(medians), function(i) {
      v <- policy[[i]]
      mu <- drop(crossprod(v, effects))
      # Drop each chain from both arms, preserving the original pairing.
      shift <- vapply(1:4, function(k) {
        keep <- chain != k
        y <- effects[keep, , drop = FALSE]
        mae(drop(crossprod(v[keep] / sum(v[keep]), y))) - mae(colMeans(y))
      }, numeric(1))
      data.frame(case, metric, prior_median = medians[i],
                 limited_overlap = diagnostics$limited_overlap[i],
                 mean_effect_pct = mean(mu), mae_pp = mae(mu),
                 change_mae_pp = mae(mu) - mae(colMeans(effects)),
                 max_abs_unit_shift_pp = max(abs(mu - colMeans(effects))),
                 omit_chain_change_min_pp = min(shift), omit_chain_change_max_pp = max(shift))
    }))
  })
  list(diagnostics = diagnostics, results = do.call(rbind, metrics))
}

measurement_run <- function(output) {
  if (file.exists(output) || !dir.create(output, recursive = TRUE))
    stop("Supply a new output directory.")
  cfg <- recovery_config
  medians <- c(.05, .075, .10, .15, .20)
  inputs <- recovery_inputs(cfg)
  reference <- read.csv("doc/validation/merger_recovery_units.csv")
  cases <- names(inputs$fixtures)
  states <- setNames(lapply(cases, measurement_inputs, inputs = inputs, cfg = cfg), cases)
  results <- lapply(cases, function(case) {
    measurement_case(case, states[[case]], medians, cfg, reference)
  })
  diagnostics <- do.call(rbind, lapply(results, `[[`, "diagnostics"))
  effects <- do.call(rbind, lapply(results, `[[`, "results"))
  base <- effects[effects$prior_median == .10, ]
  original <- read.csv("doc/validation/merger_recovery_comparison.csv")
  check <- merge(base, original[c("case", "metric", "demand_shock_mae_pp")], by = c("case", "metric"), all = TRUE)
  stopifnot(nrow(check) == 12L, max(abs(check$mae_pp - check$demand_shock_mae_pp)) < 1e-8,
            max(abs(check$change_mae_pp)) < 1e-10, nrow(effects) == 60L,
            nrow(diagnostics) == 15L, all(is.finite(effects$mae_pp)))
  write.csv(diagnostics, file.path(output, "weights.csv"), row.names = FALSE)
  write.csv(effects, file.path(output, "effects.csv"), row.names = FALSE)
  files <- file.path("doc/validation", c("measurement_prior_sensitivity.R", "merger_recovery.R",
    "merger_recovery_units.csv", "merger_recovery_comparison.csv"))
  saveRDS(list(medians = medians, log_sd = .5, session = sessionInfo(),
               source = vapply(files, rmi_hash, character(1), file = TRUE),
               plans = vapply(states, `[[`, character(1), "plan_hash"),
               fit_seals = inputs$seals, manifest = cfg$manifest),
          file.path(output, "manifest.rds"))
  print(diagnostics, digits = 4)
  invisible(effects)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Supply one output directory.")
  pkgload::load_all(".", compile = FALSE, quiet = TRUE)
  measurement_run(args[[1L]])
}
