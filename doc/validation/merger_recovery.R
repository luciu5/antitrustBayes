# Sampling-free replay of the sealed November 9 residual-model experiment.
# Run from the repository root. Only a new, empty output directory is written.
source("doc/validation/residual_model_integration.R")
source("doc/validation/residual_model_integration_report.R")

recovery_config <- list(
  archive = ".scratch/residual_model_integration_20261109",
  manifest = "b08e7b302b31883bc6107deff978723ce13637d5a49323fdf8e09244c020d798",
  labels = paste0("p", 1:6), owners = c("a", "a", "b", "b", "c", "d"),
  target = "b", acquirer = "a", outside = 1, inside = 1000,
  tolerance = 1e-6, metrics = c("market_paasche", "party_paasche",
                                "market_laspeyres", "market_fisher")
)

recovery_indices <- function(model, parties) {
  p <- model@pricePre
  post <- model@pricePost
  q <- antitrust::calcShares(model, preMerger = TRUE, revenue = FALSE)
  q1 <- antitrust::calcShares(model, preMerger = FALSE, revenue = FALSE)
  relative <- function(weights) {
    stopifnot(length(weights) == length(p), all(is.finite(weights)),
              all(weights >= 0), sum(p * weights) > 0)
    sum(post * weights) / sum(p * weights)
  }
  paasche <- relative(q1)
  laspeyres <- relative(q)
  c(market_paasche = paasche, party_paasche = relative(q1 * parties),
    market_laspeyres = laspeyres, market_fisher = sqrt(paasche * laspeyres)) - 1
}

recovery_check <- function(model, noop, cfg) {
  parties <- cfg$owners %in% c(cfg$target, cfg$acquirer)
  merged <- replace(cfg$owners, parties, cfg$acquirer)
  stopifnot(all(model@ownerPre == outer(cfg$owners, cfg$owners, "==")),
            all(model@ownerPost == outer(merged, merged, "==")),
            max(abs(model@mcPost - model@mcPre)) < cfg$tolerance,
            all(noop@ownerPost == model@ownerPre))
  c(pre_foc = max(abs(rmi_foc(model, TRUE))),
    post_foc = max(abs(rmi_foc(model, FALSE))),
    noop_error = max(abs(noop@pricePost - model@pricePre)),
    recovery_indices(model, parties))
}

recovery_truth <- function(fixture, cfg) {
  # The generator represents the reference good as a seventh product.
  # Its normalized utility/weight becomes the fixed outside option here.
  ces <- fixture$demand_model == "ces"
  units <- fixture$generating_models
  do.call(rbind, lapply(names(units), function(uid) {
    g <- units[[uid]]@model
    t <- subset(fixture$truth, paste(market, year, sep = "_") == uid)
    stopifnot(identical(as.character(t$group), cfg$owners),
              identical(t$product, seq_along(cfg$labels)), g@pricePre[7] == cfg$outside,
              g@slopes$meanval[7] == as.numeric(ces))
    pars <- g@slopes
    pars$meanval <- pars$meanval[t$product]
    shares <- t$share
    inside <- cfg$inside
    if (ces) {
      revenue <- t$price * shares
      outside <- unique(t$s0) * cfg$outside
      shares <- revenue / (sum(revenue) + outside)
      pars$alpha <- outside / sum(revenue)
      inside <- inside * sum(t$conditional_share * t$price)
    }
    structural <- antitrust::specify(
      demand = fixture$demand_model, conduct = "bertrand", prices = t$price,
      parameters = pars, ownerPre = cfg$owners, shares = shares,
      priceOutside = cfg$outside, insideSize = inside, output = ces,
      labels = cfg$labels, baseline = "solve")
    base <- structural@model
    baseline <- c(price = max(abs(base@pricePre - t$price)),
                  share = max(abs(antitrust::calcShares(base, TRUE, revenue = FALSE) - t$share)),
                  cost = max(abs(base@mcPre - t$mc)))
    solve <- function(owner) antitrust::simulate(
      structural, antitrust::counterfactual(ownership = owner))
    post <- solve(replace(cfg$owners, cfg$owners == cfg$target, cfg$acquirer))
    checks <- recovery_check(post, solve(cfg$owners), cfg)
    stopifnot(all(is.finite(checks)), max(baseline, checks[1:3]) < cfg$tolerance)
    data.frame(case = fixture$case, unit = uid, as.list(c(baseline, checks)))
  }))
}

recovery_inputs <- function(cfg) {
  archive <- cfg$archive
  file <- file.path(archive, "manifest.rds")
  stopifnot(identical(rmi_hash(file, TRUE), cfg$manifest))
  manifest <- readRDS(file)
  file <- file.path(archive, "fixtures.rds")
  stopifnot(identical(rmi_hash(file, TRUE), manifest$fixtures_sha256))
  fixtures <- readRDS(file)
  seals <- read.csv("doc/validation/residual_model_integration_fit_seals.csv")
  stopifnot(identical(seals$id, names(manifest$calls)), nrow(seals) == 6L)
  for (case in names(fixtures)) {
    x <- fixtures[[case]]
    stopifnot(identical(rmi_hash(x$data), manifest$fixture_data_hashes[[case]]),
              identical(rmi_hash(x$truth), manifest$fixture_truth_hashes[[case]]))
  }
  list(manifest = manifest, fixtures = fixtures, seals = seals)
}

recovery_fit <- function(id, inputs, cfg, output) {
  manifest <- inputs$manifest
  case <- sub("__.*", "", id)
  fixture <- inputs$fixtures[[case]]
  seal <- inputs$seals[inputs$seals$id == id, ]
  path <- function(name) file.path(cfg$archive, id, name)
  stopifnot(rmi_hash(path("fit.rds"), TRUE) == seal$fit_sha256,
            rmi_hash(path("seal.rds"), TRUE) == seal$fit_seal_sha256,
            rmi_hash(path("policy_all_rows.csv"), TRUE) == seal$policy_rows_sha256)
  saved <- readRDS(path("seal.rds"))
  fit <- readRDS(path("fit.rds"))
  contract <- rmi_internal(".bayes_evidence_contract")(fit)
  stopifnot(contract$model_spec_version == 15L,
            saved$source_sha256 == contract$saved_hash,
            saved$priors_sha256 == manifest$priors_sha256,
            rmi_hash(fit@metadata$resolved_priors) == manifest$resolved_call_prior_hashes[[id]],
            rmi_hash(fit@stan_data) == seal$actual_stan_data_sha256,
            paste(case, fit@metadata$share_residual_model, sep = "__") == id)
  plan <- readRDS(path("policy_plan.rds"))
  rmi_internal(".lq_validate_plan")(fit, plan)
  old <- read.csv(path("policy_all_rows.csv"))
  n <- manifest$config$policy_draws
  stopifnot(length(plan$draw_indices) == n, all(old$status == "valid"),
            all(old$posterior_row == plan$draw_indices[old$draw_position]),
            nrow(old) == n * length(fixture$generating_models))
  # Use the public named partial interface for the merger and positional
  # ownership for the no-op. Both calls must use the same saved draw plan.
  run <- function(owners) antitrust::simulate(
    fit, owners, draw_plan = plan, demand_anchoring = "latent_quality",
    labels = cfg$labels, insideSize = cfg$inside, year = unique(fixture$data$year),
    priceOutside = cfg$outside, mc.cores = 1L)
  updates <- stats::setNames(rep(cfg$acquirer, sum(cfg$owners == cfg$target)),
                             cfg$labels[cfg$owners == cfg$target])
  merger <- run(rev(updates))
  noop <- run(cfg$owners)
  stopifnot(identical(merger@metadata$draw_indices, plan$draw_indices),
            identical(noop@metadata$draw_indices, plan$draw_indices),
            setequal(merger@market_ids, names(fixture$generating_models)))
  rows <- lapply(merger@market_ids, function(uid) {
    ref <- old[old$unit == uid, ]
    stopifnot(identical(ref$draw_position, seq_len(n)))
    values <- matrix(NA_real_, n, 3L + length(cfg$metrics),
                     dimnames = list(NULL, c("pre_foc", "post_foc", "noop_error", cfg$metrics)))
    reason <- rep(NA_character_, n)
    for (i in seq_len(n)) {
      failed <- c(merger@failures[[uid]][i], noop@failures[[uid]][i])
      if (any(!is.na(failed))) {
        reason[i] <- paste(stats::na.omit(failed), collapse = " | ")
        next
      }
      checks <- tryCatch(recovery_check(merger@sims[[uid]][[i]], noop@sims[[uid]][[i]], cfg),
                         error = identity)
      if (inherits(checks, "error")) {
        reason[i] <- conditionMessage(checks)
        next
      }
      values[i, ] <- checks
      if (!all(is.finite(checks)) || max(checks[1:3]) >= cfg$tolerance)
        reason[i] <- "nonfinite index or failed equilibrium/no-op check"
    }
    drift <- abs(values[, cfg$metrics] - as.matrix(ref[cfg$metrics]))
    data.frame(id, case, residual = fit@metadata$share_residual_model, unit = uid,
               draw_position = seq_len(n), posterior_row = plan$draw_indices,
               reason, values, max_drift = apply(drift, 1, max))
  })
  rows <- do.call(rbind, rows)
  write.csv(rows, file.path(output, paste0(id, ".csv")), row.names = FALSE)
  rows
}

recovery_report <- function(rows, truth, cfg, output) {
  save_table <- function(x, file) write.csv(x, file.path(output, paste0(file, ".csv")),
                                            row.names = FALSE)
  units <- split(rows, list(rows$id, rows$unit), drop = TRUE)
  detail <- do.call(rbind, lapply(units, function(x) {
    t <- truth[truth$case == x$case[1] & truth$unit == x$unit[1], ]
    stopifnot(nrow(t) == 1L)
    ok <- is.na(x$reason)
    do.call(rbind, lapply(cfg$metrics, function(metric) {
      y <- 100 * x[[metric]][ok]
      target <- 100 * t[[metric]]
      q <- quantile(y, c(.025, .5, .975), names = FALSE)
      estimate <- if (length(y)) mean(y) else NA_real_
      data.frame(case = t$case, unit = t$unit, residual = x$residual[1], metric,
                 attempted = nrow(x), valid = length(y), truth_pp = target,
                 mean_pp = estimate, median_pp = q[2], lower_pp = q[1], upper_pp = q[3],
                 error_pp = estimate - target, abs_error_pp = abs(estimate - target),
                 included = q[1] <= target & target <= q[3])
    }))
  }))
  save_table(detail, "units")
  paired <- merge(subset(detail, residual == "combined"),
                  subset(detail, residual == "demand_shock"),
                  by = c("case", "unit", "metric"), suffixes = c("_old", "_new"), all = TRUE)
  stopifnot(nrow(paired) == nrow(truth) * length(cfg$metrics),
            all(paired$truth_pp_old == paired$truth_pp_new))
  groups <- split(paired, list(paired$case, paired$metric), drop = TRUE)
  summary <- do.call(rbind, lapply(groups, function(x) {
    delta <- x$abs_error_pp_new - x$abs_error_pp_old
    data.frame(case = x$case[1], metric = x$metric[1], units = nrow(x),
               combined_mae_pp = mean(x$abs_error_pp_old),
               demand_shock_mae_pp = mean(x$abs_error_pp_new),
               change_mae_pp = mean(delta), improved_units = sum(delta < 0),
               combined_included = sum(x$included_old),
               demand_shock_included = sum(x$included_new))
  }))
  save_table(summary, "comparison")
  checks <- do.call(rbind, lapply(split(rows, rows$id), function(x) {
    data.frame(id = x$id[1], attempted = nrow(x), valid = sum(is.na(x$reason)),
               max_pre_foc = max(x$pre_foc), max_post_foc = max(x$post_foc),
               max_noop_error = max(x$noop_error), max_drift = max(x$max_drift))
  }))
  save_table(checks, "checks")
  print(checks)
  stopifnot(nrow(rows) == 2200L, nrow(truth) == 11L, all(is.na(rows$reason)),
            all(rows$max_drift <= cfg$tolerance))
  invisible(summary)
}

recovery_run <- function(output, cfg = recovery_config) {
  if (file.exists(output) || !dir.create(output, recursive = TRUE))
    stop("Supply a new output directory.")
  inputs <- recovery_inputs(cfg)
  source_files <- c("DESCRIPTION", list.files("R", "[.]R$", full.names = TRUE),
                    "doc/validation/merger_recovery.R",
                    "doc/validation/residual_model_integration.R",
                    "doc/validation/residual_model_integration_report.R")
  plans <- file.path(cfg$archive, inputs$seals$id, "policy_plan.rds")
  hashes <- function(files) vapply(files, rmi_hash, character(1), file = TRUE)
  manifest <- list(config = cfg, session = sessionInfo(), seals = inputs$seals,
                   sources = hashes(source_files), plans = hashes(plans))
  saveRDS(manifest, file.path(output, "replay_manifest.rds"))
  truth <- do.call(rbind, lapply(inputs$fixtures, recovery_truth, cfg))
  write.csv(truth, file.path(output, "truth.csv"), row.names = FALSE)
  rows <- do.call(rbind, lapply(inputs$seals$id, function(id) {
    message("Replaying ", id)
    recovery_fit(id, inputs, cfg, output)
  }))
  stopifnot(identical(manifest$sources, hashes(source_files)),
            identical(manifest$plans, hashes(plans)))
  recovery_report(rows, truth, cfg, output)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Usage: Rscript --vanilla doc/validation/merger_recovery.R OUTPUT")
  pkgload::load_all(".", compile = FALSE, quiet = TRUE)
  options(warn = 1)
  recovery_run(args[[1L]])
}
