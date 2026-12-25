.pipeline_fit <- function(structure, group = c("a", "b", "c")) {
  args <- list(alpha = c(6, 7, 8, 9), s0 = .2, supply_model = 1L,
               structure = structure)
  if (structure != "simultaneous") {
    args$partition_prior <- "ordered_k"
    args$k_support <- 1:2
    args$k_prior <- c(.5, .5)
  }
  market <- bayes_market(
    prices = c(1.1, 1.2, 1.3), quantities = c(40, 30, 20),
    margins = c(.50, .40, .30), group = group, outside_price = 1,
    market_side = "output", insideSize = 90, labels = paste0("p", 1:3))
  bayes_specify(do.call(bayes_params, args), market)
}

test_that("fixed policies keep posterior rows, roles and terminal arrays across workers", {
  workers <- if (.Platform$OS.type == "windows") 1L else 2L
  for (structure in c("simultaneous", "stackelberg", "fringe")) {
    fit <- .pipeline_fit(structure)
    plan <- posterior_policy_draws(fit, n_draws = 3L, seed = 27L)
    for (anchor in c("observed", "latent_quality")) {
      run <- function(cores) simulate(
        fit, c("a", "a", "c"), draw_plan = plan, mc.cores = cores,
        demand_anchoring = anchor)
      one <- run(1L)
      many <- run(workers)
      expect_identical(one@n_valid, c(unit_1 = 3L))
      expect_identical(one@metadata$draw_indices, plan$draw_indices)
      expect_identical(one@metadata$k_cache, plan$k_cache)
      expect_identical(one@metadata$policy_distribution_conditioning, "all_requested_draws")
      expect_equal(one@metadata$price_level_change$unit_1,
                   one@price_post$unit_1 - one@price_pre$unit_1)
      expect_equal(many@price_post, one@price_post)
      expect_equal(many@shares_pre, one@shares_pre)
      expect_identical(many@metadata$draw_indices, one@metadata$draw_indices)
      expect_identical(many@metadata$k_cache, one@metadata$k_cache)
      for (i in seq_along(plan$draw_indices)) {
        model <- one@sims$unit_1[[i]]
        expect_equal(as.numeric(one@price_post$unit_1[i, ]), as.numeric(model@pricePost))
        expect_equal(as.numeric(one@shares_post$unit_1[i, ]),
                     as.numeric(antitrust::calcShares(model, pre = FALSE)))
      }
    }
  }
})

test_that("partial and reordered ownership merge the intended products on every route", {
  for (structure in c("simultaneous", "stackelberg", "fringe")) {
    fit <- .pipeline_fit(structure)
    plan <- posterior_policy_draws(fit, n_draws = 2L, seed = 27L)
    run <- function(owners) bayes_sim(fit, owners, draw_plan = plan, mc.cores = 1L)
    expected <- run(c("a", "a", "c"))
    expect_equal(expected@n_valid[[1L]], 2L)
    for (change in list(c(p2 = "a"), c(p3 = "c", p2 = "a", p1 = "a"),
                        antitrust::counterfactual(ownership = c(p2 = "a")))) {
      result <- run(change)
      expect_equal(result@price_post, expected@price_post)
      expect_equal(result@sims$unit_1[[1L]]@ownerPost, 1 * outer(
        c("a", "a", "c"), c("a", "a", "c"), "=="), ignore_attr = TRUE)
    }
    for (bad in list(c(p2 = "a", p2 = "b"), c(unknown = "c"),
                     c("a", p1 = "b"), stats::setNames("b", NA_character_))) {
      expect_error(run(bad), "unique product labels")
    }
    for (bad in list(c(p2 = ""), c("a", NA, "c"))) {
      expect_error(run(bad), "non-empty firm IDs")
    }
    fit@market$labels <- c("a", "a", "b")
    expect_error(simulate(fit, c(a = "b"), mc.cores = 1L), "unique product labels")
  }
})

test_that("partial ownership preserves the other product of a repeated firm", {
  fit <- .pipeline_fit("simultaneous", group = c("a", "a", "b"))
  sim <- simulate(fit, c(p2 = "b"), mc.cores = 1L, n_draws = 1L)
  expect_equal(sim@sims$unit_1[[1L]]@ownerPost,
               1 * outer(c("a", "b", "b"), c("a", "b", "b"), "=="),
               ignore_attr = TRUE)
})

test_that("panel ownership follows local product labels across years and row orders", {
  data <- .pipeline_fit("simultaneous")@data
  data$product <- c("p1", "p2", "p3")
  panel <- rbind(data, transform(data[3:1, ], year = "2"))
  fit <- methods::new("BayesLogit", stanfit = NULL, data = panel,
    stan_data = structure(list(), model_spec_version = .antitrust_bayes_model_spec_version),
    supply_model = 1L, market_side = "output", demand_model = "logit", price_sd = 1,
    metadata = list(structure = "simultaneous", inference = "hmc"))
  testthat::local_mocked_bindings(.posterior_extract = function(...) {
    list(a_market = 6, s0_prob = matrix(c(.2, .2), nrow = 1L))
  }, .package = "antitrustBayes")
  run <- function(value) simulate(fit, value, year = 1:2, mc.cores = 1L,
    labels = panel$product, demand_anchoring = "observed")
  both <- run(c(p1 = "b"))
  expect_equal(unname(both@n_valid), c(1L, 1L))
  expect_equal(both@price_post, run(c("b", "b", "c", "c", "b", "b"))@price_post)
  separate <- run(list(unit_1_1 = c(p1 = "b"), unit_1_2 = c(p3 = "b")))
  expect_equal(separate@price_post, run(c("b", "b", "c", "b", "b", "a"))@price_post)
  expect_error(run(stats::setNames(panel$group, panel$product)), "unique product labels")
})

test_that("a failed reconstruction preserves its draw position and failure stage", {
  fit <- .pipeline_fit("simultaneous")
  plan <- posterior_policy_draws(fit, n_draws = 3L, seed = 27L)
  original <- antitrustBayes:::build_conduct_object
  testthat::local_mocked_bindings(build_conduct_object = function(params, draw_idx, ...) {
    if (draw_idx == plan$draw_indices[2L]) stop("cannot construct baseline")
    original(params, draw_idx, ...)
  }, .package = "antitrustBayes")
  expect_warning(result <- simulate(fit, c(p2 = "a"), draw_plan = plan, mc.cores = 1L),
                 "1 of 3")
  d <- simulation_diagnostics(result, c(1, 8, 1))
  expect_equal(d$summary$retained_mass, .2)
  expect_equal(d$summary$failed, 1)
  expect_identical(d$draws$draw, plan$draw_indices)
  expect_match(d$draws$reason[2], "cannot construct baseline")
  expect_error(simulation_diagnostics(result, c(1, -1, 1)), "weight")
  chk <- checkEquilibrium(result)
  expect_equal(chk$draw[chk$check == "simulation"], plan$draw_indices[2])
  expect_true(all(is.na(calcPrices(result, FALSE)[[1]][2, ])))
  detail <- result@metadata$failure_details$unit_1[[2L]]
  expect_identical(detail$stage, "baseline_construction")
  expect_identical(detail$draw_index, plan$draw_indices[2L])
  expect_true(all(is.na(result@price_post$unit_1[2L, ])))
  expect_identical(result@metadata$policy_distribution_conditioning, "successful_draws_only")
})

test_that("numeric missing IDs cannot silently create a new firm", {
  fit <- .pipeline_fit("simultaneous")
  expect_error(simulate(fit, c(p2 = NaN), mc.cores = 1L), "non-empty firm IDs")
})

test_that("empty solver returns retain the failing stage and original draw", {
  raw <- .run_simulation_draws(17L, 1L, function(index, pos, context) {
    context$stage <- "post_equilibrium"
    NULL
  })
  expect_match(raw[[1L]]$error, "no result")
  expect_identical(raw[[1L]]$failure_detail$draw_index, 17L)
  expect_identical(raw[[1L]]$failure_detail$stage, "post_equilibrium")
})

test_that("stored equilibria preserve market, draw and pricing stage for each game", {
  for (game in c("simultaneous", "stackelberg", "fringe")) {
    fit <- .pipeline_fit(game)
    expect_error(posterior_diagnostics(fit), "Supplied draws")
    sim <- simulate(fit, c("a", "a", "c"), mc.cores = 1L)
    expect_identical(calcPrices(sim, pre = FALSE), sim@price_post)
    expect_identical(calcPrices(sim, pre = TRUE), sim@price_pre)
    expect_identical(calcPrices(sim), sim@price_pre)
    d <- simulation_diagnostics(sim)
    expect_equal(d$summary$retained_mass, 1)
    checks <- antitrust::checkEquilibrium(sim)
    expect_setequal(unique(checks$stage), c("pre", "post"))
    expect_setequal(unique(checks$draw), d$draws$draw)
    expect_false(any(checks$status == "error"))
    expect_error(checkEquilibrium(sim, tolerance = 0), "tolerance")
    if (game == "simultaneous") {
      sim@sims[[1]][[1]]@pricePost[1] <- 100
      bad <- checkEquilibrium(sim, level = "full")
      expect_true(any(bad$row == 1 & bad$stage == "post" & bad$status == "fail"))
    }
  }
})
