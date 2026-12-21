test_that("quantity and revenue leaders can differ without changing the share response", {
  # A sells six units across two products. B sells three units but earns
  # more revenue. Ordered-k must rank firms after aggregating their products.
  x <- list(prices = c(1, 4, 1, 2), quantities = c(3, 3, 3, 1),
            margins = c(.2, .3, NA, .4), margin_observed = c(TRUE, TRUE, FALSE, TRUE),
            market = rep("m", 4), year = rep(1, 4), group = c("A", "B", "A", "C"),
            supply_model = 1L, structure = "stackelberg", k_support = 1:2,
            market_side = "output", use_cutoff = FALSE, use_rho = FALSE,
            use_hmt = FALSE, priors = list())
  logit <- do.call(prepare_stan_data, x)
  ces <- do.call(prepare_ces_stan_data, x)
  expect_identical(logit$shareIn, ces$shareIn)
  expect_equal(as.numeric(logit$firm_shareIn), c(.6, .3, .6, .1))
  expect_equal(as.numeric(ces$firm_revShare), c(6, 12, 6, 2) / 20)
  expect_equal(as.numeric(ces$inside_price_index), 2)
  expect_identical(attr(logit, "firm_market_ranking")$firm_market_group_label,
                   c("A", "B", "C"))
  expect_identical(attr(ces, "firm_market_ranking")$firm_market_group_label,
                   c("B", "A", "C"))
  # Masked margins need finite, kernel-specific placeholders in saved data.
  expect_equal(logit$marginNormInv[3], 1)
  expect_equal(ces$marginNormInv[3], 2)
  expect_identical(attr(logit, "N_mt"), attr(ces, "N_mt"))
})
