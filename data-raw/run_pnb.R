# PNB merger example using antitrustBayes package
library(antitrustBayes)

data(pnb, package = "antitrust")
cat("PNB data:", nrow(pnb), "banks\n")
print(head(pnb))

# Estimate under the four-model retail-deposit candidate set. Auction receives
# lower prior mass because its institutional interpretation is less direct.
supply_models <- c("bertrand", "cournot", "auction", "monopolistic")
model_priors <- bank_model_priors(supply_models)

fits <- lapply(supply_models, function(sm) {
  cat("\n=== Estimating:", sm, "===\n")
  bayes_est(
    prices     = pnb$prices,
    quantities = pnb$quantities,
    margins    = pnb$margins,
    market  = rep("PHL", nrow(pnb)),
    group   = pnb$ownerPre, market_side = "input",
    supply_model = sm,
    use_rho = FALSE,
    prior_manifest = "baseline",
    model_prior = model_priors[[sm]],
    stan_options = list(
      chains = 4, iter = 2000, warmup = 1000,
      cores = 4, seed = 1960,
      control = list(adapt_delta = 0.95, max_treedepth = 15)
    )
  )
})
names(fits) <- c("Bertrand", "Cournot", "Auction", "MonCom")

# Show Bertrand fit
cat("\n=== Bertrand Fit ===\n")
fits$Bertrand

# Model comparison with bridge sampling
cat("\n=== Model Comparison ===\n")
comp <- bayes_compare(
  Bertrand = fits$Bertrand,
  Cournot  = fits$Cournot,
  Auction  = fits$Auction,
  MonCom   = fits$MonCom,
  prior_weights = model_priors
)
print(comp)

# Weights
cat("\nBridge sampling weights:\n")
print(bayes_weights(comp, "bridge"))

# Simulate the PNB-Girard Trust merger
owner_post <- pnb$ownerPost

cat("\n=== Simulating merger under each model ===\n")
sims <- lapply(fits, function(f) {
  bayes_sim(f, ownerPost = owner_post, n_draws = 200)
})

cat("\n=== Bertrand simulation summary ===\n")
summary(sims$Bertrand)
summary(sims$Bertrand, market = TRUE)

# BMA
cat("\n=== Bayesian Model Averaging ===\n")
w <- bayes_weights(comp, "bridge")
avg_sim <- bayes_avg(sims, weights = w)
summary(avg_sim)
summary(avg_sim, market = TRUE)

cat("\nDone!\n")
