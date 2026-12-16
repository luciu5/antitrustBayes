# Run at the antitrustBayes root with a local mergerBayes checkout.
# Pinned manuscript ca3820039e63121473316b6f3a4e53a4d5263657, Tables 6, 7 and 10.
# Usage: Rscript --vanilla doc/validation/merger_companion_exhibits.R ../mergerBayes
root <- commandArgs(trailingOnly = TRUE)
stopifnot(length(root) == 1L)
run <- "banking_operating_v3_relative_spec14_20261030"
folder <- file.path(root, "results", "banking", run)
read_table <- function(name) {
  path <- file.path(folder, paste0("banking_ladder_", name, ".csv"))
  x <- read.csv(path, stringsAsFactors = FALSE)
  stopifnot(all(x$Run_ID == run))
  x
}
w <- read_table("model_weights")
s <- read_table("policy_summary")
p <- read_table("parameters")
stopifnot(identical(read_table("run_status")$Status, "passed_with_review"))
cases <- c("pnb_1960", "pnb_case_panel", "supreme_cross_section", "supreme_full_panel")
prior <- c(MC = 1/3, B = 1/9, BF = 1/9, BS = 1/9, C = 1/9, CF = 1/9, CS = 1/9)
stopifnot(nrow(w) == 28, nrow(s) == 32, all(w$Bridge_Successes == w$Bridge_Requested),
          all(w$Bridge_Requested %in% c(3L, 7L)), all(is.finite(w$LogML)),
          all(w$Divergences[w$Rung != cases[4]] == 0),
          identical(range(w$Divergences[w$Rung == cases[4]]), c(3L, 22L)),
          all(s$Policy_Scope == "PNB_1960_fixed"), all(s$Policy_Index_Version == "pnb_paasche_v1"),
          all(s$Paasche_Simulation_Status == "estimated"),
          all(s$N_Requested == 200), all(s$Paasche_N_Valid[s$Model != "BMA"] == 200))
out <- do.call(rbind, lapply(cases, function(rung) {
  a <- subset(w, Rung == rung)
  b <- subset(s, Rung == rung)
  stopifnot(setequal(a$Model, names(prior)), setequal(b$Model, c(names(prior), "BMA")))
  a <- a[match(names(prior), a$Model), ]
  b <- b[match(c(names(prior), "BMA"), b$Model), ]
  weight <- exp(a$LogML - max(a$LogML)) * prior
  prob <- a$posterior_prob
  mu <- b$Paasche_Mean_Price_Change
  sd <- b$Paasche_SD_Price_Change
  stopifnot(max(abs(prob - weight / sum(weight))) < 1e-10,
            abs(sum(prob * mu[1:7]) - mu[8]) < 1e-10, mu[1] == 0, sd[1] == 0,
            abs(sum(prob * (sd[1:7]^2 + (mu[1:7] - mu[8])^2)) - sd[8]^2) < 1e-10)
  data.frame(sample = rung, model = b$Model, probability = c(prob, NA_real_),
             mean_pct = 100 * mu, sd_pp = 100 * sd,
             lower_pct = 100 * b$Paasche_Q025_Price_Change,
             upper_pct = 100 * b$Paasche_Q975_Price_Change)
}))
# Check the reported Bertrand posterior and the four comparisons rounded as in the paper.
params <- subset(p, Rung == "pnb_1960" & Model == "B" & Parameter %in% c("Alpha", "S0"))
stopifnot(identical(params$Parameter, c("Alpha", "S0")),
          all(round(params$Mean, 3) == c(.736, .203)),
          all(round(params$Q025, 3) == c(.644, .086)),
          all(round(params$Q975, 3) == c(.841, .381)))
avg <- subset(out, model == "BMA")
mc <- subset(out, model == "MC")$probability
strategic <- avg$mean_pct / (1 - mc)
stopifnot(all(round(avg$mean_pct, 2) == c(-9.79, -16.53, -7.36, -5.37)),
          all(round(strategic, 2) == c(-16.34, -17.23, -15.83, -15.17)),
          all(round(100 * mc * (1 - mc) * (strategic / avg$sd_pp)^2, 1) ==
                c(72.5, 53.1, 82.1, 85.4)))
write.csv(out, "inst/extdata/pnb-posterior.csv", row.names = FALSE, na = "")
