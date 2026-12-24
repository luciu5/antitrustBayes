# antitrustBayes

How much does a merger prediction depend on what we assume about demand
and competition? In the bank example below, the same observations imply a
**16.03% decline in the deposit-rate index under Bertrand competition**
and **no change under monopolistic competition**.

`antitrustBayes` estimates demand and conduct from prices, quantities and
margins. It uses [antitrust](https://github.com/oligopod/antitrust) and
[coordination](https://github.com/oligopod/coordination) to simulate merger
counterfactuals under competing models. Compare the distributions of price
and welfare effects or average predictions using posterior model probabilities.

This package accompanies Taragin (n.d.),
[*Conduct Learning, Limited Evidence, and the Effects of Mergers and Tariffs*](https://github.com/luciu5/mergerBayes/blob/main/doc/mergerbayes.pdf).
See [mergerBayes](https://github.com/luciu5/mergerBayes) for the manuscript,
data construction, replication code and results.

[Release notes](NEWS.md) · [Report a bug](https://github.com/oligopod/antitrustBayes/issues/new?template=bug_report.yml)

The [replication guide](https://github.com/oligopod/antitrustBayes/blob/main/doc/replication.md) distinguishes the
illustrative market, the paper's specification-14 results and current
specification-15 estimation. It includes the pinned project revisions
and the command to verify the banking exhibits without sampling.

## Installation

In a fresh R session, install from [R-universe](https://oligopod.r-universe.dev/packages).

```r
install.packages("antitrustBayes", repos = c(
  oligopod = "https://oligopod.r-universe.dev",
  Stan = "https://stan-dev.r-universe.dev",
  CRAN = "https://cloud.r-project.org"
))
```

For GitHub development builds, use the [shared installer](https://github.com/oligopod/ioverse).
It builds guides with Pandoc by default. Set `build_vignettes = FALSE` to skip them.

```r
source("https://raw.githubusercontent.com/oligopod/ioverse/main/tools/install_ioverse.R")
install_ioverse("antitrustBayes")
```

CmdStanR is required even for supplied draws. See [DESCRIPTION](DESCRIPTION) for dependency minima.

The example below needs neither a CmdStan executable nor a C++ toolchain.
The installer can omit local guides. To install the guides as well, make
sure Pandoc is available (RStudio includes it), then rebuild the package
in a fresh session after installing the dependencies above. The forced
rebuild also covers an already installed copy of the same revision.

```r
install.packages(c("remotes", "knitr", "rmarkdown"))
remotes::install_github("oligopod/antitrustBayes", build_vignettes = TRUE,
                        force = TRUE, upgrade = "never")
browseVignettes("antitrustBayes")
```

## Quick start

The shared `antitrust::pnb` market contains 39 banks from the 1960 paper snapshot. Philadelphia National Bank and
Girard Trust Corn Exchange Bank come under common ownership without cost
savings. Banks buy deposits, so a lower rate hurts depositors.

```r
library(antitrustBayes)
data(pnb, package = "antitrust")

market <- bayes_market(
  prices = pnb$prices, quantities = pnb$quantities, margins = pnb$margins,
  group = pnb$ownerPre, outside_price = 1, market_side = "input",
  insideSize = attr(pnb, "insideSize"), labels = pnb$bank
)
owner_post <- pnb$ownerPost
scenario <- antitrust::counterfactual(ownership = owner_post)

rate_change <- function(code) {
  params <- bayes_params(alpha = 1, s0 = .015, supply_model = code)
  result <- simulate(bayes_specify(params, market), scenario, mc.cores = 1L)
  index <- calcPriceDelta(result, market = TRUE, index = "paasche")
  stopifnot(index[["n_valid"]] == index[["n_draws"]])
  100 * index[["mean"]]
}
round(vapply(c(Bertrand = 1L, Monopolistic = 2L), rate_change, numeric(1)), 2)
#>     Bertrand Monopolistic
#>        -16.03         0.00
```

The Paasche index compares payments for the postmerger mix of deposits at
the two sets of rates. A 16.03% decline is a **relative change** in the
index. The example supplies Logit sensitivity and the outside share for
illustration. Both workflows use annual interest per dollar of total
deposits and the same operating markdowns. The paper estimates demand
and averages across conduct models. Its estimates appear in the
[posterior workflow](vignettes/posterior-workflow.Rmd).

### Matching a fixed Logit model in antitrust

For an output market, write `a` for the positive price sensitivity supplied
to `bayes_params()`. In `antitrust::specify()` use `alpha = -a` and
`meanval = log(shares / s0) + a * (prices - priceOutside)`, where
`shares = (1 - s0) * quantities / sum(quantities)` and `s0 > 0`. Pass the
same outside price and inside quantity to both models. Check that
`calcShares()` reproduces the baseline shares before comparing predictions.
Matching prices alone can hide a difference in the outside share.

## Guides

Read the guides in order or start with the question you have. All four
build without running Stan or bridge sampling.

| Guide | Question |
|:--|:--|
| 1. [Simulating a bank merger](vignettes/pnb-merger.Rmd) | How does common ownership change the incentive to compete for deposits? |
| 2. [Learning about firm conduct](vignettes/supply-and-demand.Rmd) | When can margins at small and large firms distinguish competing games? |
| 3. [Estimating merger effects under model uncertainty](vignettes/posterior-workflow.Rmd) | How do posterior probabilities translate into a merger forecast? |
| 4. [How much does additional information matter?](vignettes/information-sets.Rmd) | What changes when we add market history, other markets or both? |

## From simulation to estimation

`bayes_est()` learns about demand and conduct under a specified game.
`bayes_compare()` compares the evidence across games. `bayes_weights()` and
`bayes_avg()` let you carry uncertainty about conduct into a forecast. In
the paper's banking application much of the value of learning conduct comes
from distinguishing strategic rivalry from independent behavior.

**Choose the specification before estimating.** Both approaches use relative
quantity shares. For new Gaussian fits the package defaults and paper
settings differ in two important ways.

| Choice | Package default | Paper |
|:--|:--|:--|
| `bayes_est()` residual model | `share_residual_model = "demand_shock"` | `share_residual_model = "combined"` |
| `simulate()` baseline for estimated fits | `demand_anchoring = "latent_quality"` | `demand_anchoring = "observed"` |

The package separates period demand shocks from measurement error and
solves a baseline using posterior demand. The paper combines residuals and
conditions the policy baseline on observed shares. Changing the likelihood
requires a new fit and new evidence. Changing the baseline alone can reuse
a compatible fit and its `posterior_policy_draws()` plan.

Estimation with the default CmdStanR backend needs CmdStan and a C++
toolchain. Follow the [CmdStanR setup instructions](https://mc-stan.org/cmdstanr/),
then run the setup once.

```r
cmdstanr::check_cmdstan_toolchain()
cmdstanr::install_cmdstan()
```

This optional example applies the paper's two choices to the **shared
snapshot**. It compiles a Stan model and runs HMC.

```r
estimated_fit <- bayes_est(
  prices = pnb$prices, quantities = pnb$quantities, margins = pnb$margins,
  market = rep("pnb", nrow(pnb)), group = pnb$ownerPre,
  supply_model = "bertrand", market_side = "input",
  share_basis = "relative", share_residual_model = "combined",
  prior_manifest = "baseline"
)
summary(estimated_fit)
posterior_diagnostics(estimated_fit)$chains
```

Check sampling diagnostics before interpreting the policy distribution.
Retain failed simulations and inspect their causes.

```r
estimated_result <- simulate(estimated_fit, scenario, n_draws = 500,
                             demand_anchoring = "observed", mc.cores = 1L)
simulation_diagnostics(estimated_result)$summary
# Optional checks on stored outcomes, without running the sampler again
checks <- checkEquilibrium(estimated_result)
table(checks$stage, checks$status)
calcPriceDelta(estimated_result, market = TRUE, index = "paasche")
```

## Supported models

Logit supports input and output markets. CES supports output markets.
The paper's synthetic comparison includes monopolistic competition, a
second-score auction, and three versions each of Bertrand and Cournot
competition (simultaneous, core–fringe and Stackelberg). The banking
application omits the auction. The package also supports Nash bargaining.

The [technical reference](https://github.com/oligopod/antitrustBayes/blob/main/doc/estimation_reference.md) covers model
equations, priors, sampling controls, optional Nutpie estimation, separate
fixed-count fits and saved-fit compatibility. For development checks and
statistical validation see the [evidence index](https://github.com/oligopod/antitrustBayes/blob/main/doc/README.md).
