# Estimation and policy reference

Use this companion to the [four guides](../README.md#guides) for implementation
choices that matter when reproducing or extending an analysis. The settings
below cover the package's broader capabilities. The
[replication repository](https://github.com/luciu5/mergerBayes) records the
paper's exact inputs and scientific settings.

- [Demand and supply formulas](#units-and-market-side-conventions)
- [Posterior states and earlier fits](#posterior-state-counterfactuals)
- [Testing a hypothetical monopsonist](#testing-a-hypothetical-monopsonist)
- [Likelihoods and priors](#share-basis-and-model-comparison)
- [HMC controls](#hmc-controls)
- [Separate fixed-k computation](#separate-fixed-k-computation)
- [Optional Nutpie backend and evidence](#optional-nutpie-backend)

## Units and market-side conventions

Logit observes quantity shares. CES estimation also observes quantities and
converts them to revenue shares for supply equations. Write $s_j$ for an
unconditional quantity share, $r_j$ for an unconditional revenue share, and
$s_0,r_0$ for their outside shares. Conditional inside shares satisfy
$s_j=(1-s_0)s_{j|I}$ and $r_j=(1-r_0)r_{j|I}$. A firm's share sums the shares
of **all its products**. Product share alone is insufficient for multiproduct
conduct.

Output-market Lerner margins are $m_j=(p_j-c_j)/p_j$, with marginal cost $c_j$.
In an input deposit market the positive markdown instead is
$m_j=(v_j-p_j)/p_j$, where $v_j$ is the value-of-funds primitive and $p_j$ is
the deposit rate. Markdown ratios can exceed one. A lower output price benefits
buyers. A lower deposit rate harms depositors. Level-rate changes and relative
rate changes have different units.

The Bayesian Logit parameter $\alpha$ is a **positive magnitude**. The output
utility slope is $-\alpha$. The input utility slope is $+\alpha$. This differs
from the signed output-Logit slope in `antitrust`. Current CES estimation
supports output markets only. Logit supports input and output markets.

## Demand and outside normalization

For output Logit, normalized choice probabilities have the form

$$
s_j=\frac{\exp(b_j-\alpha p_j+\mu)}
 {1+\sum_l\exp(b_l-\alpha p_l+\mu)}.
$$

The outside utility is zero. For input Logit, replace $-\alpha p_j$ with
$+\alpha p_j$. Product quality and the market-level normalization determine
attractiveness as well as price sensitivity.

A CES revenue-share representation uses positive quality weights $a_j$ and
$\gamma>1$, with $r_j$ proportional to $a_jp_j^{1-\gamma}$, including an
outside good at price $p_0$. Quantity shares follow by dividing revenue shares
by prices and renormalizing. The weights are not numerically interchangeable
with Logit quality coefficients. If $\bar p_I$ is the inside
quantity-weighted price, outside quantity and revenue shares are related by

$$
r_0=\frac{s_0p_0}{s_0p_0+(1-s_0)\bar p_I}.
$$

Consequently, a market-shared outside quantity share can imply different outside
revenue shares over time when prices change. The outside price must use the
same units as inside prices. The model estimates the outside share jointly with demand.

## Conduct and portfolio first-order conditions

Let $S_f=\sum_{l\in\mathcal J_f}s_l$ and
$R_f=\sum_{l\in\mathcal J_f}r_l$ denote unconditional firm shares. The table
expresses the standard output-market proportional margins. The input Logit
route uses the positive markdown and input-price sign convention above.

| Conduct | Logit margin $m_j$ | CES margin $m_j$ |
|:--|:--|:--|
| Monopolistic competition | $1/(\alpha p_j)$ | $1/\gamma$ |
| Bertrand | $1/\{\alpha p_j(1-S_f)\}$ | $1/\{\gamma-(\gamma-1)R_f\}$ |
| Cournot | $(s_0+S_f)/(\alpha p_js_0)$ | $1/\gamma+(\gamma-1)R_f/[\gamma\{1+(\gamma-1)r_0\}]$ |
| Second-score auction | $-\log(1-S_f)/(\alpha p_jS_f)$ | $1-(1-R_f)^{1/(\gamma-1)}$ |

Bertrand firms choose portfolio prices and internalize recaptured sales.
Cournot firms choose quantities and account for inverse demand. Monopolistic
competition uses perceived own demand, holding the aggregate denominator/index
fixed. Auction conduct describes competition for contracts with a second-score
payment rule. Choose a candidate set consistent with the institution.
The four-game `bank_model_priors()` example downweights procurement. The paper
excludes it from the seven-game banking application.

Nash bargaining is an additional API option, outside the baseline banking
candidate set. Let $\beta$ be buyer-side bargaining power and
$\kappa=\beta/(1-\beta)$. Its schedules are

$$
m_j^{\mathrm{Logit}}=
 \frac{-\log(1-S_f)}{\alpha p_j\{\kappa S_f-(1-S_f)\log(1-S_f)\}},
\qquad
m_j^{\mathrm{CES}}=\frac{1-\beta}{\gamma-(\gamma-1)R_f}.
$$

The Bayesian multiproduct Logit bargaining schedule intentionally differs from
`antitrust`'s registered product-level bargaining system, so that case retains
its explicit Bayesian conduct class. CES bargaining scales its Bertrand
schedule. Free demand scale and bargaining power can be confounded. The baseline
power prior is neutral on $[0,.9999)$. A high-power prior is a sensitivity choice.
Model-specific recovery and cost/value-of-funds conventions remain fixed when
comparing policy anchoring.

## Local conversions between demand systems

Logging multiplicative utility with Fréchet taste shocks gives Gumbel errors
and a **log-price** utility index. It preserves the CES choice probabilities.
Replacing log price by price changes the demand model. For an output market,
matching the CES log-price derivative to linear-price Logit at one reference
price gives

$$
\alpha=(\gamma-1)/p_{\mathrm{ref}}.
$$

This is a local reference-price comparison. At unequal product prices the local
derivatives differ by product, so the formula cannot make a single common-alpha
Logit globally equivalent to CES. `?wtp_convert` uses a reference-price
conversion. Substitution and merger effects may still differ.

## Posterior-state counterfactuals

New Gaussian relative-share Logit/CES fits default to persistent quality plus
period demand shocks and independent measurement error. The measurement SD has
a configurable Lognormal prior with median 0.10 and log SD 0.5. Quality and
period demand are recovered jointly and retained through counterfactuals.
Measurement noise remains in the observation model. Solved shares can differ from observed shares.
The split between the two transitory variances can remain prior-dependent.

```r
# Use the default relative Gaussian specification.
# fit <- bayes_est(..., share_residual_model = "demand_shock",
#   priors = list(prior_sigma_measurement = .10,
#                 prior_log_sigma_measurement_sd = .5))
# Select the original statistical model.
# fit_original <- bayes_est(..., share_residual_model = "combined")
```

Absolute-share fits retain their original residual model. Saved specification-14
fits retain their original posterior and residual interpretation.
To reproduce a policy, select its original anchoring explicitly. Estimating the new model requires new inference,
including new evidence before using its model probabilities.

Estimated fits use their fitted posterior state by default. This includes the
quality realization recovered conditionally for analytically collapsed quality,
recovered period demand for the new model, the posterior outside-share
normalization, and any latent role realization.
Parameters, quality, period demand and roles stay aligned within each draw and across the
pre-policy and post-policy equilibria. The existing cost/value-of-funds recovery
convention is unchanged.

Reuse a single plan to compare alternative policies on the same draws.

```r
# fit is an estimated BayesFit. Owner_post names the counterfactual owners.
plan <- posterior_policy_draws(fit, n_draws = 200, seed = 701)
posterior_policy <- simulate(fit, ownerPost = owner_post, draw_plan = plan)
observed_policy <- simulate(
  fit, ownerPost = owner_post, draw_plan = plan,
  demand_anchoring = "observed"
)
```

The first simulation uses `demand_anchoring = "latent_quality"`.
Its solved pre-policy prices and shares generally differ from the observations.
Measure effects against that draw's own reconstructed pre-policy equilibrium.
Explicit `"observed"` retains the previous conditional observed-share calibration.
`bayes_sim()` and `posterior_policy_models()` follow the same choice.

`BayesSpecifiedFit` instead has supplied parameter draws and market geometry.
Its default anchoring retains the supplied calibration. None of these simulation
choices changes likelihoods, priors, model probabilities or the fitted
estimation specification. See the [policy-state usage guide](statistical_toolkit_usage.md).

## Testing a hypothetical monopsonist

The deposit market calls for a **negative** threshold. Use the
`estimated_result` simulation from the [README](../README.md#from-simulation-to-estimation)
and its `pnb` table in matching product order. This is a separate policy calculation
with its own possible solver failures.

```r
party_idx <- which(pnb$ownerPre %in%
                    c(attr(pnb, "acquirer"), attr(pnb, "target")))
hmt_draws <- HypoMonTest(estimated_result, prodIndex = party_idx,
                         ssnip = -.05, posterior = TRUE)
requested <- simulation_diagnostics(estimated_result)$summary$requested
c(requested = requested, returned = length(hmt_draws),
  valid = sum(!is.na(hmt_draws)))
if (length(hmt_draws) != requested || anyNA(hmt_draws)) {
  stop("Inspect missing or failed HMT calculations before summarizing.")
}
mean(hmt_draws)
```

This uses a 5% rate-reduction threshold. Its reported frequency includes every
requested calculation only after the length and missingness checks pass. HMT
solver failures are separate from price-index failures. A positive output-price SSNIP has the
wrong direction for depositors. See `?HypoMonTest` for the guideline convention
and `?"calcPriceDelta,BayesSim-method"` for price changes. For other metrics,
see `?"elast,BayesSim-method"`, `?"diversion,BayesSim-method"` and
`?"CV,BayesSim-method"`.

## Share basis and model comparison

The default `share_basis = "relative"` observes J-1 orthonormal contrasts of
log conditional inside **quantity** shares in each market-year. Gaussian share
and margin errors retain their correctly projected correlation (`use_rho = TRUE`).
Persistent product quality is centered within each market and, by default,
analytically integrated. It remains shared across periods, including M4T4 panels.
Outside-share pooling is a separate choice and is unchanged.

The relative-share likelihood contains no aggregate inside-market attractiveness
observation. Supply equations and the outside-share prior identify market
penetration. In monopolistic competition this can leave the outside-share
posterior equal to its prior. After a quality/conduct/outside-share draw, the package derives
an intercept **per market-year** so its complete demand system reproduces that
outside share at the reference prices. No intercept prior is applied.

Use `share_basis = "absolute"` for the previous absolute log-share likelihood,
with its sampled or collapsed market intercept. Student-t and hybrid likelihoods
currently require this explicit basis.

```r
fit <- bayes_est(..., share_basis = "relative")
absolute <- bayes_est(..., share_basis = "absolute")
robust <- bayes_est(..., share_basis = "absolute",
                    share_likelihood = "student_t",
                    quality_parameterization = "sampled")
```

Both sampler backends use the same maintained Stan source and normalized target.
Bridge/BMA and conditional-k comparisons require a common share basis. Raw
marginal-likelihood levels from the two bases describe different observations.
Relative shares do not provide observation-level LOO. Supported scoring units
must contain complete market-year cells and whole shared-k partition units.
Existing collapsed-quality predictive-scoring restrictions remain.

## Logit and CES utility normalization

Outside-good utility is zero and product qualities retain their symmetric
sum-to-zero normalization. The relative-share basis removes the share-level
intercept/outside-share ridge. Its derived intercept is
`-qlogis(s0) - logsumexp(v)` for each market-year, using the same quality draw
as the policy state. CES retains quantity outside shares and the separate
quantity-to-revenue conversion in supply equations.

Version `0.2.0.9009`, model specification 14, introduces this basis. Earlier fits
require refitting before current comparison or simulation. The explicit
absolute-share basis retains the free-intercept correction introduced in
`0.2.0.9007` (Logit) and `0.2.0.9008` (CES). See the
[relative-share likelihood contract](relative_share_likelihood.md).

`bayes_calibrated_market(..., outside_share = 0.20)` now accepts the outside
share as an independent baseline primitive (default 20%), while preserving the
chosen conditional-share geometry. Subsequent equilibrium shocks may change
the outside share.

## Market-intercept SD prior

These priors apply to `share_basis = "absolute"`. Relative-share fits have
no sampled market intercept or market-intercept hierarchy.

For multiple markets, select the prior through `bayes_est(..., priors = ...)`.

```r
priors <- list(
  prior_sigma_b_market_family = "gamma",
  prior_sigma_b_market_shape = 2,
  prior_sigma_b_market_rate = 5
)
# fit <- bayes_est(..., share_basis = "absolute", priors = priors)
```

Gamma uses shape and **rate** and is the default from version 0.2.0.9004.
Select the historical alternative with `prior_sigma_b_market_family = "half_normal"` and
`prior_sigma_b_market_scale = 0.5`. Both choices use normalized densities for
bridge evidence and are recorded in resolved fit priors. The setting applies
to Logit/CES, every conduct family, and sampled/collapsed intercepts. It is
inactive for a single market. Keep the scientific prior consistent across
candidate models. Changing it requires new evidence under that prior.

## Alpha and outside-share hierarchy SD priors

From version 0.2.0.9003, active log-price-effect and outside-share hierarchy SDs
default to Gamma(shape=2, rate=5). Both means are 0.4, close to the historical
HalfNormal(0, 0.5) mean 0.399, with less probability near negligible heterogeneity.
The log-price effect means log-alpha for Logit and log of the standardized
price effect for CES. Outside-share SD is on the logit scale.

```r
priors <- list(
  prior_sigma_alpha_family = "gamma",
  prior_sigma_alpha_shape = 2,
  prior_sigma_alpha_rate = 10, # Mean 0.2 for a smaller heterogeneity scale.
  prior_sigma_s0_pool_family = "gamma",
  prior_sigma_s0_pool_shape = 2,
  prior_sigma_s0_pool_rate = 5
)
# fit <- bayes_est(..., priors = priors)
```

To reproduce the historical defaults, explicitly select both `"half_normal"`
families and set `prior_sigma_alpha = 0.5` and `prior_sigma_s0_pool = 0.5`.
These existing unsuffixed fields control only the Half-Normal scales. Changing
them does not change a Gamma rate. Family names also accept codes 1 and 2.
Alpha SD is absent without multi-market pooling. Outside-share SD is active
for multi-market market pooling or market-year pooling, including a one-market
panel. Both choices preserve normalized evidence and active prior provenance.
Preserve the original fit and priors when reading historical results.
Refit under a new run label when adopting new priors.

## Optional residual-heterogeneity SD priors

When `use_market_resid_scale = TRUE`, the SDs of market deviations in log
share-error and log margin-error scales default to Gamma(shape=2, rate=7).
The mean 2/7 = .286 is close to the historical HalfNormal(0, .35) mean .279.
The mode is .143. This changes the heterogeneity prior without enabling the
optional hierarchy, which remains disabled by default.

```r
priors <- list(
  prior_sigma_resid_market_family = "gamma",
  prior_sigma_resid_market_shape = 2,
  prior_sigma_resid_market_rate = 7
)
# Supply with use_market_resid_scale = TRUE in a supported likelihood configuration.
```

To select the historical prior, set `prior_sigma_resid_market_family =
"half_normal"` and `prior_sigma_resid_market = .35`. Both share and margin
heterogeneity SDs use this specification. Densities are normalized, and
inactive families/hyperparameters do not change the model-evidence identity.

All sampled SDs that previously had zero-centered Half-Normal defaults now
default to Gamma. Persistent-quality SD keeps its positive-truncated Normal
centered at 1, expressing quality dispersion on its existing scale. Share and
margin error SDs keep Lognormal priors. These priors already have modes away
from zero. Fixed Normal prior scales for signed coefficients are not sampled
SD parameters and remain unchanged. Select all four `*_family` fields
explicitly as `"half_normal"` to reproduce historical hierarchy priors.

## HMC controls

Supply sampling controls through `bayes_est(..., stan_options = list(control =
list(...)))`. Partial control lists preserve the package's `adapt_delta = .95`
and `max_treedepth = 13L` defaults unless those fields are explicitly overridden.
This pooled Cournot example uses a dense metric.

```r
fit <- bayes_est(
  prices = dat$prices, quantities = dat$quantities, margins = dat$margins,
  market = dat$market, year = dat$year, group = dat$group,
  demand_model = "logit", market_side = "output", supply_model = "cournot",
  use_alpha_market_pool = TRUE,
  stan_options = list(control = list(metric = "dense_e"))
)
```

A dense metric can help when posterior parameters are strongly correlated.
Compare divergences, R-hat, ESS, BFMI and elapsed time for the application.
It can also take longer. Both `metric = "diag_e"` and the existing
`use_centered_alpha` argument remain available. These controls affect the
sampler while preserving the model and its priors.
Setting a control field to `NULL` delegates that field to CmdStan's default.
Use `control = NULL` to delegate all controls. An empty `control = list()` retains
the package defaults.

## Separate fixed-k computation

For one market with several periods, a marginalized ordered-k fit can mix
poorly between continuous posterior regions. An alternate calculation fits
each k separately and combines normalized evidence across the entire support.

```r
calls <- bayes_conditional_k_arguments(
  prices = dat$prices, quantities = dat$quantities, margins = dat$margins,
  market = dat$market, year = dat$year, group = dat$group,
  demand_model = "logit", market_side = "output",
  structure = "fringe", supply_model = "cournot",
  k_support = 1:6, k_prior = rep(1/6, 6),
  stan_options = list(chains = 4, iter = 4000, warmup = 2000, cores = 4)
)
# The argument builder runs no HMC. Schedule each fit separately.
# fits <- lapply(calls, function(args) do.call(bayes_est, args))
# Review every component's diagnostics and obtain its normalized bridge logml.
# mixture <- bayes_combine_conditional_k(
#   logml = log_z, k_support = attr(calls, "k_support"),
#   k_prior = attr(calls, "k_prior")
# )
```

`bayes_est_conditional_k()` executes the same component calls sequentially and
retains failed components as error conditions. The argument builder permits
independent scheduling and explicit component seeds/output paths. The mixer
requires the complete original support. It never renormalizes over missing
evidence. Use its posterior k weights to mix conditional policy draws, keeping
one draw plan per component for paired counterfactuals. The components represent
one conduct hypothesis. Its top-level model prior is unchanged.

Bertrand and Cournot support this calculation with a strategic core or
Stackelberg leaders in one market. With multiple markets,
shared parameters require a joint evaluation of the market-specific counts.

## Optional Nutpie backend

The [executed validation](validation/nutpie_backend_results.md) covers 34
sampler fits in 12 fixtures, all four Stan kernels and pooled C/CF/CS cases.
Scored posterior/policy comparisons agree within the declared Monte Carlo
tolerances. Nutpie diagonal is a validated same-target alternative in these
fixtures and is worth trying for difficult hierarchical C/CF/CS fits. CmdStanR
remains the default and mature fallback. Diagnostic concerns and CES policy-tail
uncertainty remain explicit. These results do not establish general superiority.
Low-rank remains an expert/experimental option and did not consistently improve
on diagonal adaptation in the executed studies. The separate
[qualification pilot](validation/nutpie_certification_pilot_results.md)
also found residual pooled mixing concerns and CES divergences on both samplers.

A CmdStan-only installation does not need `nutpieR`, BridgeStan's R client,
Python, or Rust. Select the optional sampler with `backend = "nutpie"`.

```r
fit <- bayes_est(
  prices = dat$prices, quantities = dat$quantities, margins = dat$margins,
  market = dat$market, year = dat$year, group = dat$group,
  supply_model = "cournot", backend = "nutpie",
  stan_options = list(chains = 4, iter = 2000, warmup = 1000, cores = 4,
    seed = 604, control = list(adapt_delta = .95, max_treedepth = 13)),
  nutpie_options = list(adaptation = "diag")
)
plan <- posterior_policy_draws(fit, n_draws = 200, seed = 701)
# Reuse plan as draw_plan in both merger and tariff simulate() calls.
```

`backend = "cmdstanr"` gives the original route. `inference = "pathfinder"`
remains CmdStan-only. Nutpie supports `inference = "hmc"`.
`stan_options` supplies chains, total iterations, warmup, cores, seed, refresh,
initial values and warmup retention. `control$adapt_delta` and
`control$max_treedepth` translate to Nutpie target acceptance and maximum depth.
Nutpie requires positive warmup, no thinning, and one thread within a chain.
Unsupported controls fail explicitly. Set `adaptation` in
`nutpie_options` to `"diag"` (default) or `"low_rank"`. Low-rank
`mass_matrix_gamma` and `mass_matrix_eigval_cutoff` are native Nutpie controls.
CmdStan `dense_e` is a different adaptation strategy and is never translated
implicitly. Native diagnostics and the resolved controls are retained.

Expert debugging can retain divergence states, gradients, unconstrained
coordinates and warmup mass-matrix traces. These options can substantially
increase fit size and are off by default.

```r
debug_options <- list(adaptation = "diag", store_divergences = TRUE,
  store_mass_matrix = TRUE, store_unconstrained = TRUE, store_gradient = TRUE)
# Pass nutpie_options = debug_options and
# stan_options = list(..., save_warmup = TRUE) to bayes_est().
# Inspect fit@stanfit$raw_diagnostics and fit@stanfit$warmup_diagnostics.
```

`mindepth`, `extra_doublings` and `max_energy_error` are additional native
expert controls. The package does not tune them automatically. Python flow
adaptation and `draw_diag` are not exposed by this interface.

The adapter requires `nutpieR >= 1.9.1`. Prefer a compatible prebuilt package
from the [official R-universe repository](https://andytimm.r-universe.dev).

```r
install.packages("nutpieR",
  repos = c("https://andytimm.r-universe.dev", "https://cloud.r-project.org"))
```

Check the installed version. If that repository does not yet provide the
required version for your platform, use the following audited source revision.

```r
remotes::install_github("andytimm/nutpieR",
  ref = "8e88a975d5e0b8ed3c76de84d22adb33de601a1e", upgrade = "never")
```

Source installation needs Rust >= 1.85. Supported prebuilt binaries avoid that
requirement. Runtime Stan compilation needs a C++ toolchain. No Python or PyMC
is used. Set `options(antitrustBayes.nutpie_cache = "/writable/cache")` for
compiled artifacts. Installed package files are never compiled in place.
Bridge evidence also needs a BridgeStan R client matching the compiled target
ABI. The executed stack used nutpieR 1.9.1 and BridgeStan 2.8.0. Its client can
be installed separately with
`remotes::install_github("roualdes/bridgestan", ref = "v2.8.0", subdir = "R", upgrade = "never")`.
Other toolchains must satisfy the runtime ABI, coordinate and density checks.
Saved fits retain ordinary draw arrays, diagnostics, source/data SHA-256,
model specification, resolved priors, versions and controls. Posterior and
policy operations on a reloaded fit use those arrays without live native
pointers. Evidence evaluation additionally requires the optional `bridgestan`
R client. A verified compatible saved library is reused. If it is missing or
unusable, the exact matching installed Stan kernel and saved data are rebuilt
in the external cache through the compatible optional toolchain. Changed
source/data fail closed. Reconstruction records its own artifact provenance
without rewriting the saved fit. The new binary need not match the old byte hash.
CmdStanR's CSV precision remains unchanged (eight significant digits in the
validated toolchain). CmdStan users can request `stan_options = list(sig_figs = 18)`
for strict algebraic checks. Nutpie retains native double arrays.

The [evidence experiment](validation/nutpie_evidence_results.md) passed
native target, bridge-uncertainty and model-probability checks. Its historical
zero-divergence qualification criterion remains recorded. Public `bayes_compare()`
now supports Nutpie and mixed CmdStan/Nutpie evidence under the same scientific
contracts. Sampler choice is computational provenance, retained model by model.
It must not be selected to obtain a preferred policy result or model probability.

The [public closeout validation](validation/nutpie_closeout_summary.md)
completed all 42 tasks, including fixed-k CF/CS evidence, a full conditional-k
family with mixed backends, and exact-source reconstruction for all four kernels.
Conditional merger/tariff means agree within the declared precision bounds.
Some SD, tail and threshold comparisons remain precision-inconclusive at the
fixed draw budget. Their uncertainty and realization attrition remain explicit.
This does not establish universal sampler quality or precise policy-tail equivalence.

Finite evidence, bridge repetition completeness and sampler diagnostics are
reported separately. Every attempted repetition is retained. Finite estimates
survive other failed repetitions, with SD unavailable when fewer than two
repetitions succeed. Every positive-prior candidate still requires finite
evidence before model probabilities exist. `bayes_weights(comp, "bridge")`
requires complete bridge probabilities and never substitutes stacking or
renormalizes surviving candidates. Request `"stacking"` explicitly for that
predictive method. A finite estimate alone does not establish accuracy.

Predictive scoring uses the common `log_lik` interface where the existing
likelihood permits LOO/WAIC. Collapsed-quality restrictions remain. Conditional-k
call generation forwards `backend` and `nutpie_options`. Components may use
different samplers, retain every original k state and restore the original k
prior exactly once. Edit separately scheduled
component argument lists to select different samplers.

See the [evidence contract](validation/nutpie_evidence_design.md) and
[paired validation runner](validation/nutpie_backend_validation.R).
The runner uses fixed package fixtures, records unavailable tasks and raw
warnings, separates compile time, and requires explicit opt-in for sampling.
The executed timing/ESS tables describe these fixtures and matched draw budgets.
They do not establish a general efficiency or robustness advantage.
