# antitrustBayes 0.3.0.9006

- Use `pre` to choose the state before or after a counterfactual in posterior price, elasticity and diversion reports. The default remains `TRUE`.

# antitrustBayes 0.3.0.9005

- Align pre- and post-integration merger reports with the products available in each state.
- Document posterior elasticities, diversion, compensating variation, hypothetical monopolist tests and price changes separately.

# antitrustBayes 0.3.0.9004

- Separate backend setup, bridge restoration and fit provenance and share dependency checks across both test jobs.

# antitrustBayes 0.3.0.9003

- Add `compare()` for final predictions and within-model counterfactual changes.

# antitrustBayes 0.3.0.9002

- Load `data(pnb, package = "antitrust")` for the 39-bank mergerBayes snapshot. Use `ownerPre` for the group and `ownerPost` for the merger. Correcting the rate denominator changes the supplied-state Bertrand decline from 3.17% to 16.03%. Archived paper results are unchanged.

- Inspect sampler and draw diagnostics with `posterior_diagnostics()` and `simulation_diagnostics()`. Use `calcPrices()` and `checkEquilibrium()` on stored Bayesian simulations.
- The guides distinguish archived specification-14 banking evidence from new specification-15 fits. The package requires R 4.1, antitrust 1.0.1 and coordination 0.1.1 or later.

- `simulate()` and `bayes_sim()` now match named ownership vectors by product label, including partial updates. Previously these names could be silently discarded. Use `unname(ownerPost)` for an intentionally positional assignment. Ambiguous product labels now raise an error for named updates.
- Conventional and native simulations share draw execution and result assembly. Failure diagnostics identify the failed stage and posterior row across both routes.
- Specification 15 adds `share_residual_model = "demand_shock"`, the default for new Gaussian relative-share Logit/CES fits. Persistent quality and period demand are distinct from independent measurement error; the measurement SD has a configurable Lognormal prior with median .10 and log SD .5. The variance allocation can remain prior-dependent.
- `share_residual_model = "combined"` retains the original statistical model. Absolute-share fits continue using that model. Specification-14 saved fits retain their original meaning and verified frozen-kernel provenance; no saved posterior or evidence is relabeled.
- Version-4 policy plans retain jointly recovered quality, period demand, measurement precision, outside shares and role realizations. Counterfactuals carry quality plus period demand through both equilibria; replicated observations include measurement noise. Explicit observed anchoring remains available.
- New-model inference/evidence must be computed before adopting updated model probabilities. Historical results and raw experimental records are preserved.

# antitrustBayes 0.3.0.9001

- Accept proven LF/CRLF-only Stan source differences for saved-fit evidence while preserving original raw hashes and checking embedded source. New fits also record a versioned canonical source identity; substantive source changes remain incompatible.
- Read package revision provenance from the loaded package metadata rather than the caller's Git repository. Document a complete supplied-state example without a Stan toolchain and separate estimation setup; avoid irrelevant baseline-construction warnings.
- Estimated-fit counterfactuals now default to the fitted posterior demand state (`demand_anchoring = "latent_quality"`) in `simulate()`, `bayes_sim()`, and `posterior_policy_models()`. Reuse a `posterior_policy_draws()` plan to hold parameters, recovered conditional quality, and latent roles fixed across policies. Request `demand_anchoring = "observed"` explicitly to reproduce observed-share calibration.
- Preserve the economic quality-scale alias through selective posterior extraction so nested collapsed-quality recovery works with the total/fraction parameterization.
- Specified fits retain their supplied-parameter/calibrated-market default; they do not have an estimated quality posterior. The estimation model specification remains 14, and this simulation-default change does not invalidate compatible inference.
- Support native simultaneous auction/bargaining posterior states, including input Logit auctions through their cost-based value index. Smooth-cutoff Logit auctions still lack a valid latent value-index reconstruction and now fail explicitly; explicit observed calibration remains available for that historical route. Require the paired `antitrust >= 0.99.43.9000` sequential-auction state fix.

# antitrustBayes 0.3.0.9000

- Add a `calcPriceDelta` method for `BayesSim` objects that computes a per-draw Paasche (default) or Laspeyres price index by delegating each draw to `antitrust::calcPriceDelta` on that draw's terminal structural model, after requiring finite prices, nonnegative quantity weights, and a positive denominator. Invalid draws are recorded as `NA` with a reason rather than dropped. Supports `market`, `party`, `levels`, and a `posterior = TRUE` per-draw mode.

# antitrustBayes 0.3.0

- Make relative shares the specification-14 default for Logit/CES estimation and require refitting older model specifications.
- Validate two bounded relative-share known-truth fixtures and independent baseline/merger FOCs; these checks do not establish general repeated-sample coverage.
- Align posterior policy realization and installation requirements with the coordinated structural packages.

# antitrustBayes 0.2.0.9009

- Specification 14 makes relative shares the default for Logit and CES. Existing
  fits from earlier specifications must be refitted with `bayes_est()` before
  comparison or simulation; changing saved metadata cannot migrate the target.
  Use `share_basis = "absolute"` explicitly when refitting an absolute-share
  analysis, and record the chosen likelihood and priors with the new fit.
- Require the compatible `antitrust >= 0.99.42` and
  `coordination >= 0.0.0.9006` API stack; document CI's frozen source revisions.
- Add a separate, bounded specification-14 known-truth CmdStanR release gate for
  the current relative-share Logit panel and finite-noise CES panel. Retain all
  fits and failures, check structural recovery and active-parameter diagnostics,
  and independently reconstruct baseline and merger first-order conditions.
- Qualify `utils::tail()` in CmdStan diagnostics to remove the package-check NOTE.
