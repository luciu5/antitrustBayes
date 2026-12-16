# Does better share fit improve merger predictions?

On December 15, 2026, we replayed the six [November 9 known-truth fits](residual_model_integration_results.md)
with their saved policy draws. Separating period demand shocks from measurement
error reduced merger prediction error for both Logit examples. For CES, the
answer depended on whose prices we measured and which basket we used.

## Absolute errors in the predicted price change

Each entry is the mean absolute error in percentage points, from `combined`
to `demand_shock`. Within each market-year we first average the 100 predicted
changes, then take the absolute difference from the true change. Each
market-year receives equal weight within its fixture.

| Fixture | Market Paasche | Merging parties Paasche | Market Laspeyres | Market Fisher |
| --- | ---: | ---: | ---: | ---: |
| Input Logit snapshot (1) | 0.230 → 0.077 | 0.515 → 0.202 | 0.255 → 0.083 | 0.243 → 0.080 |
| Input Logit history (4) | 0.309 → 0.171 | 0.468 → 0.279 | 0.377 → 0.209 | 0.343 → 0.190 |
| Output CES panel (6) | 0.539 → 0.533 | 0.635 → 0.705 | 0.660 → 0.741 | 0.599 → 0.636 |

**Snapshot.** The true market Paasche effect was −0.737%. The two posterior
means were −0.967% and −0.814%. The new model predicted the effect more
accurately even though its mean absolute error for true baseline firm shares
rose from 0.972 to 1.279 percentage points in the original experiment.

**History.** The new model reduced market Paasche error in all four years
and party error in three. The final year accounted for much of the gain.
Against a true market change of −2.485%, the posterior mean moved from
−1.747% to −2.079%.

**CES.** Mean absolute error for observed baseline shares fell from 1.817
to 0.249 percentage points in the original experiment. Yet the new model
improved each Paasche measure in only three of six market-years. In market
2 in 2001, the parties' true price increase was 9.304%. The predicted increase
fell from 8.678% to 7.668%. This loss helped outweigh gains in other cells.

The central 95% draw intervals included truth in 10 of 11 market-years for
the original market Paasche index and all 11 for the new one. Both models'
party intervals included all 11 true changes. These are descriptive counts
from three fixed datasets with shared posterior parameters across periods.
They cannot establish repeated-sample coverage, identify the variance split,
or settle prior sensitivity or conduct selection. The small CES market
difference is especially sensitive to the choice of index and the finite
draw sample.

See the [paired comparison](merger_recovery_comparison.csv) and
[market-year estimates](merger_recovery_units.csv) for means, medians,
intervals, signed errors (posterior mean minus truth) and denominators.
A negative change in the input markets means a lower rate paid to suppliers.

## Economic and numerical checks

The merger transfers both products of firm b to firm a, with no efficiencies.
Both models impose Bertrand competition. Each posterior draw retains its
economic demand state through the pre- and post-merger equilibria. This is a
package validation exercise. The mergerBayes paper conditions its counterfactuals
on observed shares.

For each of the 11 markets and years, the [runner](merger_recovery.R) passes
the frozen generator's inside demand parameters to `antitrust::specify()`.
The seventh reference product becomes the outside option at price one.
The six-product baseline reproduces noiseless prices, shares and marginal
costs to within 5 × 10⁻¹⁶. The largest absolute first-order condition residual
in the [truth equilibria](merger_recovery_truth.csv) was 5.13 × 10⁻⁹ or less.
The generator's economic demand shocks remain in the primitive utilities.
Measurement error and margin observation noise do not enter the truth solve.

Paasche values the post-merger quantities at post- and pre-merger prices.
The party basket restricts both sums to the four merging products. Laspeyres
uses pre-merger quantities. Fisher takes the geometric mean of the two gross
market indices. All indices use quantity weights, including CES. These
definitions match the original policy report.

All [2,200 requested rows](merger_recovery_checks.csv) passed the independent
pre/post first-order conditions and unchanged-ownership checks. The largest
absolute posterior residual was below 1.12 × 10⁻⁸, and all no-op price errors
were zero. Across 8,800 index comparisons the largest absolute difference
from the original archived result was below 4.54 × 10⁻¹³ in fractional units.
The acceptance threshold was 10⁻⁶. The upstream constructor issued its
non-BLP share notices on the truth models. Independent share checks passed.

## Reproduction

The replay reads the original local archive under
`.scratch/residual_model_integration_20261109`. It verifies the manifest,
fixture, fit, data, prior, kernel, policy record and draw-plan identities,
including the posterior row numbers, before scoring. The historical reporting
failures and repairs remain recorded in the November report. Each execution
requires a fresh output directory. From the repository root, select a
compatible R library and run

```sh
Rscript --vanilla doc/validation/merger_recovery.R .scratch/merger-recovery-new
```

The local replay used R 4.6.2, antitrust 1.0.1 (`517dc7ddeb08`),
coordination 0.1.1 (`13c524151f4d`), CmdStanR 0.9.0.9002 and posterior 1.7.0.
It used one worker, preserved the original 100 draw indices per fit and
performed no sampling or evidence estimation. The archive is required for
replay. The compact tables can be read without it.

## Implementation and downstream verification

The first development-source suite passed 8,681 expectations, with six existing
warnings and 17 skips. The installed package passed `R CMD check --no-manual`
with 8,436 passing expectations, six warnings and 36 skips. Independent
review then identified two additional cases. A numeric NaN could become
a literal owner name, and an empty solver return could leave a missing
failure record. Both new tests failed before correction. The focused
simulation checks passed after correction. The two complete replays produced
byte-identical draw tables and summaries. Raw outputs and verification logs
are in `.scratch/merger-recovery-20261215/`.

The four-guide companion build passed `R CMD check --no-manual --no-tests`,
including examples and vignette rebuilding. The README quick-start test
passed. All seven optional banking estimation calls reached the mocked
compilation boundary. The PNB units clarification was checked separately
against the bundled data, generated help and rerendered starter guide.

Using the companion build with the local mergerBayes checkout (base
`ca3820039e63`, existing local edits), both `test_banking_observed_replay.R`
and `test_policy_observed_state.R` passed. The test processes verified the
loaded namespace path before and after execution. This exercised seven
banking games, eight synthetic games, fixed roles, observed-share policies,
the merger and tariff calculations, and missing-artifact safeguards with
small fixtures. The shared paper installation remained unchanged.

Separately, `code/paper.R check config/paper.example.R` with targets
`banking` and `synthetic-validation` confirmed the selected saved results.
All 1,600 synthetic comparisons had paired policies, with 115 flagged for
diagnostic review. The banking aggregate retained its panel divergence
flags. No new paper estimates, manuscript render or full replication were
attempted.
