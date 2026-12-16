# How much does the measurement prior change merger forecasts?

On December 15, 2026, we varied the median of the measurement-error SD
prior for the three Bertrand demand-shock fits in the
[merger recovery study](merger_recovery_20261215.md). In the two Logit
examples the demand-shock model remained more accurate than the combined
model across the central range. In CES, the small market-wide advantage
at the default prior disappeared at both nearby medians. The combined
model remained more accurate for the merging parties in CES.

## Error against the known merger effect

The entries are mean absolute errors in percentage points, with equal
weight per market-year. The combined model has no measurement prior.
For the other columns the prior on log measurement SD has standard
deviation 0.5. The generating measurement SD is 0.10.

| Fixture and Paasche basket | Combined | Median 0.075 | Median 0.10 (default) | Median 0.15 |
| --- | ---: | ---: | ---: | ---: |
| Logit snapshot, market | 0.230 | 0.056 | 0.077 | 0.086 |
| Logit snapshot, parties | 0.515 | 0.151 | 0.202 | 0.229 |
| Logit history, market | 0.309 | 0.175 | 0.171 | 0.169 |
| Logit history, parties | 0.468 | 0.292 | 0.279 | 0.266 |
| CES panel, market | 0.539 | 0.553 | 0.533 | 0.570 |
| CES panel, parties | 0.635 | 0.736 | 0.705 | 0.760 |

**Snapshot.** Raising the prior median from 0.075 to 0.15 moved the
posterior mean measurement share of transitory variance from 7.5% to
18.7%. The predicted market decline rose from 0.793% to 0.823%, against a
true decline of 0.737%. The direction of the change in absolute error
relative to the default survived dropping each chain in turn. One
realization cannot establish that a smaller prior median is preferable.

**History.** The same prior change shifted the estimated measurement
fraction from 12.6% to 26.4%. The predicted market decline averaged
1.860% and 1.862% respectively. Individual year effects moved by up to
0.060 percentage points from the default. Aggregation masks some of the
sensitivity.

**CES.** At a median of 0.15, individual market-year predictions moved
by up to 0.165 percentage points for the market and 0.194 for the parties.
The market MAE rose by 0.037 points relative to the default. Omitting one
chain at a time gave changes ranging from −0.045 to +0.096 points. With just
100 policy draws per fit, this exercise cannot reliably rank the CES priors.

## Method and limits

The [runner](measurement_prior_sensitivity.R) verifies the original fixture,
fit, data, prior, Stan source, plan and policy seals. It matches each selected
measurement SD and policy row to its original posterior draw. The same
posterior draw supplies all its market-years. No models were refitted and
no new equilibrium solves were needed.

Let \(x=\log(\sigma_{measurement})\) and let \(m\) denote the proposed
prior median. Up to a common normalizing constant, the ratio of the two
Normal prior densities is

\[
w(x;m) \propto \exp\{ x\log(m/0.10)/0.5^2 \}.
\]

The likelihood, other priors and conditional law of the economic state
given the sampled parameters are unchanged. Normalize the ratios over
the 2,000 posterior draws for parameters and separately over the 100
archived policy draws for effects. The measurement fraction is the
posterior mean of measurement variance divided by the sum of measurement
and period-demand variances, evaluated draw by draw. For each market-year
compute the weighted mean policy effect before scoring absolute error.

The [weight diagnostics](measurement_prior_weights.csv) report
\(1/\sum_i w_i^2\) for normalized weights. This describes concentration
only and does not adjust for Markov chain dependence. The exploratory flag
marks fewer than 400 effective weights among 2,000 fit draws, fewer than
40 among 100 policy draws, or any policy weight above 10%. The middle
three priors all cleared these screens. The 0.05 stress check failed the
screen for every fixture. At 0.20 only the history cleared it. The
[complete results](measurement_prior_effects.csv) retain these cases,
Laspeyres and Fisher cross-checks, and paired leave-one-chain-out ranges.
Those ranges are influence diagnostics, not probability intervals.

The first reporting attempt hit a duplicated column name during the
baseline cross-check. Selecting the reference MAE explicitly resolved it.
At the default prior all 12 baseline MAEs matched the previous replay.
A separate calculation using the linear tilt above and original CmdStan
chain CSVs reproduced 450 numeric results to within 4 × 10⁻¹².
Only Bertrand has matched saved fits here. Conduct probabilities remain
unassessed because they require comparable evidence from competing games.
No production prior or paper estimate changed.

To reproduce with a compatible library and the November 9 archive, run
from the package root with a fresh output directory.

```sh
Rscript --vanilla doc/validation/measurement_prior_sensitivity.R .scratch/merger-recovery-prior-new
```

The local run and manifest are under
`.scratch/merger-recovery-prior-20261215/run2/`.
