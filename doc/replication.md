# Reproducing the banking exhibits

The package accompanies [mergerBayes](https://github.com/luciu5/mergerBayes/tree/ca3820039e63121473316b6f3a4e53a4d5263657).
The guides use the manuscript at commit `ca3820039e63121473316b6f3a4e53a4d5263657`.
Keep this reference fixed when comparing Tables 6, 7 and 10.

## Choose the evidence

| Task | Source | Interpretation |
|---|---|---|
| Learn the API | `antitrust::pnb`, supplied parameters | The paper’s 39-bank snapshot with illustrative demand parameters |
| Reproduce reported summaries | `inst/extdata/pnb-posterior.csv` | Saved model probabilities and price-index distributions from the paper |
| Reconstruct the banking application | `data/analysis/supreme_data_operating_v3.RData` in the paper checkout | Annual rates per dollar of total deposits and observed accounting margins |
| Estimate with current defaults | Specification 15 | New Gaussian relative-share fits separate demand shocks from measurement error |

The [reporting run](https://github.com/luciu5/mergerBayes/tree/ca3820039e63121473316b6f3a4e53a4d5263657/results/banking/banking_operating_v3_relative_spec14_20261030)
uses specification 14 with relative shares, combined residuals and observed-share
anchoring. Primary and secondary seeds were 19091 and 29091. The run status is
`passed_with_review`. The full-panel fits had divergences under both seeds.
Inspect the saved diagnostic review before using the results.

## Reconcile the shared snapshot

The [extraction script](https://github.com/oligopod/antitrust/blob/master/data-raw/pnb.R)
selects event 1 in 1960, checks the source file digest and sorts by deposits.
Join on `ownerPre` and `tophold`, not row numbers. All 39 IDs and deposit
totals agree with the previous Bayesian example. The old rates used time
and savings deposits as the denominator. The shared data use total deposits
for annual rates and divide the operating markdown level by that rate.
The historical 38-bank deterministic example omitted Delaware County
National Bank (312217). The shared snapshot includes its $71.872 million.
The outside option is a modeling choice and is absent from the data.

The frozen market-quality comparison's optional `bundled` input predates
this change. For that comparison alone, export the original file from
the antitrustBayes checkout with `git show 36214f2:data/pnb.rda > /tmp/pnb-old.rda`
and set `MQ_PNB_BUNDLED_FILE` to the exported path. The runner checks
its digest before loading it.

## Check the archived tables without sampling

Run from a clean antitrustBayes checkout. The script regenerates the bundled
CSV from the paper's four reporting tables and checks the model-weight and
variance identities. The final command shows any change.

```sh
git clone https://github.com/luciu5/mergerBayes.git ../mergerBayes
git -C ../mergerBayes checkout --detach ca3820039e63121473316b6f3a4e53a4d5263657
Rscript --vanilla doc/validation/merger_companion_exhibits.R ../mergerBayes
git diff --exit-code -- inst/extdata/pnb-posterior.csv
```

## Restore the pinned project environment

The [project lockfile](https://github.com/luciu5/mergerBayes/blob/ca3820039e63121473316b6f3a4e53a4d5263657/renv.lock)
records R 4.5.2 and these revisions. In the detached paper checkout use
`renv::restore(prompt = FALSE)` with renv installed. Avoid the project's
`session` command for a frozen replay because it updates package checkouts.

| Package | Version | Lockfile revision |
|---|---|---|
| antitrust | 0.99.43.9000 | `ed8be018714e12ca8b3b7de1b7e86d213c72bc06` |
| coordination | 0.1.0 | `c6263b03660042f9b4c4388893c9a019d713b278` |
| trade | 0.9.0 | `4ef0d7287b492216a94a3ed795f7fe8a7611ca2c` |
| antitrustBayes | 0.3.0.9002 | `d32a19c09d1975407765708f1a07fd39354b4f2a` |
| cmdstanr | 0.9.0.9002 | `55342f4f6c9300f9a47046f107b4db9b5e468aa6` |

The lockfile describes the project at that commit. The paper identifies
specification 14 with antitrustBayes 0.2.0.9009 or a compatible successor.
The lockfile alone cannot identify the exact installation used by every
historical run. For a new estimation, verify each run's provenance, kernels,
priors, inputs and draw plans against the archived configuration. Retain the
original software and sealed fits for an exact replay. Selecting
`share_residual_model = "combined"` and `demand_anchoring = "observed"`
in today's workflow illustrates the economic choices without guaranteeing
identical draws or evidence. Recompute evidence before changing model weights.
