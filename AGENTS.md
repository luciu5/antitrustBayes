# Working in antitrustBayes

## Start with the current task

- Routine implementation may be performed directly on `main`, the maintained default branch. The `refactor` migration is integrated; do not recreate that branch. Start any necessary isolated task branch from `main`.

- Read [the documentation index](doc/README.md), then only the topic documents
  needed for the requested change. It owns the current operational agenda;
  historical plans and session checkpoints are evidence, not instructions to resume.
- Check `git status --short` before editing and preserve unrelated work.
- Use `DESCRIPTION`, current R/Stan source, help pages, and tests to establish
  implemented behavior. Use dated result reports for executed evidence. A proposed
  interface or a passing algebra check does not establish statistical recovery.
- Update the index when a task changes a recorded status or validation route;
  link detailed evidence rather than copying it into another status document.

## Repository and package boundaries

- `R/` owns estimation, posterior reconstruction, evidence, and policy draw plans;
  `inst/stan/` owns the four Stan kernels; `man/` contains generated help.
- `tests/testthat/` holds routine regressions. `doc/` contains mathematical
  contracts, research runners, compact evidence, and historical checkpoints.
- `antitrust` owns structural models and common counterfactual machinery;
  `coordination` supplies fringe/Stackelberg models. Do not duplicate their
  equilibrium solvers here or add a dependency on downstream applications.
- Read dependency minima in `DESCRIPTION` and the development pin in
  `.github/workflows/qa.yml`; an installed package can differ from this checkout.
  Select a compatible R library explicitly before running integration checks.

## Choose proportionate verification

- Run commands from the repository root. Use `testthat::test_local(filter = ...)`
  for development-source checks of the behavior changed; see the index for
  commands and dependency preflight. Run the ordinary suite for broad changes.
- Keep opt-in Stan sampling, fixture checks, known-truth recovery, and large
  research benchmarks separate. Do not run HMC for documentation-only edits.
- The enterprise 124-task runner is archived RStan infrastructure; use the
  current CmdStanR validation entrypoint, and do not treat fixture checks as HMC.
- New tests should detect a named economic, numerical, API, or downstream failure.
  Prefer independent identities and small fixtures over implementation mirrors.

## Preserve scientific and execution evidence

- Keep demand/supply equations, likelihoods, priors, pooling, role support,
  normalization, and solver/sampler settings fixed during performance work
  unless the task explicitly changes them. Label separate experiments.
- Preserve failed/incomplete fits and unavailable evidence. Do not normalize
  model probabilities over successful positive-prior candidates only.
- Reuse compatible saved fits and fixed posterior draw plans when valid;
  verify source, prior, data, and draw provenance before avoiding a refit.
- Save long-run scripts, manifests, and completed-fit checkpoints in durable
  ignored workspace locations. `/tmp` session paths in old reports may be gone.
  Track compact evidence and reports, not raw fits, libraries, or native objects.
- Leave historical result bodies intact when clarifying status; use dated
  banners and links. Do not infer completion from an old running-session log.

## oligopod dependency versioning

- When a change to `antitrust` affects its public interface or behavior that
  downstream packages rely on, increment its development version in
  `DESCRIPTION` in the same commit. Reusing a version can cause R-universe
  to install a stale binary that still satisfies the version requirement.
- For each affected package, set the minimum `antitrust` version in
  `DESCRIPTION` to the first version that provides the required behavior.
  Keep applicable `Remotes`, installer requirements, and QA pins aligned
  with the tested dependency revisions.
- Before interpreting integration failures, verify the installed version,
  library path, and source revision or build provenance. Rebuild stale
  dependencies and rerun the affected checks before changing model code
  or test tolerances.

## Shared ioverse practices

### Issues and review

- Use [oligopod/ioverse issues](https://github.com/oligopod/ioverse/issues)
  for cross-package work, unresolved model limitations and decisions that
  future maintainers will need. Search first. Link the affected repositories,
  reproducer or evidence, decision rationale and completion criteria.
  Record the resolving commit and checks on the issue.
- Routine documentation, maintenance and straightforward fixes may go
  directly to the maintained branch. For substantive changes to equilibrium
  solvers, welfare calculations, estimation, mathematical derivations or
  shared APIs, use a short-lived branch and a pull request, even for a
  small diff. Link related issues with the full repository and issue number.
- Before merging those changes, have an independent AI reviewer examine
  the diff, assumptions, equations, edge cases and downstream effects.
  Ask for an independent calculation or counterexample where feasible.
  Record findings, responses and test evidence in the pull request.
  Resolve material findings and verify relevant checks before merging.

### Scientific checks

- Add a permanent regression test for every confirmed economic bug.
  Reproduce the failure before the fix and demonstrate the corrected
  result against an independent identity, benchmark or invariant. Put
  package-specific tests in the owning repository and cross-package
  scenarios in ioverse. Report what ran, including skips and limitations.
- Use low-resource antitrustBayes checks by default. Prefer small fixtures,
  supplied parameters and fixed draws. Match draws by ID across scenarios.
  Reserve Stan compilation, sampling and expensive recovery experiments
  for explicitly requested work or designated extended runs.

### Coordinated publication

- For changes spanning dependent packages, prepare reviewed candidates
  without merging directly into branches tracked by R-universe. Follow the
  [staged publication procedure](https://github.com/oligopod/ioverse/blob/main/ci/release/README.md).
  Review the final candidate SHAs before promotion. Candidate uploads use
  `push_coordinated_release.py --push`. Default-branch promotion uses
  `publish_universe.py --check-remote` followed by `--publish` in ioverse.
- Let each stage verify upstream versions, commit IDs and platform checks.
  Stop on failure and resume with the same reviewed inputs. Do not bypass
  these checks with simultaneous default-branch pushes. Verify published
  archives against the release manifest. Defer GitHub Releases until CRAN
  publication.
