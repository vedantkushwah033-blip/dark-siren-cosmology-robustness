# 01 — Complete Paper 3 file inventory

Date: 2026-12-26. Status: inventory of original material, related repository
material, and new audit files.

## 1. Bottom line

**No original Paper 3 material was found.** The paths named in the mission
do not exist in the local workspace, in any Git ref or object, or in any
remote branch name. There is no original manuscript, no
`p3_estimator_limits.py`, no generator, no raw output, no configuration, no
seed and no report for Paper 3.

Original material status: **MISSING**. Treat as unrecoverable from the
available project until the author supplies it.

## 2. Exact paths requested by the mission

| Requested path | Found? | Evidence |
|---|---|---|
| `MASTER_THREE_PAPER_COMPLETION/FINAL_COMPLETION_20261224/PAPER3/` (workspace root) | No | `ls -d` returns "No such file or directory" |
| `dark-siren-cosmology-robustness/MASTER_THREE_PAPER_COMPLETION/` | No | `ls -d` returns "No such file or directory" |
| `p3_estimator_limits.py` anywhere in workspace | No | `find . -maxdepth 6 -iname p3_estimator_limits.py` returned nothing |
| Any of the above in Git history/objects | No | `git rev-list --all --objects \| grep -iE 'p3_estimator_limits\|MASTER_THREE_PAPER_COMPLETION\|FINAL_COMPLETION_20261224'` returned no lines |
| Any remote branch with these names | No | remote branch list contains only the branches below |

The earlier searches covered the whole workspace, all Git refs/objects in
the clone, and remote branch names. No match was found.

## 3. Git state used for this audit

- Clone: `dark-siren-cosmology-robustness/`, remote
  `https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness.git`.
- Main checkout: branch `main` at `c0b2e83f` (current), with
  `origin/research/three-journal-programme-20261222` at
  `4889b02db456a7ddf02f87c2cd0b49ae0f232f19` (2026-12-22) and
  `origin/research/paper3-bayesian-missing-galaxies-20261205` at
  `1598fed9db35c1857395b95987f7be0dea73524e` (2026-12-06).
- Audit worktree: detached at `61e97a54` in
  `dark-siren-worktree-61e97a54/`.
- `git status --short` in the worktree shows only untracked
  `programme_20261226/` and `__pycache__/` directories. No tracked file is
  modified. No commit, merge, rebase or push was done.

## 4. Related but different material that does exist

These files are real repository content. They are not Paper 3 originals.

| Path / ref | Content | Relevance to Paper 3 | Difference from Paper 3 |
|---|---|---|---|
| `research_completion/15_journal_readiness/` | Prior internal audit of FPC/Hájek estimated-weight variance and journal readiness | Covers weighted-mean estimated-weight issues | Not the Paper 3 manuscript; no dark-siren pseudo-target; no `p3_estimator_limits.py` |
| `research/project_completion/scripts/dsr_theory.py` | Dark-siren expected log-likelihood and truth definitions | Used for independent cross-check (max diff 7.9e-05) | A truth/likelihood module, not Paper 3's audit script |
| `research/project_completion/scripts/pseudo_true_h0_bias.py` | Pseudo-true H0 bias script from a prior mission | Related target-distortion concept | Different mission and code; not Paper 3 |
| `research/project_completion/scripts/d3_finite_validation_mc.py` | Finite validation Monte Carlo | Related validation estimation | Not Paper 3 |
| `src/dark_siren_robustness/shared_inclusion_likelihood.py` | Selected likelihood with detection denominator and shared inclusion nodes | The likelihood audited in 05 | Production code module, not `PAPER3/` |
| `src/dark_siren_robustness/generative_selection.py` | Toy DGP truth definitions | The toy model audited in 05/11 | Production code module |
| `src/dark_siren_robustness/cosmological_inference.py` | Distance-grid posterior path | Background | Uses a Gaussian-mixture likelihood without the explicit detection denominator; different from `shared_inclusion_likelihood.py` |
| `origin/research/paper3-bayesian-missing-galaxies-20261205` (`1598fed9`) | "Archive Paper 3 Lambda-completeness prior and binning sensitivity" | A different Paper 3: shared-latent Bayesian missing galaxies | Not the estimated-inclusion-probability Paper 3 in this mission |
| `origin/research/three-journal-programme-20261222` (`4889b02d`) | Phase 20 three-programme reconnaissance and verdicts, including `docs/fpc_audit` etc. | Programme context | Not Paper 3 originals; `docs/fpc_audit` lives on this branch, not in the detached worktree |
| BMC modules and branch material in repo | Various robustness modules | Background | No Paper 3 path match |

Caveat noted in prior work: the BMC-014 validation mismatch and the
branch-name overlap ("paper3") can create a false impression that Paper 3
exists. The paper3-named branch is a different study (Lambda-completeness
prior and binning sensitivity), not the estimated-inclusion-probability
manuscript.

## 5. New audit files created in this mission

All are under `dark-siren-worktree-61e97a54/programme_20261226/PAPER3_FINAL_COMPLETION_20261226/`.
They are untracked; nothing was committed.

### 5.1 Deliverables

| File | Purpose |
|---|---|
| `00_FINAL_EXECUTIVE_REPORT.md` | Overall bottom line and deliverable map |
| `01_COMPLETE_PAPER3_FILE_INVENTORY.md` | This inventory |
| `02_PROVENANCE_AND_REPRODUCIBILITY_AUDIT.md` | Provenance and environment audit |
| `03_ESTIMAND_AND_TARGET_FRAMEWORK.md` | Targets and estimands |
| `04_HT_HAJEK_AND_MISSPECIFICATION_DERIVATIONS.md` | Scalar derivations and counterexamples |
| `05_NONLINEAR_DARK_SIREN_LIMITING_THEORY.md` | Conditional nonlinear limit and target recovery |
| `06_WEAK_OVERLAP_THEORETICAL_ANALYSIS.md` | Weak-overlap theory and exact failure formulas |
| `07_UNCONDITIONAL_FAILURE_AND_EMPTY_STRATUM_RESULTS.md` | Ten weak-overlap failure items, MC and exact |
| `08_COMPETING_ESTIMATOR_COMPARISON.md` | Method comparison with explicit targets |
| `09_PRIOR_ART_AND_ORIGINALITY_MATRIX.md` | Literature matrix with reading levels |
| `10_CLAIM_TO_EVIDENCE_LEDGER.csv` | 29 claims, status and evidence |
| `11_INDEPENDENT_SIMULATION_REPRODUCIBILITY_REPORT.md` | New simulation report and checks |
| `12_COUNTEREXAMPLES_AND_FAILURES.md` | Ten counterexamples and failures |
| `13_UNRESOLVED_MATHEMATICAL_QUESTIONS.md` | Open mathematical and data gaps |
| `14_FINAL_PUBLICATION_DECISION.md` | Decision C — NO-GO and fallback scope |
| `15_FINAL_MANUSCRIPT_STATUS.md` | No manuscript; gates and conditions |

### 5.2 Scripts

| File | Purpose |
|---|---|
| `scripts/weak_overlap_audit.py` | Independent four-stratum weak-overlap Monte Carlo and exact checks |
| `scripts/dark_siren_audit.py` | Deterministic pseudo-targets and finite dark-siren simulation |
| `scripts/analyse_dark_siren.py` | Builds `results/dark_siren_summary.csv` from replicates |
| `scripts/crosscheck_dark_siren_targets.py` | Cross-check against repository `dsr_theory` |
| `scripts/counterexample_mean_vs_distribution.py` | Mean-preserving perturbation counterexample |
| `scripts/make_figures.py` | Creates the three figures |

### 5.3 Results, raw data, figures

| Path | Content |
|---|---|
| `results/weak_overlap_grid.csv` | 66 method × `pi_min` summary rows with bias, variance, RMSE, MCSE |
| `results/weak_overlap_events.csv` | MC and exact empty-stratum / undefined plug-in probabilities |
| `results/weak_overlap_trimming_sim.csv` | Monte Carlo trimming caps |
| `results/weak_overlap_trimming_analytic.csv` | Population trimming target and bias |
| `results/weak_overlap_ess.csv` | Kish ESS distributions |
| `results/weak_overlap_summary.json` | Weak-overlap metadata |
| `results/dark_siren_pseudo_targets.csv` / `.json` | Six scenario pseudo-targets |
| `results/dark_siren_simulation.csv` | Replicate-level H0 estimates |
| `results/dark_siren_fits.csv` | Fit status and coefficients for all 60 fits |
| `results/dark_siren_summary.csv` | Per-scenario/per-E means, SD, cluster MCSE, ESS |
| `results/dark_siren_crosscheck.csv` | Repository cross-check differences |
| `results/dark_siren_numerical_check.json` | Binned vs full-host log-likelihood differences |
| `results/dark_siren_metadata.json` | Dark-siren run configuration |
| `results/dark_siren_run.log` | Dark-siren run log (271.5 s) |
| `results/counterexample_mean_vs_distribution.json` | Mean-preserving perturbation output |
| `results/inventory_hashes.csv` | SHA-256 manifest of audit deliverables and outputs |
| `raw/weak_overlap_replicates.npz` | Replicate arrays for `pi_min = 0.01` and `0.001` |
| `figures/weak_overlap_failure_and_rmse.png` | Failure probability and RMSE by `pi_min` |
| `figures/weak_overlap_trimming_bias.png` | Trimming bias curve |
| `figures/dark_siren_convergence.png` | Mean H0 vs E with pseudo-targets and true H0 |

## 6. Missing original items — explicit list

1. `MASTER_THREE_PAPER_COMPLETION/FINAL_COMPLETION_20261224/PAPER3/` directory.
2. Original Paper 3 manuscript (any format).
3. `p3_estimator_limits.py`.
4. Generators / simulation scripts for the weak-overlap experiment.
5. Raw weak-overlap outputs, including the data behind the reported 75/4000.
6. Configuration files and seeds.
7. Any original reports, figures, tables, or prior-art notes.
8. Any original theorem statement or proof.

## 7. Preservation statement

The original repository, branches and commits were not modified. The audit
ran in a detached worktree. New files are untracked and are labelled as
independent audit material. No original Paper 3 file was fabricated,
overwritten, or silently substituted. Where the original evidence is absent,
the audit says so and uses new independent designs with new seeds, labelled
as not a reproduction.
