# 02 — Provenance and reproducibility audit

Date: 2026-12-26. Status: audit of what can and cannot be traced or
reproduced.

## 1. Source control and provenance

| Item | Value |
|---|---|
| Repository | `https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness.git` |
| Main clone | `dark-siren-cosmology-robustness/` |
| Main branch | `main` at `c0b2e83f` |
| Latest programme branch | `origin/research/three-journal-programme-20261222` at `4889b02db456a7ddf02f87c2cd0b49ae0f232f19` (2026-12-22) |
| Paper3-named branch | `origin/research/paper3-bayesian-missing-galaxies-20261205` at `1598fed9db35c1857395b95987f7be0dea73524e` (2026-12-06) |
| Audit worktree | `dark-siren-worktree-61e97a54/`, detached at `61e97a54ff679d741fc32812eac2d9829d20ad76` |
| Worktree status before audit | Clean |
| Worktree status now | Only untracked `programme_20261226/` and `__pycache__/` directories |
| Commits / merges / rebases / pushes | None |

The detached worktree was created so that new audit files do not touch any
existing branch. No tracked file was edited.

## 2. Provenance of Paper 3 originals

- Search scope: whole workspace, all Git refs and objects, all remote branch
  names, and file-name search for `p3_estimator_limits.py`.
- Result: no match for `p3_estimator_limits.py`,
  `MASTER_THREE_PAPER_COMPLETION`, or `FINAL_COMPLETION_20261224`.
- Conclusion: the original Paper 3 directory, manuscript, script, generators,
  raw outputs, configurations, seeds and reports are **absent**.
- The `origin/research/paper3-bayesian-missing-galaxies-20261205` branch is a
  different study (Lambda-completeness prior and binning sensitivity) and does
  not contain the estimated-inclusion-probability Paper 3.
- The reported original 75/4000 weak-overlap failure count is therefore
  **unverifiable**.

## 3. Existing-material caveats

1. **BMC-014 validation mismatch.** Prior work recorded a validation mismatch
   in BMC-014. It is not part of this audit's new evidence and must not be
   used to support Paper 3 claims.
2. **Branch-name collision.** The paper3-named branch is not the Paper 3 in
   this mission. Any future search must check content, not just branch names.
3. **Two different dark-siren likelihoods in the repo.**
   `shared_inclusion_likelihood.py` includes the selection-detection
   denominator and shared inclusion nodes; `cosmological_inference.py` builds
   a Gaussian mixture without that explicit denominator. The audit uses the
   first, because the mission concerns inclusion probabilities and selection
   normalisation. This difference must be disclosed in any write-up.
4. **Existing `research_completion/15_journal_readiness/`** covers FPC/Hájek
   estimated weights from a prior mission, not Paper 3. It is cited as
   internal prior material only.

## 4. Environment

- Python 3.15.2
- numpy 2.5.4
- scipy 1.18.1
- matplotlib 3.11.2
- Shell: Git Bash on Windows (POSIX syntax).
- Working directory for outputs: the detached worktree's
  `programme_20261226/PAPER3_FINAL_COMPLETION_20261226/`.

## 5. What is reproducible

| Item | Code | Seed | Deterministic? | Notes |
|---|---|---|---|---|
| Weak-overlap Monte Carlo | `scripts/weak_overlap_audit.py` | 2026122601 | Yes (numpy default_rng) | 4000 reps × 6 `pi_min`; exact formula checks included |
| Dark-siren pseudo-targets | `scripts/dark_siren_audit.py` | 2026122602 | Yes (deterministic quadrature) | Six scenarios |
| Dark-siren finite simulation | `scripts/dark_siren_audit.py --seed 2026122602 --r-cat 10 --m-event 20 --n-validation 2000 --n-parent 4000 --e-values 10 30 100 300` | 2026122602 | Yes | 6 scenarios × 10 catalogue draws × 20 event sets × 4 E; 60/60 fits ok; 271.5 s |
| Dark-siren summary | `scripts/analyse_dark_siren.py` | — | Yes | Reads `dark_siren_simulation.csv` |
| Cross-check | `scripts/crosscheck_dark_siren_targets.py` | — | Yes | Max abs diff 7.9e-05 |
| Mean-preserving counterexample | `scripts/counterexample_mean_vs_distribution.py` | — | Yes | Quadrature, max mean diff 5.6e-17 |
| Figures | `scripts/make_figures.py` | — | Yes | Reads result CSVs |

Environment differences (library versions, BLAS, platform) can change Monte
Carlo output in the last digits even with the same seed. The exact
empty-cell probabilities and deterministic pseudo-targets are stable checks.

## 6. What is not reproducible

- Any original Paper 3 result, including the 75/4000 weak-overlap count and
  any original dark-siren or weighted-mean tables. The code, seeds, and
  configurations are missing.
- Any original theorem proof. No original text is available.
- The original manuscript's prior-art review.

## 7. Data and output integrity

- All new outputs are in `results/` and `raw/`.
- `results/inventory_hashes.csv` contains SHA-256 hashes of the deliverables,
  scripts, results and figures, for future integrity checks.
- No original file was deleted or overwritten.
- The `__pycache__` directories are Python bytecode artefacts; they are not
  deliverables and can be removed without affecting results.

## 8. Compliance with mission constraints

| Constraint | Status |
|---|---|
| Work independently from available files, code, data and literature | Followed |
| Do not manufacture novelty | Followed; novelty marked not established |
| Document missing originals and preserve provenance | Followed (01, this file) |
| Do not silently substitute new simulations for missing originals | Followed; every new result is labelled independently |
| No branch changes, merges, rebases, force-pushes, deletions or commits | Followed |
| Report failed replications; no silent conditioning on success | Followed; p_success and failures reported |
| Predefine fallback rules | Followed; five rules fixed in code before the run |
| No claims that standard IPW limits are new theorems | Followed |
| No claims that synthetic evidence is observational validity | Followed |
| Final decision A/B/C | Followed; C NO-GO in 14 |
| No submission, journal communication, public upload, commit or push | Followed |
| Start with original file inventory | Followed (01) |
| No manuscript drafting after NO-GO | Followed (15) |
| Brief user-facing messages in simple English | Followed in the final report |
