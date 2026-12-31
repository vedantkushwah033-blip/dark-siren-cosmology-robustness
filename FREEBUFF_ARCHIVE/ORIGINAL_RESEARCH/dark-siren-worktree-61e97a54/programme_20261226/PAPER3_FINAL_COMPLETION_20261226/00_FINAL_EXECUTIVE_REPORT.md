# 00 — Final executive report: Paper 3 completion audit

Date: 2026-12-26. Decision: **C — NO-GO** (see 14).

## Bottom line

Paper 3, as proposed (a methods paper on estimated inclusion probabilities,
misspecification and weak overlap, with a dark-siren theorem and
application), is **not publishable and not submittable on the available
evidence**.

The original Paper 3 materials are missing. No original manuscript,
`p3_estimator_limits.py`, generators, outputs, configurations, seeds or
reports exist in the workspace, Git objects, or remote branch names. The
reported 75/4000 weak-overlap result cannot be verified.

The theory that can be reconstructed from the repository and standard
literature is standard IPW/M-estimation/survey theory. The nonlinear
dark-siren limit is the standard argmax theorem applied to the selected
likelihood. The strongest empirical evidence is a toy-model synthetic audit,
which does not establish real-catalogue or detector validity.

## Key findings

| Area | Finding | Evidence |
|---|---|---|
| Original files | All missing | 01, 02 |
| Original 75/4000 result | Unverifiable | 07, 11 |
| Scalar limits | Standard LLN/ratio results; correct specification sufficient but **not necessary** for Hájek | 04, 12 |
| Total-weight calibration | **Not sufficient** for Hájek parent recovery | 04, 12 |
| HT vs Hájek | Not interchangeable under scale error | 03, 12 |
| Dark-siren limit | Conditional argmax convergence to pseudo-target; not a new theorem | 05 |
| Dark-siren target | Not a weighted mean; mean-preserving perturbation shifts `H0*` by +0.086 at `eps=0.8` | 05, 12 |
| Misspecification distortion | Targets shift by +1.14 to +3.23 km/s/Mpc (true 70); S5 outcome-dependent +1.33 | 05, 11 |
| More events | Reduce variance, do not remove `O(1)` target distortion (S1 at E=300: 73.31 vs 70) | 05, 11 |
| Weak overlap (new design) | Saturated plug-in undefined in 81/4000 replications at `pi_min=0.01`; exact 0.01789; MC 0.02025 | 06, 07 |
| Very weak overlap | Catalogue has no low-stratum unit in 67% of replications at `pi_min=0.001` | 06, 07 |
| Conditioning on success | Hides bias: conditional HJ bias -1.89 at `pi_min=0.001` with p_success 0.78 | 07, 12 |
| Trimming | Changes the target: cap 50 gives bias -0.946 at baseline | 06, 07, 12 |
| Fallbacks | Define every estimate but leave bias -1.0 to -2.0 at `pi_min=0.001` | 06, 07, 12 |
| ESS diagnostic | Bimodal at weak overlap; high mean ESS is misleading | 06, 07, 12 |
| Cross-check | Independent dark-siren targets agree with repository `dsr_theory` to 7.9e-05 | 11 |
| Numerical check | Binned vs full-host log-likelihood max 0.0274 per event | 11 |
| Prior art | Standard IPW/M-estimation/survey theory covers the core; no new theorem found | 09 |

## What is missing

1. `MASTER_THREE_PAPER_COMPLETION/FINAL_COMPLETION_20261224/PAPER3/`.
2. Original manuscript and theorem/proof.
3. `p3_estimator_limits.py` and weak-overlap generators.
4. Raw outputs, configurations, seeds, reports behind the 75/4000 result.
5. A distinct theorem with primitive assumptions, uniqueness and rates.
6. Real or realistic detector/catalogue validation.
7. Full-text prior-art comparison for several key references.

## What may remain publishable

A short, honest **applied-methodology note** on target distortion and
weak-overlap failure in the repository's toy dark-siren model can be
considered, under the conditions in 14. It must be labelled as new
independent audit work, not a Paper 3 completion, must drop the theorem
claim, must correct the necessity claim, and must state that the evidence is
synthetic. No such note was drafted here.

## Deliverable map

| File | Content |
|---|---|
| `00_FINAL_EXECUTIVE_REPORT.md` | This summary |
| `01_COMPLETE_PAPER3_FILE_INVENTORY.md` | Missing originals, related repo material, new files |
| `02_PROVENANCE_AND_REPRODUCIBILITY_AUDIT.md` | Git state, environment, what is reproducible |
| `03_ESTIMAND_AND_TARGET_FRAMEWORK.md` | Targets, HT/Hájek limits, dark-siren target |
| `04_HT_HAJEK_AND_MISSPECIFICATION_DERIVATIONS.md` | Derivations, exact Hájek orthogonality condition |
| `05_NONLINEAR_DARK_SIREN_LIMITING_THEORY.md` | Conditional argmax theorem and recovery conditions |
| `06_WEAK_OVERLAP_THEORETICAL_ANALYSIS.md` | Positivity, moment threshold, exact failure formulas, trimming, ESS |
| `07_UNCONDITIONAL_FAILURE_AND_EMPTY_STRATUM_RESULTS.md` | Ten weak-overlap items with MC and exact values |
| `08_COMPETING_ESTIMATOR_COMPARISON.md` | Estimator table with explicit targets |
| `09_PRIOR_ART_AND_ORIGINALITY_MATRIX.md` | Literature matrix and originality answer |
| `10_CLAIM_TO_EVIDENCE_LEDGER.csv` | 29 claims with status and evidence |
| `11_INDEPENDENT_SIMULATION_REPRODUCIBILITY_REPORT.md` | New simulations, seeds, checks, limitations |
| `12_COUNTEREXAMPLES_AND_FAILURES.md` | Ten counterexamples and failures |
| `13_UNRESOLVED_MATHEMATICAL_QUESTIONS.md` | Open math, data and prior-art gaps |
| `14_FINAL_PUBLICATION_DECISION.md` | C — NO-GO rationale and fallback scope |
| `15_FINAL_MANUSCRIPT_STATUS.md` | No manuscript; gates and conditions |

## Process statement

- No commit, merge, rebase, push, branch change, submission, journal
  communication or upload was made.
- The audit ran in the detached worktree `dark-siren-worktree-61e97a54` at
  commit `61e97a54`; only new untracked files were added.
- No manuscript `.docx` or `.tex` was produced because the decision is
  NO-GO and the manuscript gate failed (15).
- New simulations are independent audit evidence, not a reproduction of the
  missing Paper 3 outputs.
