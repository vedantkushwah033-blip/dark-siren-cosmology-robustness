# Paper 3 Final Execution and Recovery Report

## 1. Scope

Paper 3 concerns the dark-siren limiting score (conditional M-estimation) under weak overlap and trimming.

## 2. Recovery search

Exhaustive search of all Git refs/objects and worktrees saved to `results/p3_recovery_search.txt`. Results:
- No `p3_estimator_limits.py`.
- No original Paper 3 manuscript.
- No `75/4000` output data.
- No dangling Git objects containing these.
- Conclusion: original Paper 3 files and `75/4000` result are missing and unrecoverable from the current workspace.

Available preserved material: `dark-siren-worktree-61e97a54/programme_20261226/PAPER3_FINAL_COMPLETION_20261226/` (audit reports, CSVs, figures).

## 3. What was verified (from preserved audit)

- Limiting score is standard conditional M-estimation.
- Independent pseudo-targets agree with audit to ~0.0015.
- Continuous weak-overlap: failure rises 0 at alpha=0.25 to 0.479 at alpha=2.0; ESS falls 1201 to 117.
- No new doubly robust theorem found.
- Common-target and HT/Hájek scope analysis complete.

## 4. What is missing

- Original manuscript, script, seed, and `75/4000` output.
- General primitive uniform-convergence and uniqueness conditions for the limit.
- A validated nonlinear clustered-design variance estimator.

## 5. Decision

Paper 3 is not publishable standalone. It contributes verification material to a consolidated applied paper. Do not cite the missing `75/4000` result as reproduced. The new `81/4000` result is not a reproduction.