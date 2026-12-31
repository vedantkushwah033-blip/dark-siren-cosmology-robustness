# 08 — Exact enumeration assessment
## What exists
1. `v10_exact_fpc_total_variance_enumeration.py` (+ stored JSON; re-run by me, byte-identical; script sha prefix e801b3e05eed644b, output 7f359d4eb222d2b9): fixed frame {1,2,4,7,8,10}, M=6, S²=38/3, all 720 permutations; i.i.d. frames on {0,1,3} with probabilities (1/2,3/10,1/5), M=4, all 81 frames × 24 permutations; checks Theorems 1–2, nested identities and the total-variance identity in exact rational arithmetic.
2. `twophase_exact_check.py` (+ JSON; script a2ac7162947c991a, output dee198bf0d1fe5fa): N=6,M=4,n=2 and N=7,M=5,n=3; checks the three two-phase equations and their sum.

## What they validate — and do not
They validate **identities for sample means** on tiny frames. They do **not** validate: any statement about logistic coefficients, the sandwich, the penalised MAP, Hájek estimators with fitted weights, coverage probabilities, or larger populations. Agreement on 3 small examples is evidence of correct algebra, not a general proof (the general proofs are standard).

## Classification table
| Item | Exact identity | Exact enumeration | First-order approx | Monte Carlo | Unverified |
|---|---|---|---|---|---|
| Var of mean, SRSWOR | ✔ | ✔ (M=6) | | | |
| Nested covariance | ✔ | ✔ | | | |
| Regenerated total variance | ✔ | ✔ (M=4) | | | |
| Two-phase FPC | ✔ | ✔ (N=6,7) | | | |
| Var of logistic β̂ (E1) | | | ✔ Prop 5 | Exp A (not re-run) | variance-level convergence |
| Var of logistic β̂ (E2) | | | ✔ Lemma 4 (penalised) | Exp A (unpenalised) | penalised under SRSWOR |
| Hájek with fitted weights | | | ✔ Theorem 7 | none | everything empirical |
| Coverage of Wald intervals | closed-form (Gaussian) | | | Exp A | exact coverage |

## Oracle / plug-in / uncertainty-integrated comparison
Not performed anywhere (no exact or Monte Carlo comparison of oracle-π, plug-in π̂ and uncertainty-integrated weighting). What is held fixed/random would be: oracle — π known, only R random; plug-in — π̂ from validation sample (random) used as if exact; uncertainty-integrated — variance includes E_R[gᵀΣg] and the cross term.

## Proposed exact enumeration (not run)
For a frame of M=8 units, one binary feature and n=4 (70 samples), compute exactly: E and Var of the penalised MAP (always exists), the sandwich estimate averaged over samples, and exact coverage of Wald intervals. Cost: negligible (70 fits). This would be an *exact* check of Prop 5 at tiny n and a first test of the penalised-MAP claim. It needs approval under the "no new computations" rule I am following.
