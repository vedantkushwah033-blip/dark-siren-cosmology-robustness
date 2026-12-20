# Stage 7 — Exact-enumeration studies: independent execution and mathematical check

Environment: Python 3.13.18, numpy 2.5.3, scipy 1.18.1 (standard library only for the authors' scripts). Records: `research/fpc_audit/outputs/`.

## 7.1 Author's scripts (copies; originals untouched)
- `v10_exact_fpc_total_variance_enumeration.py` (98 lines): SRSWOR via prefixes of all M! permutations (M=6 fixed frame {1,2,4,7,8,10}; iid frames M=4 from a 3-point law), Fraction arithmetic.
- `twophase_exact_check.py` (28 lines): two-phase parent→frame→sample over all combinations (N=6,M=4,n=2 and N=7,M=5,n=3).
Re-run result: both scripts print all identities True; my output JSON files are **identical (parsed equality and SHA-256) to the stored outputs**: v10 → 7f359d4eb222d2b9…, two-phase → dee198bf0d1fe5fa…; script hashes e801b3e05eed644b… and a2ac7162947c991a… also match manuscript Table 14.
Checked values: fixed frame S²=38/3 (derived from Var(n=1)=(1−1/6)S²=95/9); variance by n = 95/9, 38/9, 19/9, 19/18, 19/45, 0 equal (1−n/M)S²/n exactly; iid frames total variance = σ²/n (129/100, 129/200, 43/100, 129/400); law of total variance holds; FPC applied to the total is **not** equal (False, as claimed); nested covariance = variance of the larger prefix and Corr²=n₁/n₂; two-phase: Var=(1−n/N)S_P²/n, E[cond var]=(1−n/M)S_P²/n, between=(1−M/N)S_P²/M, sum equals total; M-based FPC understates by 4/3 and 10/7.
## 7.2 Mathematical check
All identities re-derived by hand (Thm 1, 2, Prop 3; Stage report earlier). The two-phase marginal-SRSWOR argument: Pr(s=A)=C(N−n,M−n)/C(N,M)·1/C(M,n)=1/C(N,n) ✔ (uses C(N−n,M−n)C(N,n)=C(N,M)C(M,n)).
Limitation: enumeration proves the identities only for the specific small frames/laws; generality comes from the algebra.
## 7.3 Independent implementation (new, `s7_independent_enumeration_check.py`)
Different code (combinations not permutations, different frames/laws: fixed frame {0,3,3,5,11,12,20}, iid law on {−1,2,5} with probs (1/5,1/2,3/10), populations of size 8 with (M,n)∈{(5,2),(6,4),(7,3)}). Output: **ALL INDEPENDENT EXACT CHECKS PASS = True** (equalities in exact rational arithmetic). Note: my script does not re-test nested prefixes (the authors' script does).
Status: **VERIFIED (re-run, byte-identical; independently re-implemented).** Scope: sample means only; says nothing about the nonlinear estimator.
