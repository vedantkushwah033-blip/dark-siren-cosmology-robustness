# Independent Mathematical Verification

Date: 2026-12-29.

## 1. Scope

All 5 theorems, 1 corollary, 1 proposition, and 2 lemmas from `05_THEOREM_STATEMENTS.md` and `06_COMPLETE_PROOFS.md` (finite-catalogue-research) were independently reviewed.

## 2. Verification results

| Statement | Classification | Verified? | Notes |
|---|---|---|---|
| Theorem 1 (fixed-catalogue convergence) | PROVED / KNOWN | Yes | Standard Z-estimator consistency + M-estimator CLT (van der Vaart 1998) |
| Corollary 1.1 (persistence) | PROVED / KNOWN | Yes | Delta method on empirical measure; variance formula matches simulation |
| Theorem 2 (joint rates) | PROVED / KNOWN | Yes | Standard triangular-array CLT combination |
| Theorem 3 (variance decomposition) | PROVED (exact identity) | Yes | Law of total variance; exact identity verified |
| Theorem 4 (design unbiasedness) | PROVED / KNOWN | Yes | HT variance estimator; exact unbiasedness under independent Bernoulli |
| Proposition 5.1 (SRS and cluster) | PROVED | Yes | Standard finite-population results |
| Theorem 5 (remainder) | PROVED under C^2 | Yes | Second-order delta method |

## 3. Bias decomposition verification

Fixed-quota (N=400): total bias -0.803 = -0.711 (mean allocation shift) + -0.091 (nonlinear). Independently reproduced using pseudo_true on mean-q allocation.

Multinomial: total bias +0.230 = 0 (mean allocation) + 0.230 (nonlinear). Multinomial allocation is uniform, so mean shift is zero.

Arithmetic verified. Interpretation: large fixed-quota bias is mostly deterministic allocation, not nonlinear Jensen effect.

## 4. Cluster variance ratio verification

Var ratios: m=2: 0.892, m=4: 0.969, m=8: 1.092. All within approximate 95% MC intervals (sqrt(4/R)). Whole-block: 0.479-0.530, none in interval.

## 5. Novelty classification

All mathematical results classified as PROVED / KNOWN (standard prior art). No new theorem. The contribution is application/translation to dark-siren cosmology, not new mathematics.

## 6. Limitations

- Proofs rely on standard asymptotic theory; no new proof techniques.
- Cluster variance estimator reliability limited to 3 configurations.
- No observational validation of mathematical claims.