# Paper 1 Mathematical Appendix

## 1. Definitions

- Parent population: N galaxies with attributes W_i.
- Catalogue: R_i in {0,1} inclusion indicators, pi_i = P(R_i=1 | W).
- Catalogue measure: q_hat (observed bin histogram).
- Estimator: H_hat solves mean score = 0.
- Catalogue-dependent limit: H*(q) solves population score = 0.

## 2. Key formulas

### Variance decomposition (Theorem 3)
Var(H_hat) = Var(H*) + E[Var(H_hat | catalogue)] + Var(b) + 2 Cov(H*, b)

### Linearised catalogue variance (Eq 2.2)
V_cat = (1/N^2) sum_{i:R_i=1} (1-pi_i) phi_i^2 / pi_i^2

### Cluster variance ratio
Var_ratio = V_estimated / V_empirical

## 3. Bias decomposition

Fixed-quota (N=400): -0.803 = -0.711 (mean allocation) + -0.091 (nonlinear)
Multinomial: +0.230 = 0 (mean allocation) + 0.230 (nonlinear)

## 4. Cluster results

| m | var_ratio | coverage | reps |
|---|---|---|---|
| 2 | 0.892 | 0.933 | 300 |
| 4 | 0.969 | 0.937 | 600 |
| 8 | 1.092 | 0.947 | 300 |

Whole-block: 0.479-0.530 (far below 1).

## 5. Proofs

All proofs are in finite-catalogue-research/06_COMPLETE_PROOFS.md. Key results:
- Theorem 1: fixed-catalogue convergence (standard Z-estimator)
- Theorem 3: exact variance decomposition (law of total variance)
- Theorem 4: design unbiasedness of diagonal HT (exact under independent Bernoulli)
- Proposition 5.1: cluster variance underestimation by factor ~m