# Mathematical Appendix

## 1. Model

Parent population: N galaxies with attributes W_i. Catalogue: R_i in {0,1} inclusion indicators, pi_i = P(R_i=1 | W). Catalogue measure q_hat (observed bin histogram). Estimator H_hat solves mean score = 0. Catalogue-dependent limit H*(q) solves population score = 0.

## 2. Key formulas

### Variance decomposition (Theorem 3)
Var(H_hat) = Var(H*) + E[Var(H_hat | catalogue)] + Var(b) + 2 Cov(H*, b)

where H* = H*(catalogue) is the catalogue-dependent limit, b is the finite-event bias.

### Linearised catalogue variance (HT, Eq 2.2)
V_cat = (1/N^2) sum_{i: R_i=1} (1 - pi_i) phi_i^2 / pi_i^2

where phi_i is the influence function of the estimator with respect to catalogue inclusion.

### Cluster variance (Proposition 5.1)
For one-stage cluster sampling with M clusters of size m, selecting m_c clusters:
V_cl = (M^2 / N^2) * (1 - m_c/M) * S^2_C / m_c
where S^2_C = sample variance of cluster-level influence sums.

### Bias decomposition
Fixed-quota (N=400, K=32): total bias -0.803 = -0.711 (mean allocation shift) + -0.091 (nonlinear remainder).
Multinomial: total +0.230 = 0 (mean allocation) + 0.230 (nonlinear remainder).

## 3. Theorem audit

| Theorem | Statement | Classification | Verified? |
|---|---|---|---|
| T1 | Fixed-catalogue convergence (H_hat -> H*(catalogue) as n_e -> inf) | Standard Z-estimator consistency (van der Vaart 1998) | Yes |
| Cor 1.1 | Persistence: Var(H*) > 0 does not vanish with more events | Delta method on empirical measure | Yes |
| T2 | Joint rates: catalogue variance O(1/N), event variance O(1/n_e) | Standard triangular-array CLT | Yes |
| T3 | Variance decomposition (exact identity) | Law of total variance | Yes (exact) |
| T4 | Design unbiasedness of diagonal HT under independent Bernoulli | Horvitz-Thompson (1952) | Yes (exact) |
| Prop 5.1 | Cluster variance underestimation by factor ~m under diagonal formula | Standard finite-population sampling | Yes |
| T5 | Remainder bound (second-order delta method) | Taylor expansion under C^2 | Yes |

All five are standard results applied to this setting. No new theorem is claimed.

## 4. Cluster results (extended, stage5)

| m | R | Jackknife var_ratio | Jackknife coverage | Diagonal var_ratio | Whole-block var_ratio |
|---|---|---|---|---|---|
| 2 | 80 | 0.958 | 0.912 | 0.223 | 0.454 |
| 4 | 200 | 0.916 | 0.925 | 0.124 | 0.503 |
| 8 | 80 | 0.728 | 0.875 | 0.048 | 0.391 |
| 16 | 80 | 1.094 | 0.912 | 0.034 | 0.559 |
| 32 | 80 | 0.904 | 0.963 | 0.013 | 0.417 |

## 5. Bias decomposition (verified)

Fixed-quota (N=400): total -0.803 = -0.711 (mean allocation) + -0.091 (nonlinear).
Multinomial: total +0.230 = 0 (mean allocation) + 0.230 (nonlinear).

Arithmetic independently verified from code. The fixed-quota bias is dominated by the deterministic mean-allocation shift (first bins receive extra galaxies when N mod K != 0), not by the nonlinear Jensen effect.

## 6. Proofs

Full proofs in `finite-catalogue-research/06_COMPLETE_PROOFS.md`. Key steps:
- T1: standard Z-estimator consistency under i.i.d. event sampling with fixed catalogue.
- T3: law of total variance applied to H_hat = H* + (H_hat - H*).
- T4: HT linearization; exact unbiasedness under independent Bernoulli with known pi.
- Prop 5.1: diagonal formula ignores cluster-level correlation; underestimation factor ~m.