# Simulation Report

Date: 2026-12-29. All results traceable to machine-readable CSVs in `results/`.

## 1. Simulation framework

Model: parent population of N galaxies in K=32 equal-probability redshift bins (Z = 0.5 * Beta(2,5)). Catalogue: survey inclusion with probabilities pi_i (Bernoulli, fixed-size, stratified, cluster, unequal). Events: host bin ~ p, datum D ~ Normal(d_j, (0.15 d_j)^2). Estimator solves mean score = 0. H0 = 70, relative noise 0.15. Quadrature: 32-point Gauss-Hermite for population integrals.

Software: Python 3.15.2, numpy 2.5.4, scipy 1.18.1. Random seeds documented per experiment.

## 2. Experiments

### Experiment A — Fixed catalogue, growing events (R=600, N=1600, pi=0.4)
- Var(H*) ~ 0.58 constant across n_e.
- Event variance falls 13.2 (n_e=100) to 0.36 (n_e=3000).
- Design-based correction: coverage ~0.93-0.95. Diagonal underestimates under clustering.

### Experiment B — Growing populations (R=400, N=1000/2000/4000)
- Empirical Var(Hhat) decreases with N; N*Var ~ constant.
- Finite-population correction (FPC) improves coverage.

### Experiment B2 — Superpopulation parent (R=4000, N=1600, ne=800)
- FPC vs no-FPC coverage comparison. FPC coverage higher.

### Experiment C — Completeness (R=800, pi=0.1-1.0)
- Lower pi increases Var(H*). At pi=1.0, no catalogue variance.
- Coverage design ~0.93-0.95 for pi >= 0.2.

### Experiment D — Unequal probabilities (R=500, N=1600)
- Variants: raw event only, raw design known-pi, Hajek design known-pi, Hajek design const-pi, Hajek design est-pi.
- Hajek with known pi gives best coverage. Estimated pi degrades slightly.

### Experiment E — Clustered designs (R=500, N=1600, ne=800)
- Stratified: diagonal var ratio 0.236, coverage 0.77-0.90 vs 0.95 nominal.
- Cluster: diagonal var ratio 0.065, coverage 0.77-0.90. Cluster jackknife corrects to ~0.95.
- Whole-block understates variance (ratio 0.48-0.53).

### Experiment G — Nonlinearity (R=600)
- Fixed-quota bias: total -0.803 = -0.711 (mean allocation) + -0.091 (nonlinear).
- Multinomial bias: +0.230 = 0 + 0.230.
- Nonlinear remainder is small relative to mean-shift for fixed-quota.

### Experiment H — Realistic mock (R=400, N=4000, ne=600)
- Variants: naive_raw, design_hajek, bright_cut_naive.
- Design Hajek coverage ~0.698; empirical var 107 vs estimated 41 (underestimation).
- Bright cut degrades coverage.

## 3. Cluster-jackknife extension (new, stage5)

New simulation: M=128 clusters, 64 selected (pi=0.5), cluster sizes m in {2,4,8,16,32}, n_e=500, R=200 (m=4) / R=80 (others), B=60/30 bootstrap. Seeds: 2026122905 (main), 2026122915 (sensitivity).

Cluster jackknife var_ratio (mean estimated / empirical variance):

| m | R | Jackknife var_ratio | Jackknife coverage | Diagonal var_ratio | Whole-block var_ratio |
|---|---|---|---|---|---|
| 2 | 80 | 0.958 | 0.912 | 0.223 | 0.454 |
| 4 | 200 | 0.916 | 0.925 | 0.124 | 0.503 |
| 8 | 80 | 0.728 | 0.875 | 0.048 | 0.391 |
| 16 | 80 | 1.094 | 0.912 | 0.034 | 0.559 |
| 32 | 80 | 0.904 | 0.963 | 0.013 | 0.417 |

Findings:
- Cluster jackknife is approximately calibrated across 5 cluster sizes (var_ratio 0.73-1.09), with the worst case at m=8 (0.728, coverage 0.875).
- Diagonal and whole-block methods consistently understate variance (ratios 0.01-0.56).
- No method failures in the jackknife (fail_rate 0.0).
- Calibration degrades at larger cluster sizes (m=8) but recovers at m=16-32. This non-monotonic behaviour suggests Monte Carlo noise (R=80) and warrants larger R for firm conclusions.

## 4. Key claims supported

1. Finite-catalogue variance persists as n_e grows (Experiment A).
2. Design-based correction works under independent Bernoulli (Experiments A, B, C).
3. Diagonal correction fails under clustering (Experiments E, H, stage5).
4. Cluster jackknife approximately corrects under clustering (stage5, 5 sizes).
5. Whole-block method should not be used for clustered designs (stage5).
6. Fixed-quota bias dominated by deterministic allocation, not nonlinearity (Experiment G).

## 5. Random seeds and reproducibility

- Experiment A: seed 1001. B: 2002. B2: 2202. C: 3003. D: 4004. E: 5005/5105. G: 7007/7707. H: 8008/8808.
- Stage5: seed 2026122905 (main), 2026122915 (sensitivity).
- All scripts in `code/`. Results in `results/`. CSV outputs machine-readable.

## 6. Limitations

- Cluster jackknife tested at 5 sizes (m=2,4,8,16,32) but only one design (one-stage cluster SRS, M=128, equal cluster sizes, constant influence within cluster).
- No unbalanced clusters, unequal probabilities, spatial correlation, or multi-stage designs.
- R=80 for sensitivity configs gives MCSE ~0.11 for var_ratio; larger R needed for firm conclusions at individual m.
- No independent replication by a second team.
- Simulations use a toy model (K=32 bins, Gaussian noise, no cosmology). Not a full dark-siren likelihood.