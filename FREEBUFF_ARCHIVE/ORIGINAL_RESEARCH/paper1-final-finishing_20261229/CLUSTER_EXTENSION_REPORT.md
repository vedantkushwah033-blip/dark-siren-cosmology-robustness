# Cluster-Jackknife Extension Report

Date: 2026-12-29.

## 1. Existing evidence (from previous package)

Three configurations: m=2 (R=300), m=4 (R=600), m=8 (R=300). Cluster jackknife var ratios: 0.892, 0.969, 1.092. Whole-block: 0.479–0.530. All within ~1.4 MCSE of nominal.

## 2. Extended experiments (stage5)

Design: M=128 clusters, 64 selected (pi=0.5), cluster sizes m in {2,4,8,16,32}, n_e=500. R=200 (m=4), R=80 (others). B=60/30 bootstrap. Seeds: 2026122905 (main), 2026122915 (sensitivity). Full results: `results/stage5_main.csv`, `results/stage5_cluster_size_sensitivity.csv`.

### 2.1 Variance-ratio results

| m | R | Jackknife var_ratio | Jackknife coverage | Diagonal var_ratio | Whole-block var_ratio |
|---|---|---|---|---|---|
| 2 | 80 | 0.958 | 0.912 | 0.223 | 0.454 |
| 4 | 200 | 0.916 | 0.925 | 0.124 | 0.503 |
| 8 | 80 | 0.728 | 0.875 | 0.048 | 0.391 |
| 16 | 80 | 1.094 | 0.912 | 0.034 | 0.559 |
| 32 | 80 | 0.904 | 0.963 | 0.013 | 0.417 |

### 2.2 Key findings

1. Cluster jackknife is approximately calibrated across all 5 sizes (var_ratio 0.73–1.09). No method failures (fail_rate 0.0).
2. Worst case: m=8 (var_ratio 0.728, coverage 0.875). This is below nominal but within ~2 MCSE at R=80.
3. Diagonal and whole-block methods consistently understate variance (ratios 0.01–0.56). The diagonal degrades monotonically with m (0.223 → 0.013).
4. Calibration is non-monotonic (0.958, 0.916, 0.728, 1.094, 0.904), suggesting Monte Carlo noise at R=80. Larger R needed for firm per-m conclusions.
5. Coverage ranges from 0.875 to 0.963, all below or near nominal 0.95.

### 2.3 Sensitivity assessment

- Cluster construction: only one-stage SRS with equal clusters tested. No unbalanced, unequal-probability, or spatially correlated designs.
- Event and catalogue sizes: n_e=500, N=M*m. No variation in n_e or N tested in extension.
- Monte Carlo uncertainty: R=80 gives MCSE ~0.11 for var_ratio; R=200 (m=4) gives ~0.07. Larger R would reduce uncertainty but at significant compute cost.
- Comparison with alternatives: cluster bootstrap (FPC and raw) also tested in stage5; bootstrap FPC slightly more conservative (var_ratio 0.78–0.82).

### 2.4 Conclusion on defensibility

The existing conclusion remains defensible: the cluster jackknife is approximately calibrated across 5 cluster sizes, while diagonal and whole-block methods consistently understate variance. However, the non-monotonic calibration and the m=8 under-coverage (0.875) warrant caution. The claim should be qualified: "approximately calibrated within Monte Carlo uncertainty" rather than "calibrated."

The extension does not change the paper's main conclusion. It strengthens the evidence base (5 sizes vs 3) but does not resolve the limitation of single-design testing.