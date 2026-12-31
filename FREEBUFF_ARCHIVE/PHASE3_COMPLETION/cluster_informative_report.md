# Phase 3 Report: Clustered-Design Limitations Under Informative Selection

Date: 2026-12-31. Script: `cluster_informative_study.py`; outputs: `cluster_informative_phase3_results.csv`, `cluster_informative_phase3_meta.json`, `cluster_informative_phase3_stdout.txt`.

## 1. Question

Phase 2 found that cluster-robust intervals undercover under informative unequal-probability cluster selection. Can a valid estimator and interval procedure be developed for that design?

## 2. Design tested

The exact Phase 2 informative linear design: `M=128` clusters of size `m`, `y_cj = a_c + e_cj`, `Var(a)=rho`, `Var(e)=1-rho`. Cluster selection is independent Bernoulli with known `pi_c = clip(normalised exp((ybar-mean)/sd) * 3 m_c, 0.02, 0.98)`, so selection is informative about the cluster mean. Cells: `m in {2,4,8}`, `rho in {0,0.3,0.6,1.0}`, `f in {0.25,0.5}` (24 cells), `R=500` replicates, `B=100` bootstrap resamples.

Methods: cluster HT with z and t intervals; delete-one cluster jackknife with z and t; naive cluster bootstrap normal and percentile; studentized bootstrap; Hajek ratio estimator for bias comparison.

## 3. Results

| Method | Mean coverage | Min | Max |
|---|---:|---:|---:|
| Cluster HT, z | 0.819 | 0.754 | 0.878 |
| Cluster HT, t | 0.823 | 0.760 | 0.880 |
| Cluster jackknife, z | 0.896 | 0.808 | 0.968 |
| Cluster jackknife, t | 0.899 | 0.810 | 0.970 |
| Cluster bootstrap, normal | 0.896 | 0.806 | 0.962 |
| Cluster bootstrap, percentile | 0.892 | 0.814 | 0.956 |
| Studentized bootstrap | 0.952 | 0.898 | 0.978 |

The HT point estimator has mean bias 0.001 (range -0.008 to 0.012); the HT variance estimator has mean ratio 0.991 (range 0.854 to 1.111), so the failure is the interval approximation under skewed weighted sums with small/unequal effective sample, not gross variance bias. The Hajek ratio estimator has slightly larger mean bias 0.015. Mean selected clusters range 62.6-94.5. The studentized bootstrap performs best on average (0.952) but still falls to 0.898 in a cell (m=2, rho=0, f=0.25) and below 0.95 in several cells.

## 4. Conclusion

No estimator/interval procedure tested is uniformly reliable across the informative design. The studentized bootstrap is a promising diagnostic but is not validated as a general repair. The paper therefore keeps the restriction: cluster HT/jackknife is supported only under MCAR or ignorable cluster sampling; informative unequal-probability selection remains an open limitation. No new general repair is claimed.

## 5. Reproducibility

Run `python FREEBUFF_DARK_SIREN_PHASE3/cluster_informative_study.py`. Seed 20270301; deterministic with NumPy. Runtime is short (vectorised linear simulation).
