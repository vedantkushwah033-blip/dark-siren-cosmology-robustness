# Paper 1 Cluster Variance Final Results

Source: `results/paper1_cluster_precision_review.csv` (18 rows), R=300 or 600 Monte Carlo replicates.

## 1. Coverage (nominal 0.95)

| m | method | R | coverage | Wilson 95% CI | MC SE | z vs 0.95 |
|---|---|---|---|---|---|---|
| 2 | diagonal | 300 | 0.837 | [0.791, 0.874] | 0.021 | -5.31 |
| 2 | whole_block | 300 | 0.903 | [0.865, 0.932] | 0.017 | -2.74 |
| 2 | cluster_jackknife | 300 | 0.933 | [0.899, 0.956] | 0.014 | -1.16 |
| 2 | cluster_bootstrap_fpc | 300 | 0.937 | [0.903, 0.959] | 0.014 | -0.95 |
| 2 | cluster_bootstrap_raw | 300 | 0.983 | [0.962, 0.993] | 0.007 | 4.51 |
| 4 | diagonal | 600 | 0.770 | [0.735, 0.802] | 0.017 | -10.48 |
| 4 | whole_block | 600 | 0.903 | [0.877, 0.924] | 0.012 | -3.87 |
| 4 | cluster_jackknife | 600 | 0.937 | [0.914, 0.954] | 0.010 | -1.34 |
| 4 | cluster_bootstrap_fpc | 600 | 0.942 | [0.920, 0.958] | 0.010 | -0.87 |
| 4 | cluster_bootstrap_raw | 600 | 0.972 | [0.955, 0.982] | 0.007 | 3.20 |
| 8 | diagonal | 300 | 0.737 | [0.684, 0.783] | 0.025 | -8.39 |
| 8 | whole_block | 300 | 0.903 | [0.865, 0.932] | 0.017 | -2.74 |
| 8 | cluster_jackknife | 300 | 0.947 | [0.915, 0.967] | 0.013 | -0.26 |
| 8 | cluster_bootstrap_fpc | 300 | 0.937 | [0.903, 0.959] | 0.014 | -0.95 |
| 8 | cluster_bootstrap_raw | 300 | 0.983 | [0.962, 0.993] | 0.007 | 4.51 |

## 2. Variance ratio vs nominal (1.0)

| m | method | var ratio | approx 95% MC interval | in interval? |
|---|---|---|---|---|
| 2 | whole_block | 0.479 | [0.382, 0.601] | no |
| 2 | cluster_jackknife | 0.892 | [0.711, 1.118] | yes |
| 4 | whole_block | 0.502 | [0.428, 0.589] | no |
| 4 | cluster_jackknife | 0.969 | [0.826, 1.137] | yes |
| 8 | whole_block | 0.530 | [0.423, 0.665] | no |
| 8 | cluster_jackknife | 1.092 | [0.870, 1.369] | yes |

## 3. Conclusion

Whole-block clearly understates variance (ratio 0.48–0.53). Cluster jackknife ratios (0.892, 0.969, 1.092) are within about 1.4 Monte Carlo standard errors of nominal. The prior "no reliable estimator across m" conclusion was too strong for these data. Cluster jackknife is the best of the tested methods on this evidence, but it has not been validated for general nonlinear designs or real data.