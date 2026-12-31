# Paper 1 Final Execution Report

## 1. Scope

Paper 1 concerns finite-catalogue dark-siren cosmology: estimator bias and variance under catalogue realisations and clustered host populations. This report records the new execution work in `three-paper-final-execution_20261229/`.

## 2. What was executed

- Cluster variance precision recheck with Wilson intervals and approximate log-ratio Monte Carlo intervals (`code/paper1_cluster_precision_review.py` → `results/paper1_cluster_precision_review.csv`, 18 rows).
- `N_p=400` bias decomposition into mean-allocation shift and nonlinear remainder (`results/paper1_np400_bias_decomposition.csv`, 12 rows).
- Real-data feasibility pilot using GW230529_181500 and SDSS DR18 (`code/fetch_real_catalogue.py`, `code/real_data_pilot.py`).

## 3. Key results

### Cluster variance (R=300/600, m=2/4/8 clusters)

| m | method | coverage | var ratio | ratio in nominal MC interval? |
|---|---|---|---|---|
| 2 | whole_block | 0.903 | 0.479 | no |
| 2 | cluster_jackknife | 0.933 | 0.892 | yes |
| 4 | whole_block | 0.903 | 0.502 | no |
| 4 | cluster_jackknife | 0.937 | 0.969 | yes |
| 8 | whole_block | 0.903 | 0.530 | no |
| 8 | cluster_jackknife | 0.947 | 1.092 | yes |

Whole-block clearly understates variance. Cluster jackknife ratios are within about 1.4 Monte Carlo standard errors of nominal. The prior "no reliable estimator across m" conclusion was too strong for these data.

### N_p=400 bias decomposition

- Fixed quota: total bias `-0.803 = -0.711 (mean allocation shift) + -0.091 (nonlinear remainder)`.
- Multinomial allocation: total bias `+0.230 = 0 (mean shift) + 0.230 (nonlinear remainder)`.
- The large fixed-quota bias is mostly deterministic allocation, not intrinsic nonlinearity.

## 4. Real-data pilot

See `P1_REAL_DATA_VALIDATION_REPORT.md`. Exploratory only; not observational validation.

## 5. Decision

Paper 1 is not a standalone theory paper. It supports a consolidated applied verification/cautionary paper. Blockers: no validated clustered variance estimator for general nonlinear designs; no observational validation.