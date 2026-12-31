# Phase 2 Report: Clustered-Design Failure and Repair Assessment

Date: 2026-12-31. All outputs in this directory are new Phase 2 outputs; the Phase 1 package is unchanged.

## 1. What failed in Phase 1, and why

Phase 1 stage V reported, at cluster size `m=4`, a diagonal variance ratio of `0.124` and coverage `0.775` for the finite-catalogue estimator. The mathematical reason is the omission of the within-cluster covariance terms of the Horvitz--Thompson variance (Theorem 4 / Proposition 5.1 in the Phase 1 proofs). For one-stage cluster sampling with equal cluster size `m` and intracluster correlation `rho`, the design effect on the catalogue component is

```
deff = 1 + (m - 1) * rho,
E[V_diag] / V_cat  ~=  1 / deff      (catalogue component only).
```

The total estimator variance is `V_cat + V_event`. Phase 1's `var_ratio` in `stage5_main.csv` divided the catalogue-variance estimate by the **total empirical variance of H_hat**, which includes the event-sampling variance. That is why the reported ratio is smaller than `1/deff`: at `m=4`, `rho=1` the Phase 1 table reports 0.124, while the catalogue-component diagonal ratio in the new nonlinear simulation is 0.19--0.20 (and total-variance ratio 0.11--0.12). Both comparisons are correct for their own denominators; the Phase 1 table simply conflates two quantities. The new report gives both.

The linear simulation confirms the design-effect formula directly. For MCAR sampling, the diagonal ratio averaged over sampling fractions is:

| m | rho=0.1 | 0.3 | 0.6 | 1.0 | 1/(1+(m-1)rho) at rho=1 |
|---|---|---|---|---|---|
| 2 | 0.920 | 0.771 | 0.615 | 0.510 | 0.50 |
| 4 | 0.741 | 0.553 | 0.353 | 0.244 | 0.25 |
| 8 | 0.547 | 0.333 | 0.201 | 0.127 | 0.125 |
| 16 | 0.432 | 0.177 | 0.106 | 0.061 | 0.0625 |

At `rho=0` the ratio is ~1.05 (finite-`M` noise), confirming that the failure is driven by intracluster correlation.

## 2. New simulations

### 2.1 Linear design-based simulation (`sim_cluster_linear.py`)

- 160 cells: `m in {2,4,8,16}`, `rho in {0,0.1,0.3,0.6,1.0}`, sampling fraction `f in {0.1,0.25,0.5,0.8}`, design `mcar` or `informative`; `M=400` clusters, `R=1000`.
- Estimators compared: diagonal HT, cluster-level HT with finite-population correction, cluster jackknife, cluster bootstrap.
- Results (`sim_cluster_linear_results.csv`):

| Design | mean ratio_diag | ratio_cluster | ratio_jk | ratio_boot | cov_z diag | cov_z cluster | cov_t cluster | cov_z jk | cov_z boot |
|---|---|---|---|---|---|---|---|---|---|
| MCAR | 0.549 | 1.011 | 1.011 | 0.977 | 0.772 | 0.941 | 0.951 | 0.941 | 0.929 |
| Informative | 0.372 | 0.999 | 1.289 | 1.308 | 0.643 | 0.804 | 0.808 | 0.876 | 0.869 |

Bias is < 0.002 in all cells. Under MCAR the cluster-robust HT and jackknife are calibrated (coverage 0.94--0.95); the bootstrap is slightly low (0.929) with `B=400`. Under informative unequal-probability selection, the point estimator remains design-unbiased, but every interval undercovers: cluster HT 0.80, jackknife 0.88, bootstrap 0.87. No validated interval repair is available there.

### 2.2 Nonlinear dark-siren cluster simulation (`sim_cluster_dark_siren.py`)

Uses the Phase 1 `core.py`, `H0=70`, `K=16`, `M=256` clusters, `n_e=300`, `R=60` replicates, `B=15`, `m_c=64` (`f=0.25`) and `f=0.50`, plus a mixed-cluster scenario. `ratio_to_catalogue_var` uses the catalogue variance as denominator; coverage is for the total estimator (catalogue + event). Results (`sim_cluster_dark_siren_results.json`):

| scenario | bias Hhat | ratio diag | ratio cluster | ratio jk | ratio boot | cov diag | cov cluster | cov jk | cov boot |
|---|---|---|---|---|---|---|---|---|---|
| m=2, f=.25, pure | +0.23 | 0.75 | 1.52 | 2.57 | 2.66 | 0.933 | 0.950 | 0.950 | 0.950 |
| m=4, f=.25, pure | +0.09 | 0.19 | 0.79 | 1.44 | 1.14 | 0.767 | 0.867 | 0.883 | 0.867 |
| m=8, f=.25, pure | -0.15 | 0.13 | 1.03 | 2.45 | 1.94 | 0.800 | 0.917 | 0.950 | 0.967 |
| m=16, f=.25, pure | +0.86 | 0.06 | 0.96 | 1.71 | 1.62 | 0.733 | 0.900 | 0.933 | 0.950 |
| m=8, f=.50, pure | +0.16 | 0.13 | 1.04 | 1.10 | 1.17 | 0.867 | 0.983 | 0.983 | 0.983 |
| m=8, f=.25, mixed | -0.02 | 0.24 | 1.53 | 1.63 | 1.80 | 0.883 | 0.967 | 0.967 | 0.983 |

The cluster jackknife had zero singular-failure rate. The `m=4` diagonal total-variance ratio is ~0.11--0.12, matching the Phase 1 failure once denominators are aligned. The cluster HT variance can be anti-conservative at small `m` (`0.79` at `m=4`) or conservative (`1.5` for mixed clusters); jackknife and bootstrap are conservative in these scenarios. All intervals are wide relative to the tiny bias; the key failure is variance underestimation, not bias.

## 3. Defensible conclusion and domain of validity

- **Accepted repair, with limits:** when clusters are sampled with known cluster inclusion probabilities, use the cluster-level Horvitz--Thompson variance (between-cluster variance with finite-population correction) or a cluster jackknife. It is design-based and removes the omitted-covariance bias under MCAR or ignorable cluster sampling.
- **Not repaired:** informative or unequal-probability cluster selection (coverage 0.80--0.88) has no validated interval repair here. Spatial/magnitude misspecification remains prior-package evidence only (stage VI, not rerun).
- **Do not claim:** a general cluster-robust method valid for arbitrary survey designs or non-ignorable selection.

These limits are now stated in the manuscript and in the final assessment.
