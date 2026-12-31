# Simulation Report

Date: 2026-12-31. Code: `source_code/`. Results: `results/`. Configuration: `../01_DATA_PROVENANCE/configuration.json`.

## 1. What was run in this package

1. Experiment A (fixed catalogue, growing event count): re-run from copied source code with seed as in the original script. Output `results/A_fixed_catalogue.csv`. It matches the preserved `paper1-final-execution_20261229/results/A_fixed_catalogue.csv` bit-for-bit.
2. Experiment E (dependent designs: cluster SRS and stratified fixed-size): re-run from copied source code. Output `results/E_dependent_designs.csv`. It matches the preserved result bit-for-bit.
3. Stage V (clustered-design estimator comparison): re-run to completion from copied source code (elapsed 692.7 s) into `results/stage5_main.csv`, `results/stage5_cluster_size_sensitivity.csv`, `results/stage5_summary.json`. The rerun matches the preserved prior outputs (`../paper1-final-publication_20261229/results/stage5_*.csv`) to every printed digit.
4. Partial-identification coverage simulation: R = 2000; see `../05_MATHEMATICAL_RESULTS/partial_identification.json`; coverage 1.000.

## 2. Experiment A: fixed catalogue

N = 1600, pi = 0.4, H0 = 70, s_rel = 0.15, K = 32, R = 600.

| n_e | Var(H*) | mean V_event | mean V_cat | empirical Var(H_hat) | coverage event | coverage design |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 0.5833 | 13.18 | 1.23 | 12.69 | 0.935 | 0.950 |
| 300 | 0.5833 | 3.69 | 0.71 | 3.91 | 0.938 | 0.958 |
| 1000 | 0.5833 | 1.09 | 0.62 | 1.64 | 0.898 | 0.958 |
| 3000 | 0.5833 | 0.364 | 0.61 | 0.897 | 0.807 | 0.955 |

Interpretation: the catalogue variance (0.583) does not vanish as events increase; the event-only interval coverage collapses to 0.807 at n_e = 3000 while the design-corrected interval remains near 0.95. This supports Corollary 1.1 and Theorem 4.

## 3. Experiment E: dependent designs

N = 1600, n_e = 800, R = 500.

| Design | empirical Var | V_event | V_diag | V_correct | ratio diag/correct | coverage event | coverage diag | coverage correct |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| cluster SRS | 3.455 | 1.454 | 0.428 | 1.721 | 0.249 | 0.786 | 0.848 | 0.952 |
| stratified fixed size | 1.444 | 1.342 | 0.621 | 0.176 | 3.531 | 0.936 | 0.976 | 0.950 |

Interpretation: under cluster sampling the diagonal variance is about one quarter of the correct value and coverage drops to 0.848. Under stratified fixed-size sampling the diagonal estimator is conservative by 3.53x (coverage 0.976). This supports Proposition 5.1.

## 4. Stage V: clustered-design estimator comparison

The planned comparison uses M = 128 clusters, m_c = 64 selected clusters (pi = 0.5), n_e = 500, s_rel = 0.15, K = 32, R = 200 main reps (bootstrap B = 60), sensitivity R = 80 (B = 30), m in {2,4,8,16,32}. Methods: diagonal Bernoulli HT, whole-block FPC, cluster jackknife, cluster bootstrap with FPC, raw bootstrap.

Rerun results (m = 4, R = 200) from `results/stage5_main.csv` (identical to the preserved prior file):

| Method | var ratio | coverage |
|---|---:|---:|
| diagonal | 0.124 | 0.775 |
| whole_block | 0.503 | 0.900 |
| cluster_jackknife | 0.916 | 0.925 |
| cluster_bootstrap_fpc | 0.750 | 0.940 |
| cluster_bootstrap_raw | 1.499 | 0.965 |

Across sizes the rerun gives jackknife variance ratios 0.73-1.09, diagonal 0.01-0.22, and whole-block 0.39-0.56, same as the prior summary. Jackknife coverage is 0.875-0.963; diagonal coverage 0.638-0.813; whole-block coverage 0.838-0.925.

## 5. Negative and unfavourable findings retained

- The diagonal correction fails under clustering and under fixed-size stratified sampling (conservative in the latter).
- No variance estimator was validated across all clustered designs in the prior stage V; the jackknife was approximately calibrated for the tested one-stage equal-cluster design only.
- The Contamination bound simulation has coverage 1 by construction; it is a sharpness check, not an empirical test.
- The realistic mock in the prior finite-catalogue package had design-Hajek coverage 0.698; this is a prior negative result and is not hidden.

## 6. Monte Carlo uncertainty

- Experiment A: coverage MCSE about 0.008-0.016; Var(H_hat) MCSE shown in the CSV.
- Experiment E: coverage MCSE 0.0068-0.0161.
- Partial-identification simulation: coverage 1.0 with R = 2000, MCSE 0.
