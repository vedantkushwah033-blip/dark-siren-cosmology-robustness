# Simulation Evidence

All scripts and outputs are in `FREEBUFF_DARK_SIREN_PHASE2/` and `FREEBUFF_DARK_SIREN_PHASE3/`.

## 1. Linear cluster simulation (Phase 2)

- 160 cells: `M=128`, `m in {2,4,16}`, `rho in {0,0.1,0.3,0.6,1.0}`, `f in {0.1,0.25,0.5,0.75}`, `R=1000`.
- MCAR: mean diagonal/cluster variance ratio 0.549; coverage 0.772 vs 0.941 for cluster HT.
- At `rho=1`, the diagonal ratio matches `1/(1+(m-1)rho)`.

## 2. Nonlinear dark-siren cluster simulation (Phase 2)

- 6 scenarios, `R=60`, `N=2000`, `H0=70`, `M=250` clusters.
- At `m=4`: diagonal catalogue variance ratio 0.195 with total coverage 0.767; cluster HT coverage 0.867; jackknife 0.883.
- Across scenarios, jackknife has zero failures; cluster HT and jackknife coverage is 0.867-0.983.

## 3. Informative selection simulation (Phase 2 and Phase 3)

Phase 2 (R=3000, B=100) found HT coverage 0.804, jackknife 0.876, bootstrap 0.869 under informative cluster selection, despite unbiased points.

Phase 3 extends this to 24 cells (`m in {2,4,8}`, `rho in {0,0.3,0.6,1.0}`, `f in {0.25,0.5}`, R=500, B=100):

| Method | Mean coverage | Range |
|---|---:|---:|
| Cluster HT z | 0.819 | 0.754-0.878 |
| Cluster HT t | 0.823 | 0.760-0.880 |
| Jackknife z | 0.896 | 0.808-0.968 |
| Jackknife t | 0.899 | 0.810-0.970 |
| Bootstrap normal | 0.896 | 0.806-0.962 |
| Bootstrap percentile | 0.892 | 0.814-0.956 |
| Studentized bootstrap | 0.952 | 0.898-0.978 |

The HT estimator mean bias is 0.001 and its variance estimator mean ratio is 0.991. The failure is interval calibration under informative selection, not a mean bias. No tested method is uniformly nominal; the paper claims no general repair.

## 4. Completeness and weighting sensitivity

- Phase 2 aggregate SDSS counts: raw spectroscopic/photometric ratios 0.63 (r=15), 0.76 (r=17), 0.68 (r=17.5), 0.36 (r=18.5); lower at z-restricted cuts.
- Contamination bounds at fixed dL: uniform delta=0.05 gives [111.8, 126.8]; delta=0.20 gives [103.8, 128.3]; delta=0.50 gives [78.9, 128.9]. Host weighting `sky x flux^2` shifts the zero-contamination value to 91.4.
