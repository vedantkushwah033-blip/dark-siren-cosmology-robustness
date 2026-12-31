# FREEBUFF Dark-Siren Completion Package

Date: 2026-12-31. Verdict: **CONDITIONAL GO** (scientifically defensible methods/diagnostic paper; not a validated H0 measurement; conditions listed in `13_FINAL_ASSESSMENT/scientific_verdict.md`).

## Main findings

- Independent reproduction: PE self-pairing H0 = 65.6797; raw pair weighting = 113.1869; flat-prior pair weighting = 170.9076; event-level likelihood = 171.6239; host-z point estimate = 122.1188. All within 0.05 km/s/Mpc of the historical values.
- Discrepancy: Shapley attribution +48.67 (host z), +25.80 (pair distribution), +30.75 (flat weight), total +105.23; strong interactions; not a pure H0^k power tilt (exact flat/raw weight ratio H0/dL^3).
- Finite-catalogue variance persists at fixed N; diagonal HT correction fails under clustered sampling (variance ratio 0.124, coverage 0.775 at m=4); cluster jackknife approximately calibrated (ratio 0.916, coverage 0.925) for the tested design.
- Sharp contamination bounds on host-z median and implied H0 under unknown completeness; proof and simulation coverage 1.000.
- Real-data result H0 ~ 171 is a diagnostic of SDSS catalogue-selection sensitivity, not a measurement.

## Start here

- `00_PROJECT_STATUS/preflight_and_repository_audit.md`
- `13_FINAL_ASSESSMENT/scientific_verdict.md`
- `13_FINAL_ASSESSMENT/completion_dashboard.md`
- `09_MANUSCRIPT/main_manuscript.tex`
- `11_REPRODUCIBILITY_PACKAGE/README.md`
- `FINAL_HASHES.txt`

## Reproduce

```
python 02_INDEPENDENT_REPRODUCTION/independent_reproduce.py 01_DATA_PROVENANCE
python 03_H0_DISCREPANCY/decompose_shapley.py 01_DATA_PROVENANCE
python 05_MATHEMATICAL_RESULTS/partial_identification.py 01_DATA_PROVENANCE
python 07_REAL_DATA_ANALYSIS/real_data_diagnostics.py 01_DATA_PROVENANCE
python 09_MANUSCRIPT/generate_figures.py
python 11_REPRODUCIBILITY_PACKAGE/run_tests.py
```

All tests pass (9/9). The original repositories were not modified.
