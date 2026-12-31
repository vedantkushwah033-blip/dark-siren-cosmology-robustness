# Supplementary Material

## S1. H0 pilot details

The exploratory pilot uses GW230529_181500 PE samples (4,186) and SDSS DR18 spectroscopic galaxies (3,154) in a 99% sky box. The H0 posterior uses a low-redshift Euclidean approximation (H0 = c z / dL) and an approximate flat-H0 prior correction. SDSS spectroscopic incompleteness is not corrected.

Key results:
- Flat-prior pair weighting: H0 median = 170.9 (90% CI 116-217).
- Raw-pair weighting: H0 median = 113.2.
- PE redshift self-pairing: H0 median = 65.7.
- Host weighted median z = 0.0829; PE median z = 0.0446.

This is an exploratory feasibility demonstration, not a validated H0 measurement.

## S2. Controlled diagnostic tests

| Test | Change | H0 median |
|---|---|---|
| A (baseline) | Flat-prior, all hosts | 170.9 |
| B | 90% sky region | 171.2 |
| C | 50% sky region | 170.5 |
| D | Uniform weights | 169.8 |
| E | PE redshift self-pairing | 65.7 |
| H | Bright hosts (r < 17) | 165.9 |
| I | Faint hosts (r >= 17) | 172.9 |

## S3. Numerical decomposition

| Component | H0 median | Delta |
|---|---|---|
| PE self-pairing (baseline) | 65.7 | — |
| Host z with median dL (point) | 122.1 | +56.4 |
| Raw pair weighting | 113.2 | -8.9 |
| Flat-prior pair weighting | 170.9 | +57.7 |
| Flat-prior uniform weights | 169.8 | -1.1 |

Total shift: +105.2.

## S4. Event-level likelihood

Proper hierarchical likelihood L(H0) = integral p(dL|data) p(dL|H0) ddL gives H0 median = 171.6. Confirms the heuristic result is not a coding error.

## S5. Cluster simulation details

Design: M=128 clusters, 64 selected (pi=0.5), cluster sizes m in {2,4,8,16,32}, n_e=500, R=200 (m=4) / R=80 (others), B=60/30 bootstrap. Seeds: 2026122905 (main), 2026122915 (sensitivity). Full results in results/stage5_*.csv.

## S6. Bias decomposition

Fixed-quota (N=400): total -0.803 = -0.711 (mean allocation) + -0.091 (nonlinear).
Multinomial: total +0.230 = 0 + 0.230.

## S7. Reproducibility

All scripts in code/. Data preserved in results/. Seeds documented in REPRODUCIBILITY_README.md. Hashes in FINAL_HASHES.txt.