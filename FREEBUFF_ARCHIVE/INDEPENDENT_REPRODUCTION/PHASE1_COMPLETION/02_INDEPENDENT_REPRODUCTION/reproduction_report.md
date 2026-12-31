# Independent Reproduction Report

Date: 2026-12-31. Script: `independent_reproduce.py`. Outputs: `independent_reproduction.json`, `independent_reproduction_stdout.txt`.

## 1. Method

Fresh code written for this mission reads the byte-identical preserved data and re-implements the documented low-z estimator. It does not import any prior analysis module.

- Sky weights: 0.05 deg RA/Dec histogram of the 4,186 PE samples, Gaussian smoothing sigma = 2 bins, bilinear interpolation at galaxy positions, multiplied by cos(dec), normalised.
- Pair estimator: every PE distance sample paired with every SDSS spectroscopic host; H0 = c z_host / dL.
- Raw pair weight: sky weight only. Flat-prior pair weight: sky weight times H0 / dL^3.
- Event-level likelihood: L(H) = mean_i [ q(H dL_i / c) * (H/c) / dL_i^2 ] with q(z) from a 60-bin sky-weighted host histogram on [0.005, 0.13]; flat prior on H0; grid 20-240 in steps of 1.

## 2. Reproduction table

| Quantity | Historical | Independent | Difference | Tolerance | Verdict |
|---|---:|---:|---:|---:|---|
| PE self-pairing H0 median | 65.68 | 65.6797 | 0.0003 | 0.05 | Reproduced |
| Raw pair weighting (host z, no Jacobian) | 113.19 | 113.1869 | 0.0031 | 0.05 | Reproduced |
| Flat-prior pair weighting | 170.91 | 170.9076 | 0.0024 | 0.05 | Reproduced |
| Event-level likelihood | 171.62 | 171.6239 | 0.0039 | 0.05 | Reproduced |
| Host z point estimate + median dL | 122.12 | 122.1188 | 0.0012 | 0.05 | Reproduced |
| Host/PE median-redshift ratio | 1.8593 | 1.859307 | 0.000007 | 0.001 | Reproduced |

Tolerance is an absolute 0.05 km/s/Mpc on a 2 km/s/Mpc histogram grid (that is 0.025 of one bin). All differences are below 0.004.

## 3. Posterior summary (independent)

| Estimator | mean | sd | p2.5 | p16 | median | p84 | p97.5 |
|---|---:|---:|---:|---:|---:|---:|---:|
| PE self-pairing | 65.6876 | 0.6549 | 64.48 | 64.99 | 65.6797 | 66.39 | 66.94 |
| Raw pair weighting | - | - | 42.22 | 74.10 | 113.1869 | 167.68 | 220.47 |
| Flat-prior pair weighting | - | - | 72.33 | 116.39 | 170.9076 | 217.49 | 235.62 |
| Event-level likelihood | - | - | 72.88 | 116.98 | 171.6239 | 218.35 | 236.57 |

The PE self-pairing posterior is narrow because both z_pe and dL come from the same posterior sample; it is not an independent measurement and the spread understates physical uncertainty.

## 4. Alternative implementation check

Replacing the host histogram q(z) by a weighted Gaussian KDE (Scott bandwidth) gives event-level H0 median 171.6042, p16 116.61, p84 218.18. Difference from the histogram likelihood: 0.020 km/s/Mpc. The H0 ~ 171 conclusion does not depend on the density estimator.

## 5. Convergence and sensitivity notes

- H0 grid is 1 km/s/Mpc; medians are quantile-interpolated. Grid resolution changes the median by less than the 0.05 tolerance.
- The flat-pair median is near the upper grid edge in mode terms (the histogram modes at 215-235), so the upper credible interval is affected by the support cut. Lower quantiles are stable.
- No sampling is used for the pair estimator; it is a deterministic weighted histogram over 12.2M in-range pairs.
- Monte Carlo uncertainty is not relevant to the pair medians; it is relevant to the bootstrap of the catalogue (prior package reported bootstrap SD of weighted median z; not re-run here).

## 6. Commands

```
python 02_INDEPENDENT_REPRODUCTION/independent_reproduce.py ../paper1-final-execution_20261229/results
python 11_REPRODUCIBILITY_PACKAGE/run_tests.py
```

## 7. Verdict

All three historical H0 estimates reproduce independently. The values are numerically correct implementations of the stated estimators. Reproduction does not validate them as cosmological measurements: the estimator specification is the scientific issue, addressed in `03_H0_DISCREPANCY/`.
