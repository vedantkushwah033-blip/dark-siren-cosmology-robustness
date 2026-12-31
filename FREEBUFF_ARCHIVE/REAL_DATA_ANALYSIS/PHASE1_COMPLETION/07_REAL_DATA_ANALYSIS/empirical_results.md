# Real-Data Analysis: Empirical Results and Limits

Date: 2026-12-31. Data: GW230529 PE samples + SDSS DR18 spectroscopic hosts. Scripts: `../02_INDEPENDENT_REPRODUCTION/independent_reproduce.py`, `real_data_diagnostics.py`.

## 1. Raw data summary

- GW230529 PE samples: 4,186. PE median redshift 0.04461. Median luminosity distance 203.62 Mpc.
- SDSS DR18 spectroscopic galaxies: 3,154 in the sky box. Sky-weighted median redshift 0.08294; unweighted median 0.08064.
- Kish effective sample size of sky weights: 1,702.8.
- Redshift ratio host/PE median: 1.8593.

## 2. Estimates (all reproduced independently)

| Estimator | H0 median | 90% interval | Status |
|---|---:|---|---|
| PE redshift self-pairing | 65.68 | 64.48-66.94 (95%) | Not a measurement (uses PE z) |
| Raw pair weighting, host z | 113.19 | 42.22-220.47 (95%) | Not a measurement |
| Flat-prior pair weighting, host z | 170.91 | 72.33-235.62 (95%) | Not a measurement |
| Event-level likelihood, histogram q | 171.62 | 72.88-236.57 (95%) | Low-z diagnostic |
| Event-level likelihood, KDE q | 171.60 | 72.42-236.55 (95%) | Same conclusion |

## 3. Controlled diagnostics

| Test | H0 median |
|---|---:|
| A flat prior, all hosts | 170.91 |
| A raw pairs, all hosts | 113.19 |
| B flat prior, 90% sky region | 171.19 |
| C flat prior, 50% sky region | 170.51 |
| D flat prior, uniform sky weights | 169.79 |
| E PE redshift self-pairing | 65.68 |
| H flat prior, bright hosts r < 17 | 165.94 |
| I flat prior, faint hosts r >= 17 | 172.85 |

Interpretation: sky-region choice, sky weighting and magnitude cuts change the median by less than 7 km/s/Mpc. Replacing the host redshifts by PE redshifts moves it by 105 km/s/Mpc. The dominant issue is the host-redshift distribution from the catalogue, not the sky weighting.

## 4. Completeness sensitivity bounds

Using the sharp contamination model on host redshifts (uniform galaxy weights) and median dL = 203.62 Mpc:

| delta_max | z median interval | implied H0 interval |
|---:|---|---|
| 0.00 | [0.08064, 0.08064] | [118.72, 118.72] |
| 0.05 | [0.07880, 0.08390] | [116.02, 123.52] |
| 0.10 | [0.07543, 0.08473] | [111.05, 124.75] |
| 0.20 | [0.07047, 0.08713] | [103.75, 128.28] |
| 0.30 | [0.06457, 0.09678] | [95.07, 142.48] |
| 0.50 | [0.00686, 0.11930] | [10.10, 175.64] |
| 0.75 | [0.00686, 0.11930] | [10.10, 175.64] |

The implied H0 at delta = 0 differs from 170.91 because the point conversion uses the host median with median dL; the 170.91 pair median also includes the flat-prior weight and the full dL distribution. The bounds are a sensitivity tool, not a confidence interval.

## 5. Limitations (do not present as an H0 measurement)

1. Single GW event; no population inference.
2. Low-z Euclidean distance relation; no flat-LCDM.
3. No SDSS spectroscopic selection function or completeness model.
4. No host-galaxy population weighting (stellar mass, star formation, morphology).
5. No GW detection selection (Malmquist bias).
6. Redshift errors treated as point values.
7. Photometric sample not used.
8. Sky box and smoothing are ad hoc; the pixel selection is not a physical selection model.

## 6. Classification

The H0 ~ 171 result is a diagnostic of catalogue-selection sensitivity, not an observational measurement of H0. The event-level likelihood confirms that the high value is a property of the estimator/data combination, not an arithmetic mistake.
