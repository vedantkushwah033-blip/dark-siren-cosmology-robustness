# H0 Discrepancy: Mechanism Tests and Order-Averaged Attribution

Date: 2026-12-31. Scripts: `decompose_shapley.py`, `02_INDEPENDENT_REPRODUCTION/independent_reproduce.py`. Outputs: `shapley_decomposition.json`, `shapley_corners.csv`, `independent_reproduction.json`.

## 1. Result reproduced and explained

The historical chain is reproduced exactly:

- 65.68 (PE self-pairing) -> 122.12 (host-z point estimate at median dL): +56.44.
- 122.12 -> 113.19 (full pair distribution, raw weights): -8.93.
- 113.19 -> 170.91 (flat-prior weight H0/dL^3): +57.72.
- Total: +105.23. Event-level likelihood: 171.62 (+0.72 versus flat pair weighting).

The discrepancy is caused by three interacting specification choices, not by a coding error. An independent event-level likelihood and a KDE variant both reproduce the high value.

## 2. Power-tilting test

Proposed mechanism: p(H0) -> H0^k p(H0).

Exact result: the flat-prior pair weight divided by the raw pair weight is
  w_flat / w_raw = H0 / dL^3.
It is not a function of H0 alone. The extra dL^-3 factor reweights pairs by the inverse cube of luminosity distance.

Numerical tests:
- On the raw host-z pair distribution, median versus pure tilt H0^k: k=0 -> 113.19; k=1 -> 131.94; k=2 -> 150.84; k=3 -> 167.70. The effective k to reach 170.91 is 3.210.
- Regressing log(w_flat/w_raw) on log(H0) over 200,000 random pairs gives slope 2.158 and correlation 0.786. The residual variation is large, so a pure power tilt is a poor description.
- On the PE self-pairing distribution, no finite power tilt can reach 170.91: the support maximum is 67.569, and k from -2 to +3 moves the median only from 65.667 to 65.705.

Conclusion: a power-tilt factor is not present as such. The flat-prior construction produces a shift of similar appearance because H0 correlates with dL, but the exact weight ratio contains dL^-3. The illustrative lognormal argument does not describe the actual estimator.

## 3. Complete 2x2x2 decomposition

Factors:
- Z: host-galaxy redshift instead of PE redshift.
- D: full pair distribution instead of plug-in median point estimate.
- W: flat-prior pair weight H0/dL^3 instead of raw constant weight.

All eight corners (median H0, km/s/Mpc):

| State | H0 |
|---|---:|
| Z0 D0 W0 | 65.6797 |
| Z0 D0 W1 | 65.6797 |
| Z0 D1 W0 | 64.7072 |
| Z0 D1 W1 | 133.7885 |
| Z1 D0 W0 | 122.1188 |
| Z1 D0 W1 | 122.1188 |
| Z1 D1 W0 | 113.1869 |
| Z1 D1 W1 | 170.9076 |

## 4. Shapley attribution and interactions

Order-averaged Shapley values:
- Z (host redshift): +48.67
- D (full distribution): +25.80
- W (flat-prior weight): +30.75
- Sum: 105.23 = total change exactly.

Pairwise interactions (second differences; two values are at the two values of the remaining factor):
- Z x D: -7.96 (W=0), -19.32 (W=1).
- Z x W: 0.00 (D=0), -11.36 (D=1).
- D x W: +69.08 (Z=0), +57.72 (Z=1).

The large D x W interaction means the Jacobian weight only matters once the pair distribution is used. The Z x D interaction is negative: the spread of distances reduces the redshift-mismatch shift.

Order dependence of sequential decompositions:
- Z marginal: 37.12 to 56.44 (range 19.32).
- D marginal: -8.93 to 68.11 (range 77.04).
- W marginal: 0.00 to 69.08 (range 69.08).

The unattributed residual is 0 because Shapley values sum to the total by construction. The unexplained physical residual is also zero at the level of the estimator: the three factors account for the full shift.

## 5. Classification of causes

- Not a coding error: reproduced by two independent implementations and an event-level likelihood.
- Not a wrong data product: same files, identical hashes.
- No duplicated data detected in the paired computation.
- Primary cause: catalogue-selection misspecification. The sky-weighted SDSS host median redshift is 0.08294; the PE median is 0.04461 (ratio 1.8593). GW230529 is at z ~ 0.044, but the SDSS sample extends to z ~ 0.12 and its weighting does not follow a host-selection model for this event.
- Secondary cause: the H0/dL^3 reweighting inflates the high-H0 tail (small dL pairs).
- Sky-region and magnitude cuts are not the cause: baselines vary from 165.94 (bright hosts) to 172.85 (faint hosts); uniform versus sky weights changes the median by 1.12.

## 6. Interaction with completeness bounds

Under the contamination model in `05_MATHEMATICAL_RESULTS/`, an unknown missing-host fraction delta produces sharp bounds on the host-z median. At delta = 0.30 the implied H0 interval at median dL is [95.07, 142.48]; at delta = 0.50 it reaches [10.10, 175.64]. The observed 170.91 lies near the extreme upper edge of what 50% contamination allows. This shows the estimate is controlled by an unmodelled completeness assumption rather than by the GW data.

## 7. Remaining unresolved portion

The exact SDSS selection function is unavailable, so the true host redshift distribution for GW230529 cannot be reconstructed. The numerical shift is fully attributed, but the physical host selection model is not identified from the available data. This is a data limitation, not an arithmetic residual.
