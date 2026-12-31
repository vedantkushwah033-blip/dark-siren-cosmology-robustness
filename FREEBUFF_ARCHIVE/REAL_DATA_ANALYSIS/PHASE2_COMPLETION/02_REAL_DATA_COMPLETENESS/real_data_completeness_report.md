# Phase 2 Report: SDSS DR18 Real-Data Completeness and Host-Weight Sensitivity

Date: 2026-12-31. Queries were run against the public SDSS DR18 SkyServer SQL endpoint on 2026-12-31; scripts and raw aggregate counts are in this directory.

## 1. What can actually be obtained

- SDSS DR18 SkyServer SQL is reachable and returns aggregate photometric and spectroscopic galaxy counts in the GW230529 sky box.
- The preserved catalogue (`sdss_gw230529_spec.csv`, 3,154 rows) already supplies host `ra`, `dec`, `z`, and `modelMag_r`.
- A full SDSS DR18 selection function (per-object spectroscopic incompleteness, fibre collisions, redshift-failure corrections, targeting completeness map) and a host-population model (stellar mass, star formation, luminosity function) are **not** included in the preserved data and were not constructed here. They remain unavailable.

## 2. Aggregate magnitude counts

Script: `sdss_completeness_query.py`; raw output: `sdss_completeness_counts.json`.

For each `0.5`-mag r-bin in the same sky box, it queries:
- `photo_counts_r`: galaxies (`PhotoPrimary`, type=3) with `r < 19`;
- `spec_counts_r`: `SpecObj` galaxies with `class=GALAXY`, `zWarning=0`, `r < 19`;
- `spec_counts_r_z012`: the same with `0.005 < z < 0.12`.

The resulting `spec/photo` count ratio is a **raw proxy only**, because the photo and spec samples differ in redshift range and targeting. Selected bins:

| r bin | n_photo | n_spec_all | spec/photo | n_spec (z 0.005--0.12) | spec_z012/photo |
|---|---|---|---|---|---|
| 15.0 | 124 | 78 | 0.629 | 78 | 0.629 |
| 16.0 | 446 | 257 | 0.576 | 239 | 0.536 |
| 17.0 | 1,065 | 813 | 0.763 | 535 | 0.502 |
| 17.5 | 1,605 | 1,093 | 0.681 | 517 | 0.322 |
| 18.0 | 2,564 | 1,196 | 0.466 | 466 | 0.182 |
| 18.5 | 4,202 | 1,510 | 0.359 | 464 | 0.110 |

At bright magnitudes the raw spectroscopic-to-photometric count ratio is only about 0.5--0.76 despite SDSS's high stated targeting completeness for its main sample; this is consistent with redshift and target selection differences and shows why the observed host catalogue cannot be treated as a representative random sample of the parent population. The preserved spec catalogue has `r` from 13.24 to 24.84 (median 17.71); 47.9% of its rows have `r > 17.77` and are outside the SDSS main spectroscopic limit, which requires caution about the extract's provenance.

## 3. Host-weighting sensitivity of completeness bounds

Analysis script: `analyze_completeness.py`; output: `sdss_completeness_analysis.json` and `sdss_magnitude_completeness.csv`. Weights use the preserved sky-density map times `1`, `flux` (∝ `10^{-0.4(r-17)}`), or `flux^2`, with flux clipped to `[1e-3, 1e3]`. Quantiles are exact discrete empirical quantiles; `H0 = c z / d_L` is evaluated at the median `d_L = 203.62 Mpc`, purely as a diagnostic (not a measurement).

| Weighting | delta_max | z interval | implied H0 interval (km/s/Mpc) | width in z |
|---|---|---|---|---|
| uniform | 0.00 | 0.08064 | [118.7, 118.7] | 0 |
| uniform | 0.05 | [0.07883, 0.08390] | [116.1, 123.5] | 0.0051 |
| uniform | 0.20 | [0.07049, 0.08713] | [103.8, 128.3] | 0.0166 |
| uniform | 0.30 | [0.06457, 0.09679] | [95.1, 142.5] | 0.0322 |
| uniform | 0.50 | [0.00686, 0.11930] | [10.1, 175.6] | 0.1124 |
| sky | 0.00 | 0.08295 | [122.1, 122.1] | 0 |
| sky | 0.20 | [0.07006, 0.08779] | [103.1, 129.3] | 0.0177 |
| sky x flux | 0.00 | 0.06904 | [101.6, 101.6] | 0 |
| sky x flux | 0.20 | [0.06663, 0.08142] | [94.6, 118.4] | 0.0148 |
| sky x flux^2 | 0.00 | 0.06203 | [91.4, 91.4] | 0 |
| sky x flux^2 | 0.20 | [0.05464, 0.07016] | [63.1, 94.9] | 0.0155 |

At `delta_max = 0.50` every weighting gives the full support interval `[10.1, 175.6]`.

Two findings follow:
1. The point-implied H0 changes by ~27 km/s/Mpc between uniform and sky×flux² weighting (118.7 vs 91.4) at zero contamination. Host-population choice is therefore a first-order systematic, comparable to or larger than the `delta_max = 0.05` bound width.
2. The sharp contamination bounds are valid only under the assumption that the observed catalogue part is a representative sample of the non-missing component. The raw count ratios above show that SDSS targeting/redshift selection violates this assumption in a way the contamination model does not capture. The bounds remain a transparent sensitivity illustration, not a selection-corrected inference.

## 4. Bottom line

The one-event analysis is strengthened by empirically documenting (i) significant host weighting sensitivity and (ii) incomplete, non-representative SDSS magnitude selection. It is **not** a validated cosmological inference. A validated analysis still requires the full selection function and a host-population model; no claim of a selection-corrected H0 is made.
