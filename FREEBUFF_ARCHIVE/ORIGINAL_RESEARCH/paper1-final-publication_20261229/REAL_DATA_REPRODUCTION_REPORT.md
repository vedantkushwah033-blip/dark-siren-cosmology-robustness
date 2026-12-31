# Real-Data Reproduction Report

Date: 2026-12-29. Pipeline: GW230529_181500 + SDSS DR18.

## 1. Data provenance

- GW data: GWTC-4.0 PE samples for GW230529_181500, Zenodo record 16053484, variant C00:IMRPhenomNSBH. 4,186 samples. Columns: ra, dec, luminosity_distance, mass_1_source, mass_2_source, redshift.
- Catalogue: SDSS DR18 SkyServer SQL. 3,154 spectroscopic galaxies (ra 0-6.3, dec -1.5 to 1.5, z 0.005-0.12, class GALAXY, zWarning=0). 3,691 photometric galaxies (r < 17.77, type 3).
- Access date: 2026-12-29 (re-fetched during this mission).
- Sky box: RA 0-6.3 deg, Dec -1.5 to 1.5 deg (99% PE sky region).

## 2. Reproduction steps

1. Run `code/real_data_pilot.py` on the preserved CSVs (`results/gw230529_sky_samples.csv`, `sdss_gw230529_spec.csv`, `sdss_gw230529_photo.csv`).
2. Run `code/h0_diagnostic.py` for the controlled tests.
3. Run `code/h0_decomposition.py` for the numerical decomposition.
4. Run `code/h0_event_likelihood.py` for the proper event-level likelihood.

All scripts run with Python 3.15.2, numpy 2.5.4, scipy 1.18.1. No network needed for reproduction (data preserved).

## 3. Reproduced results

| Quantity | Value |
|---|---|
| PE samples | 4,186 |
| SDSS spec galaxies | 3,154 |
| SDSS photo galaxies (r < 17.77) | 3,691 |
| Kish ESS (sky weights) | 1,703 |
| Host weighted median z | 0.0829 (p16 0.061, p84 0.105) |
| PE median z | 0.0446 |
| Redshift ratio (host/PE) | 1.86 |
| H0 flat-prior pair weighting median | 170.9 (90% CI 116-217) |
| H0 raw-pair median | 113.2 |
| H0 PE self-pairing median | 65.7 |
| H0 proper event-level likelihood median | 171.6 |

## 4. Sensitivity tests (all reproduced)

| Test | H0 median | Conclusion |
|---|---|---|
| 90% sky region | 171.2 | Sky region not the cause |
| 50% sky region | 170.5 | Sky region not the cause |
| Uniform host weights | 169.8 | Sky weighting not the cause |
| Bright hosts (r < 17) | 165.9 | Magnitude cut not the cause |
| Faint hosts (r >= 17) | 172.9 | Magnitude cut not the cause |

## 5. Pipeline assessment

The pipeline is reproducible: all scripts run and produce the reported outputs. However, the analysis is NOT a validated H0 measurement. Reasons:

1. Redshift mismatch: SDSS host z (0.083) >> PE z (0.045).
2. SDSS spectroscopic selection function not modelled.
3. No host-galaxy population model.
4. Low-z Euclidean approximation, not full flat-Lambda-CDM.
5. No GW detection selection.
6. Redshift uncertainties treated as point estimates.
7. Incompleteness outside the sky box not corrected.

## 6. Classification

Exploratory feasibility demonstration. Demonstrates data access, basic pipeline functionality, strong catalogue-selection sensitivity, and the need for full selection modelling. Not validation evidence. Must be labeled as supplementary material only.