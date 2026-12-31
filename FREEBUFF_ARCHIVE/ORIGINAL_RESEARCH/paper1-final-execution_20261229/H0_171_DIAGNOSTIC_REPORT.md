# H0 ~ 171 Diagnostic Report

Date: 2026-12-29. Status: investigation complete.

## 1. Reproduction

The exploratory result H0 median ~171 (flat-prior pair weighting) was reproduced independently by re-running `code/real_data_pilot.py` on the preserved data. Result: median 170.9 (90% CI 116-217). Raw-pair median (no Jacobian correction): 113.2.

## 2. Data used

- GW230529_181500 PE samples: 4,186 (Zenodo 16053484, variant C00:IMRPhenomNSBH). Columns: ra, dec, luminosity_distance, mass_1_source, mass_2_source, redshift.
- SDSS DR18 spectroscopic galaxies: 3,154 in RA 0-6.3, Dec -1.5 to 1.5, z 0.005-0.12, class GALAXY, zWarning=0.
- SDSS DR18 photometric galaxies: 3,691 (r < 17.77, type 3).

## 3. Controlled tests (one assumption at a time)

| Test | Change | H0 median | Interpretation |
|---|---|---|---|
| A (baseline) | Flat-prior pair weighting, all hosts | 170.9 | Reproduced |
| A-raw | No Jacobian correction | 113.2 | Jacobian raises median |
| B | 90% sky region only | 171.2 | Sky region not the cause |
| C | 50% sky region only | 170.5 | Sky region not the cause |
| D | Uniform host weights | 169.8 | Sky weighting not the cause |
| E | PE redshift (self-pairing) | 65.7 | PE data alone is consistent with standard H0 |
| F | Host vs PE redshift | host 0.083 vs PE 0.045 | Host z is ~1.9x PE z |
| H | Bright hosts (r < 17) | 165.9 | Magnitude cut not the cause |
| I | Faint hosts (r >= 17) | 172.9 | Magnitude cut not the cause |

## 4. Root cause

The PE samples have median redshift 0.0446. The SDSS spectroscopic catalogue has sky-weighted median redshift 0.0829. Pairing PE distances with SDSS host redshifts gives H0 = c*z_host/dL_PE, which is ~1.86x higher than using PE redshifts alone (65.7 vs 171).

This is a catalogue-selection effect: SDSS spectroscopic selection extends to z~0.12, while the GW event is at z~0.045. The simple pair-weighting method does not model this mismatch.

## 5. Classification

The H0 ~ 171 result is caused by: catalogue incompleteness and selection-model misspecification (cause 3 and 4 in the mission list). It is not a coding error (cause 1), not an incorrect data product (cause 2), and not a genuine astrophysical measurement (cause 6).

## 6. Conclusion

The H0 ~ 171 result must NOT be presented as an H0 measurement. It is an exploratory feasibility demonstration that reveals strong catalogue-selection sensitivity. The real-data pairing is not suitable for a validated dark-siren H0 inference without full selection modelling.

Recommendation: label as "exploratory feasibility demonstration" and move to supplementary material. Do not use as validation evidence.