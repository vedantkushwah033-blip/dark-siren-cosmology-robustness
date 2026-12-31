# Data Sources and Provenance

Date: 2026-12-31.

## Host files used

| File (in this package) | Origin | Rows | SHA-256 |
|---|---|---:|---|
| `gw230529_sky_samples.csv` | `paper1-final-execution_20261229/results/` (copy; identical hash) | 4,186 | `303a2dd2e534345e2c37bab674206c07ddb4db265da69e017e2d9889354ec2e8` |
| `sdss_gw230529_spec.csv` | same | 3,154 | `66fcc14179c914fc51d63da359ff00b83344a76c650d9ff0eb8b15518a67d35e` |
| `sdss_gw230529_photo.csv` | same | 3,691 | `84a3e0e550039797684ca1802b63aa6daed28d66d6415633ccee4609c662abcc` |

The copies in `01_DATA_PROVENANCE/` are byte-identical to the originals; the originals were not modified.

## GW230529 posterior samples

- Event: GW230529_181500.
- Source: GWTC-4.0 posterior samples, Zenodo record 16053484, variant `C00:IMRPhenomNSBH`.
- Columns used: `ra`, `dec`, `luminosity_distance`, `redshift` (mass columns are present but not used).
- Original access date recorded in the prior package: 2026-12-29. Re-fetch was not needed because byte-identical files were preserved.
- Known limitation: a single gravitational-wave event; posterior is conditional on the given analysis variant.

## SDSS DR18 host catalogue

- Source: SDSS DR18 SkyServer SQL query.
- Spectroscopic sample: RA 0-6.3 deg, Dec -1.5 to 1.5 deg, 0.005 < z < 0.12, class GALAXY, `zWarning=0`; 3,154 galaxies.
- Photometric sample: r < 17.77, type 3; 3,691 galaxies (not used in the H0 estimates).
- Known limitations: no selection function, no magnitude completeness correction, no mask or footprint weighting, redshift errors not propagated, no host-population weighting in the reported pair estimates.

## Simulation data

Simulation inputs are generated from code with documented seeds (`06_SIMULATIONS/configuration.json`). No synthetic data are presented as astronomical evidence.

## Provenance rule

All numerical values in this package come from either (a) the preserved CSVs above, or (b) scripts run in this package that read those CSVs or use documented random seeds. No data were fabricated.
