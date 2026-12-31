# Real-Data Limitations

## Data used

- GW230529 posterior samples (`GW230529_..._pe_samples.h5`) with 1,888 posterior samples and 11,202 pairs in the low-redshift range.
- SDSS DR18 spectroscopic extract in the box `0 < RA < 36.1 deg`, `-1.5 < Dec < 1.5 deg`, `0.005 < z < 0.12`: 3,154 rows.
- SDSS DR18 photometric count query for aggregate completeness ratios.

## Provenance finding (Phase 3)

The spectroscopic SQL has no `r < 17.77` cut. Program breakdown: legacy 1,403; southern 1,002; lowz_lrg 605; BOSS 80; eBOSS 33; photoz 27; ELG_SGC 4. 1,512 rows (47.9%) have r > 17.77, mainly lowz_lrg (600), southern (721), legacy (98), BOSS/eBOSS (65) and photoz (25). 34 rows have photometric type 6 rather than galaxy.

Consequence: the extract is a mixed targeted compilation, not a uniform main-sample or volume-limited catalogue. The observed-part representativeness assumption required by the contamination model is doubtful.

## What is missing

- Full SDSS DR18 selection function and targeting probabilities.
- Fibre-collision and redshift-failure corrections.
- Host stellar-mass / star-formation population weights.
- GW detector selection and full sky/redshift model.
- Multiple events for a real dark-siren ensemble.

## Scope of inference

The analysis is a one-event, low-redshift Euclidean diagnostic with point redshifts. It is not an H0 measurement and makes no selection-corrected cosmological inference. The 47.9% faint tail and 34 type-6 rows should be handled explicitly in any future selection model.

## Permissions

SDSS DR18 data are public, but redistribution terms for the extracted CSV and GW posterior samples must be confirmed by the authors before journal publication. The archive keeps the extracts locally and lists public retrieval routes.
