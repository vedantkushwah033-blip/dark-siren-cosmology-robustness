# Real-Data Validation Report

Date: 2026-12-29.

## 1. Data provenance

- GW data: GWTC-4.0 PE samples for GW230529_181500, Zenodo record 16053484, variant C00:IMRPhenomNSBH. 4,186 samples. Columns: ra, dec, luminosity_distance, mass_1_source, mass_2_source, redshift.
- Catalogue: SDSS DR18 SkyServer SQL. 3,154 spectroscopic galaxies (ra 0-6.3, dec -1.5 to 1.5, z 0.005-0.12, class GALAXY, zWarning=0). 3,691 photometric galaxies (r < 17.77, type 3).
- Access date: 2026-12-29 (re-fetched during this mission).

## 2. Assessment of the pilot methodology

The pilot uses a low-redshift Euclidean approximation (H0 = c*z/dL) and pairs PE sky samples with SDSS hosts by sky position. It does not model:
- SDSS spectroscopic selection function (magnitude, colour, sky coverage).
- Host-galaxy population model (mass weighting, morphology).
- Cosmological model (uses H0 = cz/dL, not full flat-Lambda-CDM).
- GW selection effects (detection probability, Malmquist bias).
- Redshift uncertainties (uses point estimates).
- Incompleteness outside the sky box.

## 3. Suitability assessment

GW230529 + SDSS DR18 is NOT suitable for a validated dark-siren H0 inference with the current methodology. Reasons:

1. Redshift mismatch: SDSS host z (median 0.083) >> PE z (median 0.045). The pair-weighting method produces H0 ~ 171, far above the standard scale.
2. Incompleteness: SDSS spectroscopic coverage is not modelled. The 99% sky box misses galaxies outside it.
3. No host population model: mass weighting is not applied in the redshift pairing.
4. No cosmological model: uses Euclidean approximation.
5. No GW selection: detection probability not modelled.

## 4. Classification

The pilot is an **exploratory feasibility demonstration**, not an observational validation. It demonstrates:
- Data access and basic pipeline functionality.
- Strong sensitivity to catalogue selection (the H0 ~ 171 result).
- The need for full selection modelling before any H0 inference.

## 5. Recommendation

Do not present the pilot as validation evidence. Label as "exploratory feasibility demonstration" in supplementary material. If a validated real-data analysis is needed, build a full pipeline with pre-registered metrics before analysis.