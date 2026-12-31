# Real-Data Selection-Modelling Roadmap

Date: 2026-12-29. Event: GW230529_181500 + SDSS DR18.

## 1. Work already completed

- Data access and basic pipeline (GW PE samples, SDSS spec/photo catalogues).
- Sky-weighted host redshift distribution (Kish ESS ~ 1,703).
- Low-z Euclidean H0 posterior (flat-prior and raw-pair weighting).
- Controlled diagnostic tests (sky region, weighting, magnitude cuts).
- Numerical decomposition of the H0 shift (redshift mismatch + Jacobian + distribution + sky).
- Proper event-level hierarchical likelihood (confirms 171.6 vs 170.9).
- Classification as exploratory feasibility demonstration.

## 2. Work that can be completed using current data

- Full flat-Lambda-CDM distance relation (replace H0 = c z / dL with cosmological distance integral). Requires only a change in the likelihood; data already available.
- Inclusion of PE redshift uncertainties (use full posterior samples, not just point estimates). Data available in Zenodo record.
- Host-galaxy mass weighting (apply stellar-mass weights to SDSS hosts). SDSS provides model magnitudes; mass estimates can be derived.
- Sensitivity to host population model (vary weighting schemes and measure H0 shift).
- Detection-selection normalisation p_det(H0) for a single event (approximate).

## 3. Work requiring additional data or expertise

- SDSS spectroscopic selection function (magnitude, colour, sky coverage). Requires SDSS selection modelling expertise and possibly additional catalogue queries.
- Completeness correction outside the 99% sky box. Requires full-sky host catalogue (e.g., GLADE+ or DESI).
- Full hierarchical population inference (joint cosmological + GW population parameters). Requires expertise in gwcosmo or similar pipelines.
- Redshift uncertainties from spectroscopic measurements (SDSS zErr available but not currently used).
- Validation against a known H0 (requires a bright siren like GW170817 in the same catalogue).
- Independent replication by a separate team.

## 4. Honest assessment

The GW230529–SDSS DR18 pairing cannot produce a validated H0 measurement with the current methodology. The redshift mismatch (host 0.083 vs PE 0.045) is fundamental to the catalogue, not a numerical artefact. Full selection modelling is required before any H0 claim. The pilot should remain supplementary material only.