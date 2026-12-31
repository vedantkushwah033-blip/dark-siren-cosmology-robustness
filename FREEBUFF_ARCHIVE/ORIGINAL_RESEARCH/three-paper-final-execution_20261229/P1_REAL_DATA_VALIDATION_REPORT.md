# Paper 1 Real-Data Validation Report

## 1. What was done

- Fetched GW230529_181500 PE samples from Zenodo (4,186 samples, GWTC-4.0 C00:IMRPhenomNSBH).
- Queried SDSS DR18 SkyServer SQL for the 99% sky box (RA 0–6.3, Dec -1.5–1.5): 3,154 spectroscopic galaxies, 3,691 photometric galaxies (r<17.77, type=3).
- Ran exploratory pilot: sky KDE weights, effective sample size, bootstrap median redshift, exploratory H0 pair calculation.

Scripts: `code/fetch_real_catalogue.py`, `code/real_data_pilot.py`. Outputs: `results/sdss_gw230529_*.csv`, `results/real_data_pilot_summary.json`, `results/real_data_pilot_h0_hist.csv`.

## 2. Key pilot values

- Spec galaxies in 90% sky region: 2,019; in 50%: 594.
- Kish ESS of sky weights: ~1,703.
- Sky-weighted spec median z: 0.083 (bootstrap SD 0.00133).
- Exploratory flat-prior H0 median: ~171 (raw-pair median ~113). Far above the standard H0 scale.

## 3. What this is and is not

This is an **exploratory feasibility demonstration**, not observational validation. It shows strong catalogue-selection sensitivity (H0 far from standard scale). SDSS spectroscopic incompleteness, host-luminosity weighting, survey selection, and the proper dark-siren likelihood are not completed.

## 4. Blockers for real validation

1. SDSS spectroscopic incompleteness not corrected.
2. Host-luminosity weighting not applied.
3. Survey selection function not modelled.
4. Proper dark-siren likelihood not implemented (exploratory pair weighting only).
5. Single event only; no multi-event combination.