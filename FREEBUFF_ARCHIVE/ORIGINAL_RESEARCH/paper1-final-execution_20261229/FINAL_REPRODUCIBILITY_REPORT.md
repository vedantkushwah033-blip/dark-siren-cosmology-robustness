# Final Reproducibility Report

Date: 2026-12-29.

## 1. Environment

- Python 3.15.2 (available). Python 3.12 recommended for h5py.
- Packages: numpy 2.5.4, scipy 1.18.1, pandas 3.1.0.
- No GPU required.

## 2. Scripts

- `code/sim_core.py` - Core simulation engine
- `code/run_experiments.py` - Simulation runner (A, B, B2, C, D, E, G, H)
- `code/real_data_pilot.py` - Real-data pilot
- `code/h0_diagnostic.py` - H0 diagnostic
- `code/fetch_real_catalogue.py` - Data fetcher
- `code/paper1_cluster_precision_review.py` - Cluster precision review

## 3. Data provenance

- GW data: Zenodo 16053484 (GWTC-4.0 PE samples)
- Catalogue: SDSS DR18 SkyServer SQL
- All data included in `results/`

## 4. Reproduction steps

1. `cd code && python run_experiments.py all` (runs all simulations)
2. `python code/real_data_pilot.py` (runs real-data pilot)
3. `python code/h0_diagnostic.py` (runs H0 diagnostic)

## 5. Known limitations

- Real-data GW PE requires Zenodo download (not automated).
- h5py not available in Python 3.15 (use 3.12 for HDF5).
- Simulation run times: ~minutes for full suite.