# Reproducibility and Code Validation Report

## 1. New code

- `code/fetch_real_catalogue.py` — SDSS DR18 catalogue fetch for GW230529 sky box.
- `code/real_data_pilot.py` — real-data pilot (sky KDE weights, ESS, bootstrap, H0 pairs).
- `code/paper1_cluster_precision_review.py` — cluster precision recheck and N_p=400 decomposition.

## 2. Code validation

AST syntax check: all three scripts parse without error (run via `python -m ast` / `py_compile`).

## 3. Environment

- Python 3.12 for h5py (HDF5 PE file). Python 3.15 for other packages (no h5py).
- h5py 3.16.0 installed for Python 3.12.

## 4. Data provenance

- GW230529 PE: Zenodo record 16053484, `IGWN-GWTC4p0-...-GW230529_181500-combined_PEDataRelease.hdf5`.
- SDSS DR18: SkyServer SQL endpoint, `PhotoPrimary` and `SpecObjAll`.

## 5. Outputs

All outputs in `results/`. Hashes in `FINAL_HASHES.txt`.

## 6. Preserved originals

No original files modified. Three source repositories remain at their baseline commits. Temporary PE HDF5 file to be removed after use.