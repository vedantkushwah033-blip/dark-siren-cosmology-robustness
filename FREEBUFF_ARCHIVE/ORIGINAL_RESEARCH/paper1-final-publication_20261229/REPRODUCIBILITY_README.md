# Reproducibility README

## 1. Environment

- Python 3.15.2 (or 3.12 for HDF5 if needed; not required here).
- Packages: numpy 2.5.4, scipy 1.18.1, pandas 3.1.0, matplotlib 3.11.2.
- No GPU. No network needed for reproduction (all data preserved).

## 2. Directory layout

```
paper1-final-publication_20261229/
  code/          # all scripts
  results/       # machine-readable outputs
  figures/       # (empty; no new figures generated)
```

## 3. Reproduction steps

### Step 1: Real-data pipeline
```bash
cd paper1-final-publication_20261229
python code/real_data_pilot.py          # reproduces H0 ~ 170.9
python code/h0_diagnostic.py           # controlled tests
python code/h0_decomposition.py        # numerical decomposition
python code/h0_event_likelihood.py     # proper event-level likelihood (171.6)
```
Inputs: `results/gw230529_sky_samples.csv`, `sdss_gw230529_spec.csv`, `sdss_gw230529_photo.csv` (preserved from execution package).

### Step 2: Cluster-jackknife simulations
The stage5 script is in `finite-catalogue-research/mission_20261229/code/stage5_clustered.py` (not copied; references `core.py`). To reproduce:
```bash
cd finite-catalogue-research/mission_20261229/code
python stage5_clustered.py
```
Outputs: `stage5_main.csv`, `stage5_cluster_size_sensitivity.csv`, `stage5_summary.json`. Runtime ~2.5 minutes.

### Step 3: Bias decomposition
```bash
cd paper1-final-execution_20261229
python code/paper1_cluster_precision_review.py
```
Outputs: `paper1_cluster_precision_review.csv`, `paper1_np400_bias_decomposition.csv`.

### Step 4: Main simulation programme
```bash
cd paper1-final-execution_20261229
python code/run_experiments.py all
```
Runtime: several minutes. Outputs: A-H CSVs in `results/`.

## 4. Data sources

- GW data: Zenodo 16053484 (GWTC-4.0, C00:IMRPhenomNSBH). PE samples: 4,186.
- Catalogue: SDSS DR18 SkyServer SQL. Spec: 3,154. Photo: 3,691.
- All data preserved in `paper1-final-execution_20261229/results/`.

## 5. Random seeds

| Experiment | Seed |
|---|---|
| A | 1001 |
| B | 2002 |
| B2 | 2202 |
| C | 3003 |
| D | 4004 |
| E (stratified) | 5005 |
| E (cluster) | 5105 |
| G | 7007 / 7707 |
| H | 8008 / 8808 |
| Stage5 main | 2026122905 |
| Stage5 sensitivity | 2026122915 |

## 6. Hashes

See `FINAL_HASHES.txt` (generated at completion). All deliverables hashed with SHA-256.