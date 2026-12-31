# Execution Instructions

Date: 2026-12-31.

Run from `FREEBUFF_DARK_SIREN_COMPLETION/`.

1. Independent reproduction:
   `python 02_INDEPENDENT_REPRODUCTION/independent_reproduce.py ../paper1-final-execution_20261229/results`
   Writes `02_INDEPENDENT_REPRODUCTION/independent_reproduction.json`.
   Alternatively use `01_DATA_PROVENANCE` as the input directory: `python 02_INDEPENDENT_REPRODUCTION/independent_reproduce.py 01_DATA_PROVENANCE`.

2. Shapley decomposition:
   `python 03_H0_DISCREPANCY/decompose_shapley.py 01_DATA_PROVENANCE`
   Writes `03_H0_DISCREPANCY/shapley_decomposition.json` and `.csv`.

3. Completeness bounds:
   `python 05_MATHEMATICAL_RESULTS/partial_identification.py 01_DATA_PROVENANCE`
   Writes `05_MATHEMATICAL_RESULTS/partial_identification.json` and `.csv`.

4. Real-data diagnostics:
   `python 07_REAL_DATA_ANALYSIS/real_data_diagnostics.py 01_DATA_PROVENANCE`
   Writes `07_REAL_DATA_ANALYSIS/real_data_diagnostics.json` and `.csv`.

5. Figures:
   `python 09_MANUSCRIPT/generate_figures.py`

6. Tests:
   `python 11_REPRODUCIBILITY_PACKAGE/run_tests.py`
   Expected output: 9/9 checks passed, exit code 0.

7. Simulations A and E (optional):
   `cd 06_SIMULATIONS/source_code && python run_experiments_local.py A`
   `cd 06_SIMULATIONS/source_code && python run_experiments_local.py E`
   Each writes CSV files under `06_SIMULATIONS/results/`.

8. Stage V (optional, long):
   `cd 06_SIMULATIONS/source_code && python stage5_clustered.py`
   Writes `stage5_main.csv`, `stage5_cluster_size_sensitivity.csv`, `stage5_summary.json`.
   Runtime is several minutes to tens of minutes depending on machine load.

9. Manuscript:
   No TeX compiler is installed in the environment. To compile with a TeX distribution:
   `cd 09_MANUSCRIPT && pdflatex main_manuscript.tex && bibtex main_manuscript && pdflatex main_manuscript.tex && pdflatex main_manuscript.tex`
   Replace the author placeholder first.
