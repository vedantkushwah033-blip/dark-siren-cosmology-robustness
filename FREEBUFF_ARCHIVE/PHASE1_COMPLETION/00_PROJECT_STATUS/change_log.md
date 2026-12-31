# Change Log

Date: 2026-12-31. All changes are new files inside `FREEBUFF_DARK_SIREN_COMPLETION/`. No original file was modified.

| File / directory | Change | Reason |
|---|---|---|
| `01_DATA_PROVENANCE/*.csv` | Copied three preserved CSVs (hashes identical) | Package inputs |
| `02_INDEPENDENT_REPRODUCTION/independent_reproduce.py` | New independent implementation | Mission requirement |
| `03_H0_DISCREPANCY/decompose_shapley.py` | New Shapley/power-tilt analysis | Mission requirement |
| `05_MATHEMATICAL_RESULTS/partial_identification.py` | New bounds computation and simulation | Mission requirement |
| `06_SIMULATIONS/source_code/` | Copied `sim_core.py`, `run_experiments.py` (as local copy), `core.py`, `stage5_clustered.py` | Local reruns without touching originals |
| `07_REAL_DATA_ANALYSIS/real_data_diagnostics.py` | New diagnostics script | Independent check |
| `09_MANUSCRIPT/` | New LaTeX source, bibliography, figure script and figures | Deliverable |
| `11_REPRODUCIBILITY_PACKAGE/run_tests.py` | New tests | Verification |
| `00_*` to `13_*` reports | New documentation | Deliverables |

No original branch, commit, worktree, source file, dataset or prior package was altered. Temporary process files are outside the project.
