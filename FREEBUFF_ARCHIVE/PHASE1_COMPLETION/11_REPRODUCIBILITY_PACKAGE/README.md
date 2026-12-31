# Reproducibility Package

Date: 2026-12-31.

## Contents

- `run_tests.py` - nine automated checks on the package outputs.
- `environment.txt` - software versions.
- `installation.md` - setup instructions.
- `execution.md` - exact commands.
- `tests.md` - what the tests verify.
- `../01_DATA_PROVENANCE/` - byte-identical input CSVs, SHA-256 hashes, source notes.
- `../02_INDEPENDENT_REPRODUCTION/` - independent H0 reproduction.
- `../03_H0_DISCREPANCY/` - Shapley decomposition and power-tilt test.
- `../05_MATHEMATICAL_RESULTS/` - contamination bounds and coverage simulation.
- `../06_SIMULATIONS/` - copied simulation source and local results.
- `../07_REAL_DATA_ANALYSIS/` - real-data diagnostics.
- `../09_MANUSCRIPT/` - LaTeX source, bibliography, figures and figure script.

## Quick start

```
python 02_INDEPENDENT_REPRODUCTION/independent_reproduce.py ../paper1-final-execution_20261229/results
python 03_H0_DISCREPANCY/decompose_shapley.py ../paper1-final-execution_20261229/results
python 05_MATHEMATICAL_RESULTS/partial_identification.py ../paper1-final-execution_20261229/results
python 07_REAL_DATA_ANALYSIS/real_data_diagnostics.py ../paper1-final-execution_20261229/results
python 09_MANUSCRIPT/generate_figures.py
python 11_REPRODUCIBILITY_PACKAGE/run_tests.py
```

The input path argument points to the preserved data directory. The copied CSVs in `01_DATA_PROVENANCE/` can be used instead.

## Seeds

- Power-tilt regression: 2026123101.
- Partial-identification simulation: 2026123102.
- Simulation A/E/stage-V: inherited from copied source code (documented in `../01_DATA_PROVENANCE/configuration.json`).

## Licence and data restrictions

Code in this package may be reused with attribution. GW230529 posterior samples and SDSS DR18 data are third-party products; redistribute only under their original terms. The copies in `01_DATA_PROVENANCE/` are preserved from the project's existing package for local reproducibility.
