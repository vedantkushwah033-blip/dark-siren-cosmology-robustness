# Paper 1: Finite Galaxy-Catalogue Uncertainty in Dark-Siren Cosmology

## Overview

This package contains the complete research for Paper 1, including code, data, results, manuscript, and supporting documents.

## Directory structure

- `code/` - Analysis scripts (Python)
- `results/` - Simulation results and data
- `figures/` - Publication figures (to be generated)
- `fulltexts/` - Literature full texts

## Reproduction

1. Install Python 3.10+ with numpy, scipy, pandas.
2. Run simulations: `cd code && python run_experiments.py all`
3. Run real-data pilot: `python code/real_data_pilot.py`
4. Run H0 diagnostic: `python code/h0_diagnostic.py`

## Key results

- Cluster jackknife: var ratios 0.892 (m=2), 0.969 (m=4), 1.092 (m=8). All within MC intervals.
- H0 diagnostic: PE redshift gives 65.7; SDSS host pairing gives 171. Root cause: redshift mismatch.
- Bias decomposition: fixed-quota -0.803 = -0.711 + -0.091; multinomial +0.230 = 0 + 0.230.

## Status

Outcome B: nearly ready. Primary target: MNRAS. Blockers: external review, full real-data selection modelling.