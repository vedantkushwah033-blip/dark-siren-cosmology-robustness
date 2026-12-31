# Preflight and Repository Audit

Date: 2026-12-31. New work only; original files were not modified.

## 1. Protected repository

- Path: `dark-siren-cosmology-robustness/`
- Branch: `main`
- HEAD: `c0b2e83fdee072a5a26c56985d3b50d2c47e4069`
- Working tree: clean (`git status --porcelain` empty).
- No branch switch, commit, merge, rebase, push, delete, rename or overwrite was performed.
- Repository contents: 107 docs, `src/dark_siren_robustness/`, `scripts/`, `tests/`, 56 CI workflows, one `research/paper1/` data file.

## 2. Existing packages inspected (read-only)

| Package | Status | Key contents |
|---|---|---|
| `paper1-final-execution_20261229/` | Complete, 69 files | real-data pilot data, scripts, reports |
| `paper1-final-publication_20261229/` | Complete | final manuscript, H0 resolution, code, results |
| `paper1-final-publication-completion_20261229/` | Complete | LaTeX source, figures, references, audits |
| `paper1-external-review_20261229/` | Present | external review drafts |
| `finite-catalogue-research/` | Complete | 14 reports, theorem statements/proofs, code, results |
| `finite-catalogue-research/mission_20261229/` | Complete | independent reconstruction, cluster study |
| `three-paper-final-execution_20261229/` | Complete | GW230529 + SDSS extracts and Paper 2/3 material |
| `paper1-final-finishing_20261229/` | Present | final manuscript merge |

## 3. Files sought by the mission

| Item | Found? | Location / note |
|---|---|---|
| `h0_decomposition.py` | Yes | `paper1-final-publication_20261229/code/` |
| `h0_event_likelihood.py` | Yes | `paper1-final-publication_20261229/code/` |
| `sim_core.py` | Yes | `finite-catalogue-research/code/`, `paper1-final-execution_20261229/code/` |
| `run_experiments.py` | Yes | `finite-catalogue-research/code/` |
| `real_data_pilot.py` | Yes | `paper1-final-execution_20261229/code/` |
| `diag_H.py` | Yes | `finite-catalogue-research/code/` |
| GW230529 posterior samples | Yes | `result/gw230529_sky_samples.csv` (copy in `01_DATA_PROVENANCE/`) |
| SDSS DR18 host-galaxy extract | Yes | `sdss_gw230529_spec.csv`, `sdss_gw230529_photo.csv` |
| `paper1-ultimate-final_20261229/` | No | Not present in accessible workspace |
| `CLAUDE_INDEPENDENT_VERIFICATION_20261230/` | No | Not present in accessible workspace |
| SDSS selection function | No | Not present; no query config or completeness map |
| Full flat-LCDM distances | No | Pilot uses low-z Euclidean approximation |

## 4. Missing-material register

| Needed for | Missing material | Effect |
|---|---|---|
| Full selection-corrected H0 analysis | SDSS spectroscopic selection function, completeness map, host-population model | Real-data H0 remains exploratory |
| Full cosmological likelihood | Flat-LCDM distance model, GW detection selection | Inference limited to low-z demonstration |
| External review | Human statistician/referee report | Gate G open |
| LaTeX PDF | TeX distribution (`pdflatex` not found) | LaTeX source delivered, PDF not compiled |
| Re-analysis of Papers 2-3 | `paper1-ultimate-final_20261229/`, `CLAUDE_INDEPENDENT_VERIFICATION_20261230/` | Not part of this mission's verified evidence |

## 5. Reproducibility assessment

- Python 3.15.2, numpy 2.5.4, scipy 1.18.1, pandas 3.1.0, matplotlib 3.11.2; no pdflatex.
- The three historical H0 values were reproduced from fresh independent code to within 0.05 km/s/Mpc (see `02_INDEPENDENT_REPRODUCTION/`).
- Simulations A and E were re-run from copied source code and matched the preserved CSVs bit-for-bit.
- Cluster stage-V rerun completed in 692.7 s and matches the preserved outputs; see `06_SIMULATIONS/results/`.

## 6. Execution plan (executed)

1. Independent H0 reproduction (done).
2. Power-tilt and Shapley decomposition (done).
3. Sharp completeness bounds with proof and simulation (done).
4. Literature verification of primary sources (done).
5. Independent audit and manuscript writing (done).
6. Reproducibility tests (9/9 passed).
