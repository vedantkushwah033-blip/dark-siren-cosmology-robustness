# Reproducing the manuscript

Branch: `research/usresp-darksiren-hiddenhost-20261215`. Experiment code revision for the archived experiments: `ecb260886716c54fdd2d5e47390701949f5a18d5`. The commit containing this manuscript is recorded in the git log (see the message reporting it).

Environment used: Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, matplotlib 3.11.2, pytest 9.1.1, XeLaTeX with Liberation Sans (metric-compatible with Arial) and Latin Modern Math.

Steps (from the repository root; scripts are in `usresp_darksiren/`, results in `usresp_darksiren/results/`):
1. Exact one-event coverage: `exact_n1.py` (results `exact_n1_100.json`, `exact_n1_200.json`; ~163 s and ~361 s single core).
2. Exact n=2,3: `exact_multi.py` (~93 s). Validation Monte Carlo (200,000 replicates, seed 20261215): `mc_multi.py` (~350 s). Primary Monte Carlo (2,000 replicates, seed 20261216): `mc_multi.py` (~58 s).
3. Remedies/detectability (seeds 101-104): `stat_dev.py`; free fraction (seeds 301-304): `free_f.py`; asymptotics: `asymp.py`; pseudo-true values: `pseudotrue.py`.
4. Surface archive audit and seeded regeneration (seed 20261029, 200 replicates, ~108 s): `audit_archives.py`, `regen_surface.py` (archives must be supplied; SHA-256 digests are in `docs/usresp_archive_audit_2026-12-16.md`).
5. Manuscript tables/figures: `python manuscript/make_figures_tables.py <path to verified surface per_run.csv>`, then `xelatex main.tex` twice in `manuscript/`; `xelatex title_page.tex` for the title page.

Test suite at `ecb26088`: 655 passed, 1 failed (`test_experiment_manifest_records_design_and_artifact_counts`, a PackageNotFoundError because the package is not pip-installed in the sandbox; no test was edited; passing once installed has NOT been verified).
Not reproduced here: the paired-experiment archive (never supplied); seeded regeneration of the assumptions and prior-support archives.

## Additional experiments (2026-12-16/17), run from the repository root with `usresp_darksiren/` as working directory
- A pilot: `exp2/detect_boot.py 70 NF F 0.035 20 200 4001 OUT` (seed 4001). A full: `exp2/run_A.sh` (seeds 8001-8006, ~10 min per pair of cells), then `exp2/summarize_A.py`.
- B: `exp2/run_B.sh` (seeds 7001-7010, ~20 s per cell). C and D: `exp2/run_CD.sh` (seeds 5000+i and 6000+i, ~40-55 s per cell).
- Manuscript: `python manuscript/make_tables_v2.py` (from repo root) after `make_figures_tables.py`, then `xelatex main.tex` twice.
These runs use new code (`exp2/core.py`) with the same generator and likelihood as `hh_model.py`; they were later re-implemented in a separate inference stack (usresp_darksiren/repro_indep/; shared model definitions and RNG protocol; A only for the first 300 of 2,000 replicates per cell). See docs/usresp_independent_reproduction_report_2026-12-17.md.
