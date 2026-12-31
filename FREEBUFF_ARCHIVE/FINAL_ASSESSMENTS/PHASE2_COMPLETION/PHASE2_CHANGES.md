# Phase 2 Change Log

Date: 2026-12-31. All changes are confined to `FREEBUFF_DARK_SIREN_PHASE2/`. The original repository and `FREEBUFF_DARK_SIREN_COMPLETION/` were not modified.

## New scripts and outputs

| Path | Purpose |
|---|---|
| `00_AUDIT/audit_phase1.py`, `audit_phase1.json`, `audit_stdout.txt` | Audit of Phase 1 Shapley, reproduction, Proposition 6, Corollary 1.1 scaling |
| `01_CLUSTER_ROBUSTNESS/sim_cluster_linear.py`, `sim_cluster_linear_results.csv`, `sim_cluster_linear_stdout.txt` | 160-cell linear cluster simulation (diagonal, cluster HT, jackknife, bootstrap; MCAR and informative) |
| `01_CLUSTER_ROBUSTNESS/sim_cluster_dark_siren.py`, `sim_cluster_dark_siren_results.json`, `sim_cluster_dark_siren_stdout.txt` | 6-scenario nonlinear dark-siren cluster simulation |
| `02_REAL_DATA_COMPLETENESS/sdss_completeness_query.py`, `sdss_completeness_counts.json`, `sdss_query_stdout.txt` | SDSS DR18 SkyServer aggregate photo/spec counts |
| `02_REAL_DATA_COMPLETENESS/analyze_completeness.py`, `analyze_completeness_stdout.txt`, `sdss_completeness_analysis.json`, `sdss_magnitude_completeness.csv` | Completeness table and host-weighting sensitivity bounds |
| `03_MATH_REASSESSMENT/mathematical_reassessment.md` | Proposition 6 vs Horowitz--Manski (1995) and Manski (2003) |
| `04_EXTERNAL_REVIEW/reviewer_package.md`, `internal_referee_report.md` | Reviewer profiles, request, questions; internal mock assessment (not external) |
| `05_MANUSCRIPT/main_manuscript.tex`, `bibliography.bib`, `figures/fig4_cluster_phase2.png`, `generate_phase2_figure.py` | Revised manuscript, new bibliography entry, new figure 4 |
| `05_MANUSCRIPT/supplement.tex` | Proofs and additional results compiled to PDF |
| `05_MANUSCRIPT/build/main_manuscript.pdf` | 9-page compiled main manuscript |
| `05_MANUSCRIPT/build/supplement.pdf` | 5-page compiled supplement |
| `05_MANUSCRIPT/main_manuscript_mnras.tex`, `build_mnras/main_manuscript_mnras.pdf` | MNRAS-class draft (7 pages; minor warnings) |
| `05_MANUSCRIPT/submission_package/*` | Cover letter, title page/statements, journal assessment, checklist |
| `06_REPRODUCIBILITY/verify_phase2.py`, `phase2_tests_output.txt`, `phase1_tests_rerun.txt`, `phase1_hash_check.txt` | Phase 2 checks (17/17), Phase 1 tests rerun (9/9), Phase 1 hash verification (86/86 non-self) |
| `07_FINAL_ASSESSMENT/final_gate_assessment.md`, `pdf_render/` | Gate-by-gate verdict and visual PDF inspection renders |

## Key corrections relative to Phase 1

1. Cluster variance ratio denominator clarified (total empirical variance vs catalogue variance; both reported).
2. Theorem 3 proof wording fixed in Phase 2 supplement; Corollary 1.1 sample-normalisation clarified.
3. Proposition numbering corrected in the manuscript (`Corollary 1.1`, `Proposition 5.1`, `Proposition 6`).
4. Cluster-robust estimator domain of validity restricted to MCAR/ignorable cluster sampling; informative selection failure documented.
5. Completeness representativeness assumption empirically challenged with SDSS DR18 aggregate counts; host-weighting sensitivity quantified.
6. Journal facts updated: MNRAS is fully open access with APC; Data Availability Statement and AI disclosure required.
7. LaTeX compilation resolved with Tectonic 0.17.0.
8. All scientific claims rechecked against evidence; H0 ~ 171 kept as a diagnostic, not a measurement.

## Hash manifest

`FINAL_HASHES.txt` lists SHA-256 hashes for all Phase 2 files except itself (a file cannot contain its own hash). `06_REPRODUCIBILITY/phase1_hash_check.txt` records the Phase 1 verification; the single mismatch is the self-referential `FINAL_HASHES.txt` entry.
