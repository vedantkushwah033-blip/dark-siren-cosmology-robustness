# Three-Paper Completion Mission Status

Date: 2026-12-29. Status: active.

## Scope and rule compliance

- Work is confined to `three-paper-completion_20261229/`; old Paper 1, Paper 2 and Paper 3 files have not been modified.
- No branch switch, commit, push, merge or rebase has been performed.
- All new simulations and exact checks are in `code/` and `results/`.
- New results are extensions/checks, not replacements for the old manuscripts.

## Paper 1 — Finite-Catalogue Uncertainty

Completed:
- Preflight hashes and Git state recorded in `results/preflight_key_hashes.txt` and `results/preflight_git_status.txt`.
- Prior-art matrix inspected; full texts obtained for Kalomenopoulos et al. (2026), Gair et al. (2023), Essick & Farr (2022), Ma & Wang (2020), Fishbach et al. (2019), Gray et al. (2022). New full texts obtained for Borghi et al. (2026, CHIMERA/arXiv:2509.18243) and VanWyngarden et al. (2026, arXiv:2511.04786).
- SDSS DR18 SQL real catalogue access confirmed (`fulltexts/sdss_test.csv`).
- GWOSC event endpoint and GLADE+ access still unresolved; full observational dark-siren validation is blocked.
- Small-catalogue scan (R=1000, N=160–1600) completed: bias oscillates with N and depends on N mod K; parent-allocation comparison completed and shows fixed-quota N=400 bias −0.803 vs multinomial +0.230.
- Higher-replicate cluster variance comparison (m=4 R=600; m=2/8 R=300) completed; see `results/paper1_cluster_recheck.csv`.
- Six original contribution questions reassessed in `PAPER1_FINAL_COMPLETION_REPORT.md`.

Blocked:
- No independent human statistical review.
- No full observational dark-siren pipeline (real GW events + sky maps + host catalogue selection).

## Paper 2 — Finite-Validation Uncertainty and Bayesian Propagation

Completed:
- Exact relationship joint vs cut derived; misspecification counterexample computed in a Gaussian two-module model.
- Rigorous conditional Laplace approximation and regularity/failure cases documented.
- Exact count-model validation-size scan and proper-prior anchors reproduced to 1e-15 vs Tier 0 (`results/paper2_count_exact.json`).
- Four-cell logistic posterior comparison completed: Laplace-centred Gauss-Hermite vs dense grid vs MCMC vs tempered SMC vs bridge/importance (`results/paper2_logistic_quadrature.json`).
- E1/E2 definitions were absent from the old Paper 2 files; explicit definitions are given in the report.

Blocked:
- No independent human review.
- E1/E2 labels are reconstructed definitions, not old labels.

## Paper 3 — Selection Adjustment and Common-Target Comparability

Completed:
- Limiting-score/pseudo-true theory and weak-overlap theory reviewed and extended.
- Independent high-resolution pseudo-target reproduction for S0–S5 completed; targets agree with the audit within about 0.0015 (`results/paper3_independent_pseudo.json`).
- Continuous power-law weak-overlap study beyond the four-stratum toy completed (`results/paper3_weak_overlap_continuous.csv`).
- Empty-stratum exact and simulation results retained from the audit; no original 75/4000 reproduction is claimed.
- Doubly robust novelty check: no new doubly robust theorem found; standard AIPW/IPW results cover it.

Blocked:
- Original Paper 3 manuscript/script/outputs remain missing.
- No independent human review.

## Programme-wide

Completed:
- Shared architecture, duplication and discrepancy audit being consolidated.
- Bibliography verification and claim-to-evidence ledger created in `results/`.
- Final programme report written; final hash audit completed.

## Expected deliverables

- `three-paper-completion_20261229/PAPER1_FINAL_COMPLETION_REPORT.md`
- `three-paper-completion_20261229/PAPER2_FINAL_COMPLETION_REPORT.md`
- `three-paper-completion_20261229/PAPER3_FINAL_COMPLETION_REPORT.md`
- `three-paper-completion_20261229/FINAL_THREE_PAPER_PROGRAMME_COMPLETION_REPORT.md`
