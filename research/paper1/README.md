# Paper 1 — Robust Galaxy-Host Reconstruction for Dark-Siren Cosmology under Catalogue Incompleteness

This directory is exclusively for Paper 1. Work on Paper 2 (finite-population validation uncertainty) and Paper 3 (Bayesian missing-population hierarchy) is outside this research branch.

## Start here

- [Experiment and artifact ledger](EXPERIMENT_LEDGER_2026-12-05.csv)

- [Current research status](PAPER1_CURRENT_STATUS_2026-12-05.md)
- [Full independent artifact and calibration audit](2026-12-05_independent_artifact_and_parent_oracle_audit.md)
- [Data and reproducibility index](data/README_same_parent_oracle_replication.md)

## Main scientific question

How do finite validation and misspecification of galaxy-catalogue inclusion probabilities affect reconstructed galaxy-host distributions and the calibration of selection-normalized multi-event dark-siren H0 inference?

## Main findings to date

1. The synthetic finite-parent selected-event generator passes a selected-event PIT check on 16,000 distances across two independent streams.
2. Full-parent oracle calibration is close to nominal in the 4,000-event follow-up, with a positive median bias that decreases as the number of detected events increases.
3. Across three independent 16-event streams (1,800 event sets), 68% and 95% interval coverage are close to nominal; 90% coverage is modestly low (0.881, parent-cluster 95% interval 0.866–0.897).
4. In the original 600-cell IPW campaign paired to the exact same-event oracle, median-bias differences are unresolved under correctly specified γ=0 but shift significantly in opposite directions under γ=-1 and γ=+1.
5. Weight diagnostics are not universal predictors: the association between minimum ESS and absolute H0 median-bias difference reverses with the sign of inclusion-model misspecification.

These are synthetic benchmark findings only, not real LVK/GWTC measurements or observational H0 estimates.

## Reproducibility scripts

- `scripts/replay_paper1_original_parent_oracle.py` — exact original parent/event replay.
- `scripts/run_paper1_same_parent_oracle_replication.py` — independent full-parent event-count simulations.
- `scripts/audit_paper1_selected_event_pit.py` — selected-event PIT validation.
- `scripts/audit_paper1_density_pilot_full_bandwidth.py` — full-bandwidth density-pilot contrasts and ESS summaries.
- `scripts/summarize_paper1_event_count_streams.py` — pooled event-count summaries with parent-cluster bootstrap.
- `scripts/compare_paper1_ipw_to_same_event_oracle.py` — paired estimated-IPW versus parent-oracle analysis.
- `scripts/audit_paper1_weight_diagnostic_predictive_value.py` — exploratory weight-diagnostic associations.

## Permanent raw archive

- `raw_archive/workflow_run_47490719784/` — full raw oracle and event-count outputs, PIT data, and pooled summaries.
- `raw_archive/workflow_run_47492103132/` — original 600-cell paired IPW-oracle cell results, summaries, and archived weight-diagnostic correlations.

The original 475.7 MB IPW source artifact remains in GitHub Actions run `44411667480` (artifact `14485703115`); derived paired outputs are permanently archived in this repository.

## Host-density reconstruction pilot

- [Three-floor density pilot readout](../../docs/corrected_three_floor_density_pilot_readout_2026-11-14.md)
- Full fixed-bandwidth paired contrasts: `data/2026-12-05_density_pilot_full_bandwidth_paired_contrasts.csv`
- Summary of bandwidth-robust findings: `data/2026-12-05_density_pilot_full_bandwidth_summary.json`
- Raw ZIP artifacts: `raw_archive/density_pilot/floor_000.zip`, `floor_010.zip`, and `floor_025.zip` (permanently archived in the Paper 1 research branch).

The full-bandwidth density-pilot archive also includes reproducible `weight_diagnostic_summary.csv` and `density_iae_by_floor.csv` under `raw_archive/density_pilot/derived_full_bandwidth_audit/`.

## Active computation

A fresh 100-replicate host-density reconstruction campaign is running in GitHub Actions (run `47494370392`), covering catalogue floors 0.00, 0.10, and 0.25 with a new seed schedule. Its outputs will be added to the experiment ledger and archived as soon as the run completes.


## 2026-12-06 oracle identifiability update

The extended 14,000-replicate fixed-truth H0 sweep and 1,000-replicate-per-H0 prior-support sensitivity outputs are permanently archived under `raw_archive/2026-12-06_oracle_calibration/`. The analytic H0→∞ likelihood limit explains the strong upper-prior sensitivity in the high-H0 regime. See [the extended conditional calibration and asymptote audit](2026-12-06_extended_conditional_calibration_audit.md).

A new 300-replicate, 1,800-cell paired IPW-versus-same-event-oracle campaign is running in GitHub Actions (run `47657482050`). It uses the established H0=70 interior regime, gamma {-1,0,+1}, and validation sizes {100,500}. No new IPW performance claim will be made until the run's cell audits and same-event pairing checks pass.


## Weight-diagnostic validation (2026-12-06)

The 100-replicate paired IPW/oracle data have now been evaluated using five-fold grouped cross-validation, holding out complete parent/event replicate groups. ESS and maximum normalized weight add some discrimination for 68% noncoverage (AUC gain 0.094; cluster-bootstrap 95% CI [0.012, 0.174]), but Brier/log-loss gains are not conclusive and prediction of absolute median-bias error does not materially improve. Treat these metrics as exploratory warning signals, not universal thresholds. Full details and raw outputs: `raw_archive/2026-12-11_weight_diagnostic_grouped_cv_100rep/`.


## Curvature-dependent diagnostic model (2026-12-06)

A second grouped-CV analysis allowing ESS and maximum-weight diagnostic slopes to vary by gamma curvature improved prediction of absolute IPW-minus-oracle median-bias error (MAE 2.496 → 2.231; replicate-cluster 95% interval for the change [−0.360, −0.176]) and increased 68%/90% noncoverage AUC. Brier/log-loss calibration remained inconclusive and 95% noncoverage discrimination did not improve clearly. This is promising but exploratory at 100 replicate groups; the 300-replicate campaign must replicate it before any strong claim. See `raw_archive/2026-12-13_weight_diagnostic_interaction_cv_100rep/`.
