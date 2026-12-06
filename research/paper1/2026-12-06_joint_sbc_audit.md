# Paper 1 — Joint prior-predictive simulation-based calibration

**Date:** 2026-12-06  
**Branch:** `research/paper1-independent-artifact-audit-20261205`  
**Workflow run:** `47645689703`  
**Job:** `146069974242` (`reconcile`, success)  
**Head commit:** `ad08abd2982b7f9e1abe0aa950955d7f5ad87ba9`

## Design

This is a genuine joint prior-predictive SBC experiment, separate from the fixed-truth H0=70 repeated-sampling study:

1. Draw H0 independently from the same Uniform(20,300) prior used by inference.
2. Conditional on each fixed parent population and drawn H0, generate four detected GW distances from the finite-parent host mixture with the declared one-sided detection threshold.
3. Evaluate the selection-normalized multi-event posterior on a 561-point grid (spacing 0.5).
4. Calculate the posterior CDF at the generating H0 and assess its distribution, plus equal-tailed interval coverage.

There are 10 fixed parent populations and 200 prior-predictive replicates per parent (2,000 total).

## Global SBC results

| Diagnostic | Result |
|---|---:|
| Posterior-CDF PIT mean | 0.50096 |
| Posterior-CDF PIT variance | 0.08527 |
| PIT KS statistic | 0.01392 |
| PIT KS p-value | 0.82790 |
| 68% interval coverage | 0.6665 (1,333/2,000) |
| 68% Wilson 95% interval | [0.6455, 0.6868] |
| 90% interval coverage | 0.8925 (1,785/2,000) |
| 90% Wilson 95% interval | [0.8782, 0.9053] |
| 95% interval coverage | 0.9395 (1,879/2,000) |
| 95% Wilson 95% interval | [0.9282, 0.9491] |
| Parent-cluster bootstrap 95% interval, 68% coverage | [0.6545, 0.6790] |
| Parent-cluster bootstrap 95% interval, 90% coverage | [0.8780, 0.9070] |
| Parent-cluster bootstrap 95% interval, 95% coverage | [0.9275, 0.9510] |

The global posterior-CDF PIT is consistent with Uniform(0,1), and the parent-cluster bootstrap intervals include nominal coverage at all three levels (the 95% interval only narrowly includes 0.95). This supports prior-predictive calibration of the implemented posterior under this synthetic model and prior.

## Important distinction: global SBC does not imply conditional fixed-H0 calibration

I also stratified the 2,000 prior-predictive replicates into eight equal-width H0 bins. This was an exploratory, post-hoc diagnostic, not a pre-registered test. The pattern is strongly heterogeneous: mean posterior-CDF PIT is below 0.5 over much of the lower/middle prior range and rises above 0.5 near the upper boundary; posterior-median bias changes sign. For example:

- H0 in [55,90): n=253, PIT mean 0.425, 68% coverage 0.660, 90% coverage 0.846, 95% coverage 0.905, mean median bias +9.43.
- H0 in [125,160): n=252, PIT mean 0.395, 68% coverage 0.607, mean median bias +20.16.
- H0 in [265,300): n=280, PIT mean 0.831, 68% coverage 0.454, mean median bias −38.82.

These conditional patterns can coexist with globally uniform SBC PIT because opposite H0-dependent distortions average over the prior. They are especially important for interpretation: global prior-averaged calibration must not be used to claim nominal frequentist coverage at every fixed H0. The H0=70 fixed-truth campaign remains a separate target.

The binning was exploratory and the extreme upper-prior region has finite-sample and boundary effects. The fixed-truth H0 sweep now in the workflow is intended to provide an independent, controlled assessment at selected H0 values.

## Scientific interpretation for Paper 1

- The exact finite-parent selected likelihood passes a first global prior-predictive SBC check at 2,000 replicates.
- The fixed-truth H0=70 experiment still reports 68% coverage 0.642 (from the separate 2,000-replicate campaign); this is not contradicted by global SBC.
- Conditional coverage appears to vary materially across H0, so the paper must distinguish prior-averaged calibration from fixed-parameter coverage.
- This does not establish performance for real catalogues or LVK/GWTC data.
- This SBC result does not address finite-validation IPW or inclusion-model misspecification; those remain the core Paper 1 comparison.

## Artifact verification

GitHub artifact:
- ID: `15985834765`
- Name: `paper1-parent-oracle-reconciliation-2026-12-05`
- Size: 689,824 bytes
- GitHub SHA-256: `ba572b811302e6bc11a00f4f7aeaa53ef64e83c51e200f9fb4b87dca4566bd1d`
- Expiry: 2027-03-06

The ZIP was downloaded and inspected. All four output manifests (fixed-parent reconciliation, grid resolution, conditional-mixture PIT, and joint SBC) passed SHA-256 verification. The SBC files contain 2,000 replicate rows and 10 parent summaries. Hashes:
- `sbc_replicates.csv`: `cdb33e753eb20a63c9c7bf4d12225dd74e1ee0089506ab3365fc8e5dfeeae56b`
- `sbc_parent_summary.csv`: `c0285cb6cbd5118e0f879a1f0b90e2ba8600729b0513040b5b6a6f2649ed9075`
- `sbc_summary.json`: `2de5259bd4cb2a493783d840617f5cbf36c4583e365040517d07b774eafa0020`

The full replicate-level data is archived in the GitHub Actions artifact for 90 days. Summary and parent-level results are committed separately.

## Reproducibility

- Script: `scripts/run_paper1_joint_sbc_oracle.py`
- Workflow: `.github/workflows/paper1-parent-oracle-reconciliation.yml`
- No changes to `main`.
