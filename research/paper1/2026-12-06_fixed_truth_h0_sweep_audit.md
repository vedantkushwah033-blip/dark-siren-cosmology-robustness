# Paper 1 — Fixed-truth H0 sweep and conditional calibration

**Date:** 2026-12-06  
**Branch:** `research/paper1-independent-artifact-audit-20261205`  
**Workflow run:** `47647319954`  
**Job:** `146075122525` (`reconcile`, success)  
**Head commit:** `402f2404b570faccbf93e50a967393c479c7c965`

## Design

The joint SBC experiment showed good global prior-predictive calibration, but its exploratory H0-stratified results suggested substantial conditional variation. I therefore ran a dedicated fixed-truth sweep:

- H0 values: 30, 70, 150, 230, 290 km s⁻¹ Mpc⁻¹.
- 10 fixed parent populations, each with 100 event realizations per H0.
- 1,000 replicates per H0; 5,000 total.
- Four detected events per replicate.
- Uniform inference prior H0 ∼ Uniform(20,300).
- 561-point posterior grid (spacing 0.5).
- Same finite-parent host mixture, host-rate weights, Gaussian distance uncertainty, and selection normalization as the parent-oracle benchmark.

This is fixed-truth repeated-sampling coverage at selected parameter values, not SBC.

## Results

| True H0 | Mean median bias | RMSE | 68% coverage | 90% coverage | 95% coverage |
|---:|---:|---:|---:|---:|---:|
| 30 | +2.30 | 7.08 | 0.660 | 0.872 | 0.924 |
| 70 | +5.69 | 17.72 | 0.664 | 0.906 | 0.944 |
| 150 | +17.92 | 41.02 | 0.623 | 0.873 | 0.941 |
| 230 | −3.55 | 28.98 | 0.898 | 0.978 | 0.985 |
| 290 | −44.09 | 48.19 | 0.126 | 0.853 | 0.957 |

Parent-cluster bootstrap 95% intervals (10 parent clusters, 50,000 resamples) show:
- H0=70: 68% coverage [0.642,0.687], 90% [0.893,0.922], 95% [0.932,0.958].
- H0=150: 68% coverage [0.599,0.651], 90% [0.853,0.889], 95% [0.932,0.950].
- H0=290: 68% coverage [0.103,0.147], 90% [0.835,0.872], 95% [0.948,0.966].

The upper-bound case H0=290 is only 10 units below the prior's upper limit 300. Its severe 68% undercoverage and −44.1 median bias are consistent with a strong prior-boundary/truncation effect; it should not be presented as evidence of a general likelihood failure. The H0=230 overcoverage and H0=150 undercoverage show that conditional fixed-truth behaviour varies substantially across the support.

## Pooled fixed-H0=70 estimate

The new H0=70 sweep contributes 1,000 independent replicates on the same 10 parent populations as the earlier 2,000-replicate H0=70 reconciliation run. Pooling the two streams gives 3,000 replicates:

| Metric | Pooled estimate |
|---|---:|
| Mean median bias | +6.398 km s⁻¹ Mpc⁻¹ |
| RMSE | 19.301 km s⁻¹ Mpc⁻¹ |
| 68% coverage | 0.6493 |
| 68% parent-cluster bootstrap 95% interval | [0.6357, 0.6633] |
| 90% coverage | 0.8863 |
| 90% parent-cluster bootstrap 95% interval | [0.8770, 0.8977] |
| 95% coverage | 0.9343 |
| 95% parent-cluster bootstrap 95% interval | [0.9250, 0.9447] |

At H0=70, the pooled cluster-bootstrap intervals are below nominal at all three levels. The 1,000-replicate sweep alone is closer to nominal, but pooling independent event streams yields a more precise estimate. This is a modest but persistent fixed-truth undercoverage signal for this parent frame and four-event design.

## Reconciliation with global SBC

The separate 2,000-replicate joint SBC experiment has global posterior-CDF PIT mean 0.501 and KS p=0.828, with prior-averaged interval coverage 0.6665 / 0.8925 / 0.9395. That result is compatible with the conditional fixed-truth findings: global prior averaging can conceal H0-dependent bias and coverage variation. A global SBC pass must not be interpreted as uniform frequentist coverage at every fixed H0.

The H0=290 boundary result is especially influential in the conditional sweep and requires careful separation from interior-H0 performance. The H0=70 pooled estimate is the most relevant comparison to the earlier fixed-truth calibration campaign.

## Paper 1 implications

1. The finite-parent selection-normalized model passes a first global prior-predictive SBC check.
2. The event generator and conditional finite-parent mixture pass the separate 8,000-distance PIT check.
3. Doubling the H0 grid from 281 to 561 points does not change any coverage classifications in the 2,000-replicate fixed-H0=70 sample.
4. Despite these checks, fixed-truth posterior intervals show modest undercoverage at H0=70 and pronounced H0-dependent variation across the prior support.
5. The next model investigation should focus on how the selection-normalized likelihood's shape, event count, prior support, and host-rate assumptions interact as H0 changes. Do not claim that global SBC alone proves fixed-truth calibration.

## GitHub artifact and verification

- Artifact ID: `15987052573`
- Artifact name: `paper1-parent-oracle-reconciliation-2026-12-05`
- Size: 1,107,885 bytes
- GitHub SHA-256: `23d1140d7f39c9e63979f2b99dbe91c68b8284713bd2667c8fd748002d05841f`
- Expiry: 2027-03-06

The downloaded ZIP contains the 5,000-row H0-sweep replicate CSV, 50-row parent summary, five-row H0 summary, design JSON, and the earlier fixed-parent, grid, PIT, and SBC outputs. Every file listed in every output manifest was independently re-hashed and matched.

H0-sweep data hashes:
- `fixed_truth_h0_sweep_replicates.csv`: `4840b3bb806c591ba7f6ecbb6cc5f928127feecd177a99feed7408f40665a5c5`
- `fixed_truth_h0_sweep_parent_summary.csv`: `c9145abfad578b2403762487524c84a7aae0b00ad51cd2edb98dbf5a21d2637e`
- `fixed_truth_h0_sweep_summary.csv`: `22612e4aa5a5657351868778a22536b696951938fe00e092da1920c3542f26b2`
- `fixed_truth_h0_sweep_design.json`: `6cc3b23633b6b602333ee220888c36833f26575d9340584b359bcb8babfdf57c`

The full 5,000-row raw output is archived in the GitHub Actions artifact for 90 days. Aggregate, parent-level, and pooled H0=70 results are committed in this branch.

## Reproducibility

- Script: `scripts/run_paper1_fixed_truth_h0_sweep.py`
- Workflow: `.github/workflows/paper1-parent-oracle-reconciliation.yml`
- No changes to `main`.
