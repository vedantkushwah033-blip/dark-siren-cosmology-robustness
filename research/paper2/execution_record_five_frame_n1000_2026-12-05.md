# Paper 2 execution record — extended validation fraction to n=1000

**Execution date:** 2026-12-05  
**Main run:** [GitHub Actions 47486902240](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47486902240)  
**Independent paired success-selection audit:** [GitHub Actions 47487240529](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47487240529)  
**Output directory:** research/paper2/experiments/rare_event_srswor_2026-12-05_multiframe5seed_n1000/  
**Audit:** primary raw-ledger audit passed; paired selection audit committed.

## 1. Design

The previous six-frame experiment was extended to include a validation size of (n=1000), i.e. a validation fraction of (2/3) when (M=1500). The exact design correction multiplier is (1-n/M=1/3).

- Six independently realized finite frames: one moderate-event reference and five rare-event frames.
- Four sample sizes: 100, 300, 600, and 1000.
- 10,000 SRSWOR draws per frame and sample size.
- 24 design groups and **240,000 attempted nonlinear MLE fits**.
- All-draw one-step estimate retained for every draw.
- All raw ledgers, summaries, manifests and independent audit outputs committed to this branch.

Primary run completed successfully. The independent audit index reports `checks_passed: true`, six scenario folders, 24 design groups, and 240,000 raw rows.

## 2. MLE fit failures by validation size

Across the five rare-event frames (50,000 attempted draws at each sample size):

| n | Total failures | Failure rate |
|---:|---:|---:|
| 100 | 8,435 | 16.87% |
| 300 | 121 | 0.242% |
| 600 | 0 | 0% |
| 1000 | 0 | 0% |

The 6.2% reference frame had 24 failures out of 10,000 at n=100 (0.24%) and no failures at n=300, 600, or 1000.

The larger validation fraction eliminated observed fit failures in this set of finite frames. This is a descriptive result for six generated frames, not a universal probability-of-existence guarantee.

## 3. Nonlinear MLE covariance and one-step covariance at n=1000

For each frame, the nonlinear sample-MLE covariance was compared with the one-step estimator covariance on identical successful draws. There were no MLE failures at n=1000, so the successful and all-draw sets coincide.

| Frame | Realized prevalence | MLE / one-step trace covariance ratio | One-step empirical / exact linearized trace ratio |
|---|---:|---:|---:|
| Moderate reference | 6.200% | 1.0413 | 1.0026 |
| Rare frame 1 | 1.600% | 1.1738 | 1.0020 |
| Rare frame 2 | 1.867% | 1.1393 | 1.0047 |
| Rare frame 3 | 1.733% | 1.1501 | 1.0100 |
| Rare frame 4 | 1.933% | 1.1630 | 0.9842 |
| Rare frame 5 | 2.067% | 1.1180 | 0.9937 |

Across the five rare frames, the paired nonlinear-MLE/one-step ratio ranges from **1.1180 to 1.1738** (median 1.1501). By contrast, the all-draw one-step covariance trace ratio remains between 0.9842 and 1.0100. This continues to distinguish the exact one-step design covariance from the finite-sample nonlinear-MLE covariance.

The paired audit records the full covariance matrices, coefficient mean errors, sample counts, and raw/summary hashes in `selection_conditioning_audit.csv/json`.

## 4. Interpretation

The n=1000 results add two useful pieces of evidence:

1. Increasing validation size from 600 to 1000 eliminated observed MLE failures in these six frames.
2. Despite zero fit failures at n=1000, the nonlinear MLE covariance remained 11.8%–17.4% above the one-step covariance in the five rare frames. Thus the covariance gap is not solely explained by conditioning on successful fits; nonlinear curvature/remainder effects remain visible even when all draws yield finite estimates.

The empirical one-step covariance stays close to its exact SRSWOR covariance formula. Those trace ratios are finite Monte Carlo checks, not the proof of the identity.

## 5. Durable files

Folder:
`research/paper2/experiments/rare_event_srswor_2026-12-05_multiframe5seed_n1000/`

Contains six scenario subdirectories, each with:
- `replicate_estimates.csv`;
- `design_summary.csv`;
- `manifest.json`;
- `independent_audit.json`.

Top-level:
- `experiment_index.json`;
- `independent_audit_index.json`;
- `selection_conditioning_audit.csv`;
- `selection_conditioning_audit.json`.

The raw tables include all 240,000 fits and the all-draw one-step coefficient estimates. Checksums are recorded in every manifest.

## 6. Limits

- Six finite frames do not characterize a general frame-generation distribution.
- The logistic model has one continuous covariate plus an intercept.
- Separation detection is specialized to that one-dimensional design.
- No exact finite-sample variance formula for the nonlinear MLE is claimed.
- This is a new exploratory synthetic experiment, not a reproduction of the unavailable original project simulation.
- No novelty claim is established.

This is strictly Paper 2: finite validation sampling, logistic-MLE existence, and coefficient uncertainty under SRSWOR.
