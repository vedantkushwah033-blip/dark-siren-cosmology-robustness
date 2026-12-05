# Paper 2 — second-seed rare-event sensitivity record

**Execution date:** 2026-12-05  
**Successful GitHub Actions run:** [47486055452](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47486055452)  
**Output directory:** research/paper2/experiments/rare_event_srswor_2026-12-05_second_seed/  
**Audit status:** Passed; data committed to this branch.

## 1. Design extension

This execution repeated the two earlier rare-event finite-frame designs and added a second independently generated frame at the rare 1.5% generator coefficients.

- Population size: M=1500.
- 10,000 SRSWOR validation draws at each n=100, 300, and 600.
- One-step estimates were recorded for every draw, including samples where the nonlinear MLE did not exist.
- Total: 90,000 attempted nonlinear sample-MLE fits / raw replicate rows.

| Scenario | Seed | Generator beta | Realized events | Realized prevalence |
|---|---:|---:|---:|---:|
| rare_6pct | 20261206 | (-3.0, 0.9) | 93 | 6.20% |
| rare_1_5pct | 20261207 | (-4.5, 0.9) | 24 | 1.60% |
| rare_1_5pct_seed2 | 20261208 | (-4.5, 0.9) | 28 | 1.8667% |

## 2. Second rare 1.5% frame: MLE failures

| Validation n | Attempts | Failed fits | Failure rate | Failure breakdown |
|---:|---:|---:|---:|---|
| 100 | 10,000 | 1,624 | **16.24%** | 1,418 all-zero; 202 complete separation; 4 numerical line-search failures |
| 300 | 10,000 | 27 | 0.27% | 20 all-zero; 7 complete separation |
| 600 | 10,000 | 0 | 0% | none |

The first rare 1.5% frame (seed 20261207, realized prevalence 1.60%) had failure rates of 21.48%, 0.42%, and 0% at n=100,300,600. The second frame (1.8667% realized prevalence) had 16.24%, 0.27%, and 0%. These results are consistent with strong finite-sample dependence of MLE existence on validation size and realized frame, but two frames are not enough to estimate a general frame-to-frame failure-rate distribution.

## 3. Nonlinear MLE covariance versus one-step covariance

Nonlinear MLE empirical covariance is computed among successful fits only; it is therefore success-conditional whenever any fit failures occur.

| Rare 1.5% frame | n | MLE success-only trace ratio | Batch MC SE | One-step all-draw trace ratio | Batch MC SE |
|---|---:|---:|---:|---:|---:|
| seed 20261207 | 100 | 3.0653 | 0.1897 | 1.0017 | 0.0143 |
| seed 20261207 | 300 | 2.4589 | 0.1548 | 0.9831 | 0.0132 |
| seed 20261207 | 600 | 1.3469 | 0.0281 | 0.9748 | 0.0109 |
| seed 20261208 | 100 | 1.8100 | 0.1014 | 1.0190 | 0.0148 |
| seed 20261208 | 300 | 1.6966 | 0.0357 | 0.9996 | 0.0125 |
| seed 20261208 | 600 | 1.2667 | 0.0197 | 1.0028 | 0.0112 |

The second finite frame has a lower success-conditional nonlinear-MLE covariance ratio than the first, but both remain above one across all three sample sizes. Do not infer a universal inflation correction: these are two realized frames, and success conditioning is consequential at n=100 and 300.

The one-step estimate is defined on every validation draw. Its covariance identity is exact algebraically under SRSWOR; these empirical trace ratios are finite-replicate numerical checks, not the theorem itself.

## 4. Independent audit and durable records

All nine experiment groups (three scenarios × three validation sizes) passed independent reconstruction checks:
- raw attempt counts;
- fit success/failure totals and status counts;
- nonlinear-MLE success-only covariance entries and mean errors;
- all-draw one-step covariance entries and mean errors;
- SHA-256 checksums against scenario manifests.

The audit index reports checks_passed: true and 90,000 raw rows. The files in the second-seed output directory include:
- per-scenario raw replicate_estimates.csv;
- per-scenario design_summary.csv;
- per-scenario manifest.json;
- per-scenario independent_audit.json;
- top-level experiment_index.json and independent_audit_index.json.

The third scenario's raw SHA-256 is e7d5cf4a35bdbede57b60996a5650e8755b9dff63520197d1a03a85d0671839b; its summary SHA-256 is eabe6e175abbe243d9c8f8c92cfda86487943dc414dbbf42c0ff15a4278ac5e1.

## 5. Scientific interpretation

This sensitivity run shows that the conditional finite-frame logistic-MLE fit-failure rate and successful-fit covariance summaries vary across realized rare-event frames. It reinforces the need to:
1. report the attempt denominator and non-existence/separation frequency;
2. distinguish unconditional design draws from summaries conditional on a finite successful MLE;
3. use the one-step estimator to verify the exact finite-population covariance identity;
4. prove the nonlinear-MLE approximation only on a stated existence/localization event, with an explicit remainder bound.

This remains a new exploratory synthetic study, not reproduction of the unavailable original simulation. No Paper 1 or Paper 3 topic is developed.
