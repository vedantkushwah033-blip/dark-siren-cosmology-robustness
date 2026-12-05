# Paper 2 execution record — six-frame n=1350 SRSWOR sensitivity

**Execution date:** 2026-12-05  
**Main experiment and independent raw-ledger audit:** [GitHub Actions 47487784585](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47487784585)  
**Paired success-selection audit:** [GitHub Actions 47487979726](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47487979726)  
**Output directory:** `research/paper2/experiments/rare_event_srswor_2026-12-05_multiframe5seed_n1350/`  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`

## 1. Design

This batch increases the validation fraction to (n/M=0.9), with (M=1500), (n=1350), and the exact design multiplier (1-n/M=0.1).

Six finite frames were used: one 6.20% prevalence reference frame and five rare frames with realized prevalences from 1.60% to 2.07%. There were 10,000 repeated SRSWOR draws per frame, for **60,000 attempted fits**. The generator, frame seeds, and estimator definition are unchanged from the earlier six-frame batches; this n=1350 design has a separate output archive.

## 2. Fit existence

All **60,000 of 60,000** nonlinear sample-MLE fits succeeded. There were no all-zero, all-one, complete-separation, or numerical line-search failures at this validation fraction in the six realized frames.

This is finite simulation evidence for these frames, not a universal MLE-existence theorem.

## 3. Paired nonlinear MLE versus one-step covariance

The paired audit computes the covariance of the nonlinear MLE and the one-step estimator on identical successful validation draws.

| Frame | Realized prevalence | MLE / one-step trace covariance ratio |
|---|---:|---:|
| Moderate reference | 6.200% | 1.0301 |
| Rare frame 1 | 1.600% | 1.1050 |
| Rare frame 2 | 1.867% | 1.1071 |
| Rare frame 3 | 1.733% | 1.0962 |
| Rare frame 4 | 1.933% | 1.1112 |
| Rare frame 5 | 2.067% | 1.0746 |

For the five rare frames, the paired ratio ranges from **1.0746 to 1.1112**, with median **1.1050**. The moderate reference is 1.0301.

Thus, at a 90% validation fraction, the nonlinear-MLE covariance remains above the one-step covariance in all six frames, although the paired discrepancy is smaller than in the lower validation-fraction experiments.

## 4. One-step covariance identity check

For the one-step estimator (	ilde\beta_S=hat\beta_F+A_M^{-1}\bar u_S), the exact conditional design covariance under SRSWOR is
[
V_{lin}(n)=\frac{1-n/M}{n}A_M^{-1}S_{u,M}A_M^{-1}.
]

The all-draw one-step empirical trace covariance divided by the exact linearized trace covariance was:

| Frame | Empirical / exact linearized trace ratio |
|---|---:|
| Moderate reference | 1.0091 |
| Rare frame 1 | 0.9730 |
| Rare frame 2 | 1.0097 |
| Rare frame 3 | 0.9876 |
| Rare frame 4 | 0.9732 |
| Rare frame 5 | 0.9933 |

Across the six frames, these finite Monte Carlo ratios range from 0.9730 to 1.0097. The exact one-step covariance statement is algebraic; these estimates are only a 10,000-draw numerical check.

## 5. Data integrity and independent reconstruction

The primary workflow independently reconstructed all six raw groups before committing results. The audit index reports:
- `checks_passed: true`;
- six scenario folders;
- six design groups;
- 60,000 raw replicate rows;
- reconstructed nonlinear-MLE covariance entries and mean errors;
- reconstructed all-draw one-step covariance entries and mean errors;
- manifest SHA-256 checksums verified.

The paired audit then reconstructed MLE and one-step covariance matrices on matching successful draws and saved `selection_conditioning_audit.csv/json`.

All raw ledgers, group summaries, manifests, and both audit layers are committed to the Paper 2 branch.

## 6. Interpretation

The sequence of high validation fractions now has a consistent descriptive pattern in these six finite frames:
- at n=1000, rare-frame paired MLE/one-step trace ratios: 1.1180–1.1738;
- at n=1200: 1.0922–1.1383;
- at n=1350: 1.0746–1.1112.

The gap decreases as the validation sample approaches the full frame, but it remains above one in every rare frame at n=1350. This suggests that a nonlinear remainder remains relevant even with a high validation fraction and no observed MLE failures. It does not prove monotone convergence for all frames or establish a universal variance multiplier.

The all-draw one-step covariance ratios remain close to one at each fraction, in line with the exact SRSWOR covariance identity.

## 7. Scope and limitations

- Six frames are insufficient to characterize the full regenerated-frame distribution.
- The model has one continuous covariate and an intercept.
- The separation diagnostic is specific to that one-dimensional design.
- No exact finite-sample variance identity for the nonlinear MLE is claimed.
- The experiment is a new synthetic design, not reproduction of the missing original project simulation.
- This is strictly Paper 2; no Paper 1 or Paper 3 analysis is developed.
