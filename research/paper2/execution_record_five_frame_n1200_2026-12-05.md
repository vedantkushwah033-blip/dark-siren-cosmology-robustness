# Paper 2 execution record — six-frame n=1200 SRSWOR sensitivity

**Execution date:** 2026-12-05  
**Main experiment and independent raw-data audit:** [GitHub Actions 47487582101](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47487582101)  
**Paired success-selection audit:** [GitHub Actions 47487704894](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47487704894)  
**Output directory:** `research/paper2/experiments/rare_event_srswor_2026-12-05_multiframe5seed_n1200/`  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`

## 1. Design and provenance

The validation fraction was increased to (n/M=0.8), with (M=1500), (n=1200), and finite-population multiplier (1-n/M=0.2).

Six already established finite-frame realizations were studied:
- one 6.20% prevalence reference frame;
- five rare frames with realized prevalence between 1.60% and 2.07%.

Each frame had 10,000 independent SRSWOR draws, for **60,000 nonlinear MLE attempts and raw replicate rows**. Python 3.12.16 and NumPy 2.5.5 were used. The full raw ledgers, summaries, per-frame manifests, and independent audit reports have all been committed to the Paper 2 branch.

The estimand remains conditional on each realized finite frame. This experiment is a new explicitly specified synthetic design, not a reproduction of the missing original simulation.

## 2. Fit existence

There were **zero failed nonlinear-MLE fits in all 60,000 draws** across the six frames at (n=1200). This is consistent with the earlier n=600 and n=1000 batches, which also recorded zero failures, but does not establish a universal existence guarantee.

## 3. Paired nonlinear MLE versus one-step covariance

The post-hoc paired audit compares the nonlinear MLE and the one-step estimator on the same successful validation draws. Since all fits succeeded, this is also the all-draw comparison.

| Frame | Realized prevalence | Nonlinear MLE / one-step trace covariance ratio |
|---|---:|---:|
| Moderate reference | 6.200% | 1.0350 |
| Rare frame 1 | 1.600% | 1.1383 |
| Rare frame 2 | 1.867% | 1.1169 |
| Rare frame 3 | 1.733% | 1.1159 |
| Rare frame 4 | 1.933% | 1.1323 |
| Rare frame 5 | 2.067% | 1.0922 |

For the five rare frames, the paired covariance ratios range from **1.0922 to 1.1383**, with median **1.1169**. The nonlinear-MLE empirical covariance is therefore still above the one-step covariance in every rare frame at an 80% validation fraction, even though all 60,000 fits succeeded.

The moderate reference ratio is 1.0350.

## 4. One-step covariance identity check

The one-step estimator is
[
\tilde\beta_S=\hat\beta_F+A_M^{-1}\bar u_S,
]
whose conditional SRSWOR covariance is exactly
[
\operatorname{Var}_d(\tilde\beta_S\mid F_M)
=\frac{1-n/M}{n}A_M^{-1}S_{u,M}A_M^{-1}.
]

The empirical all-draw one-step trace covariance divided by the exact linearized trace covariance was:

| Frame | Empirical / exact linearized trace ratio |
|---|---:|
| Moderate reference | 0.9976 |
| Rare frame 1 | 1.0223 |
| Rare frame 2 | 0.9904 |
| Rare frame 3 | 0.9809 |
| Rare frame 4 | 0.9915 |
| Rare frame 5 | 1.0042 |

The ratios range from 0.9809 to 1.0223. These are finite Monte Carlo checks of the exact algebraic identity; the identity itself follows from the covariance of an SRSWOR finite-population sample mean.

## 5. Independent validation and durable storage

The primary independent audit index reports `checks_passed: true`, 6 scenario folders, 6 design groups, and 60,000 raw rows. It reconstructed:
- attempted, successful, and failed counts;
- nonlinear-MLE covariance entries and mean errors;
- all-draw one-step covariance entries and mean errors;
- SHA-256 hashes for raw and summary data.

The paired audit was run separately and saved:
- `selection_conditioning_audit.csv`;
- `selection_conditioning_audit.json`.

Its matched-draw results are the basis of the nonlinear-MLE / one-step ratios above.

## 6. Interpretation

This batch strengthens the evidence that:
1. At high validation fractions in these six frames, the unpenalized sample logistic MLE was numerically obtained in every draw.
2. The exact one-step SRSWOR covariance is numerically reproduced closely by 10,000 draws per frame.
3. The nonlinear sample-MLE covariance still exceeds the one-step covariance by roughly 9%–14% in the rare frames, despite the absence of fit failures.

The third point is evidence of a nonlinear estimator remainder in these finite-frame designs, not evidence for a universal correction factor or an exact nonlinear-MLE variance identity. A formal theorem still requires a useful existence/localization event and an (L^2) bound on the nonlinear remainder.

All work remains exclusively Paper 2. No galaxy-host reconstruction or Bayesian missing-population modelling is developed.
