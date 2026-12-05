# Paper 2 synthesis — 360,000-draw precision experiment and independent covariance reconstruction

**Date:** 2026-12-05  
**Main precision experiment:** [GitHub Actions 47489353611](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47489353611)  
**Independent raw covariance reconstruction:** [GitHub Actions 47490045927](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47490045927)  
**Dataset:** `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_second_seedset_rep10000/`

## 1. Experimental scope

Six realized finite frames (one reference frame and five rare-event frames), each with (M=1500), were evaluated at validation sizes (n=100,300,600,1000,1200,1350), with 10,000 repeated SRSWOR draws per frame and size. The result is 36 design groups and 360,000 attempt-level records.

## 2. Nonlinear sample-MLE existence

Across the 60,000 draws at each validation size:

| n | Successful fits | Failed fits | Failure rate |
|---:|---:|---:|---:|
| 100 | 49,616 | 10,384 | 17.307% |
| 300 | 59,671 | 329 | 0.548% |
| 600 | 60,000 | 0 | 0% |
| 1000 | 60,000 | 0 | 0% |
| 1200 | 60,000 | 0 | 0% |
| 1350 | 60,000 | 0 | 0% |

The failure ledger records all-zero samples, complete separation, and numerical line-search failures separately. The empirical disappearance of failures at (n\ge600) pertains only to these six realized frames.

## 3. Independent all-draw one-step covariance reconstruction

The audit independently recomputed the empirical covariance and mean of the one-step estimator from the raw 360,000 rows, then checked every matrix element and mean against the design summary. All 36 groups passed.

Across the 36 frame-by-size groups, the empirical one-step covariance trace divided by the stored exact finite-frame linearized covariance trace ranged from **0.9692 to 1.0337**. Median by validation size:

| n | Median empirical / exact one-step trace ratio | Across-frame range |
|---:|---:|---:|
| 100 | 1.0144 | 0.9936–1.0337 |
| 300 | 0.9903 | 0.9858–1.0040 |
| 600 | 1.0087 | 1.0035–1.0241 |
| 1000 | 0.9982 | 0.9824–1.0083 |
| 1200 | 1.0032 | 0.9843–1.0311 |
| 1350 | 1.0083 | 0.9692–1.0298 |

These are Monte Carlo comparisons of the exact one-step covariance identity under SRSWOR. The algebraic identity itself follows from the finite-population sample-mean covariance and linear transformation.

## 4. Nonlinear MLE versus one-step covariance on identical successful draws

The independent audit also recomputed nonlinear MLE covariance and one-step covariance using precisely the same successful-fit validation draws. This paired comparison avoids contrasting a success-conditioned MLE distribution with an unconditional one-step distribution.

| n | Median paired nonlinear-MLE / one-step trace ratio | Across-frame range |
|---:|---:|---:|
| 100 | 2.5701 | 2.3633–3.1988 |
| 300 | 2.1963 | 1.2104–2.6167 |
| 600 | 1.2820 | 1.0898–1.4699 |
| 1000 | 1.1398 | 1.0438–1.2406 |
| 1200 | 1.1088 | 1.0354–1.1841 |
| 1350 | 1.1014 | 1.0316–1.1537 |

For this experiment, the paired nonlinear-MLE covariance exceeds the one-step covariance in all 36 groups. The gap becomes smaller at higher validation fractions but remains above one. This is descriptive finite-frame evidence of nonlinear-estimator effects, not a universal variance inflation multiplier or an exact finite-sample MLE variance theorem.

## 5. Sample-Hessian certificate precision

The sample-Hessian-whitened sufficient condition passed **133/360,000 attempts** (0.03694% of attempts; 0.03808% of successful fits). It produced no certified fit failure and no observed certified remainder-bound violation; the maximum certified observed-remainder/bound ratio was 0.006290.

The reference frame accounted for 114 of the 133 passes. The five rare frames accounted for 19. This pronounced between-frame difference is another reason not to treat a pooled pass rate as a universal probability.

The condition is too conservative for practical MLE-existence classification. Its value is currently as a mathematical sufficient result and an explicit low-sensitivity diagnostic, not as a central empirical classifier.

## 6. Audit integrity

The independent raw covariance audit checked:
- all-draw one-step covariance matrix entries;
- all-draw one-step mean errors;
- success-only nonlinear MLE covariance matrix entries;
- success-only nonlinear MLE mean errors;
- status-count reconstruction;
- raw and summary SHA-256 values.

The output reports 6 scenarios, 36 groups, 360,000 raw rows, and `checks_passed: true`. The sample-Hessian certificate auditor separately verified all certificate flags, sample-Hessian transformations, remainder bounds, and attempt counts.

## 7. Scientific boundary

The fixed-frame SRSWOR identity is exact for the one-step estimator, not for the nonlinear sample MLE. The paired MLE/one-step comparison is conditional on numerical/MLE success. All reported finite-sample results are specific to the six generated frames and one-covariate logistic setup.

The simulation is a newly specified exploratory design, not a reproduction of missing original project settings. No novelty is claimed for generic survey-logistic regression, Taylor linearization, FPCs, or logistic separation. The remaining theoretical objective is a useful, rigorous remainder analysis for the nonlinear MLE under a clearly stated existence/localization event.

This synthesis is strictly Paper 2.
