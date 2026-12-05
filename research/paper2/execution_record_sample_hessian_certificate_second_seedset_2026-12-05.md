# Paper 2 execution record — sample-Hessian certificate, independent second frame set

**Execution date:** 2026-12-05  
**Successful experiment and independent-audit run:** [GitHub Actions 47489052104](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47489052104)  
**Output directory:** `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_second_seedset/`  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`

## 1. Frozen design

This companion run tests the same Section 15 sample-Hessian-whitened certificate on six new independently generated finite frames:
- one moderate-prevalence reference frame (seed 20261217);
- five rare-event frames (seeds 20261212–20261216).

Each frame has (M=1500). The experiment used (n=100,300,600,1000,1200,1350), with 2,000 independent SRSWOR validation draws per cell. Total: 36 design groups and **72,000 attempted sample MLE fits**.

The raw attempt-level data now include a SHA-256 fingerprint of the selected validation-unit IDs, the sample Hessian matrix entries, score means, whitened score vector, eigenvalue and condition number, certificate inputs and decision, nonlinear-MLE status, and observed remainder (when defined).

## 2. Fit-status accounting

Across 72,000 draws:
- 69,877 sample MLE fits succeeded;
- 2,123 failed;
- 1,885 samples were all-zero;
- 225 were completely separated;
- 13 had numerical line-search failures.

The independent auditor reconciled every status count and independently reconstructed the sample-Hessian eigensystem, inverse-square-root score vector, remainder and certificate flags.

## 3. Certificate results

The sufficient condition
[
4.1L_S\|v_S\|_2\le\frac12
]
passed **21 of 72,000 draws** (0.0292% overall; 0.0301% of successful sample-MLE fits).

| Frame | n | Certified draws | Pass rate |
|---|---:|---:|---:|
| rare seed 20261213 | 1200 | 1/2000 | 0.05% |
| rare seed 20261213 | 1350 | 1/2000 | 0.05% |
| rare seed 20261215 | 1000 | 1/2000 | 0.05% |
| rare seed 20261215 | 1350 | 1/2000 | 0.05% |
| reference seed 20261217 | 100 | 1/2000 | 0.05% |
| reference seed 20261217 | 1000 | 2/2000 | 0.10% |
| reference seed 20261217 | 1200 | 5/2000 | 0.25% |
| reference seed 20261217 | 1350 | 9/2000 | 0.45% |

The condition did not pass in the remaining 28 design cells. Compared with the first six-frame sample-Hessian experiment (12/72,000 passes), the second frame set passed 21/72,000. The pass fraction remains extremely low and appears frame-dependent.

## 4. Certified-result checks

Across all 21 certified draws:
- zero had mathematical non-existence (all-zero/all-one or complete separation);
- zero had numerical line-search failure;
- zero violated the stated sample-information-norm remainder bound.

The maximum observed certified remainder/bound ratio was **0.006015**. The independent auditor reconstructed:
- the sample Hessian eigenvalues and condition number from the stored matrix entries;
- the sample-Hessian inverse-square-root score vector and its norm from stored score means;
- the certificate pass/fail flag and remainder bound;
- the actual standardized remainder from the sample Hessian, finite-frame target, and nonlinear MLE estimate;
- all fit-status counts, membership-hash formats, and raw/summary checksums.

The independent audit index reports `checks_passed: true`, six scenarios, 36 groups, and 72,000 raw rows.

## 5. Interpretation

This second independent frame set confirms that the sample-Hessian-whitened criterion is non-vacuous in some cells but still certifies only about 0.03% of successful fits. The moderate-prevalence reference frame produced more passes at high validation fractions; rare frames produced scattered isolated passes. This indicates strong dependence on realized frame geometry and validation draw.

No false certificate or remainder-bound violation was observed in the 21 certified draws. However, 21 is too small and too selected a subset to establish general empirical coverage. The condition remains a conservative sufficient condition, not a practical MLE-existence classifier.

Do not tune the constant from these observed pass rates. Further mathematical work should seek a sharper but rigorous local curvature condition; any change must be derived and fixed before its next simulation evaluation.

## 6. Durable files

The branch contains six scenario directories with raw replicate CSVs, design summaries, manifests, and per-scenario independent audits. The raw CSVs preserve all 72,000 attempted fits, including failures, and include sample membership SHA-256 fingerprints and matrix/score summaries. The top-level independent audit index confirms all 36 design groups were reconstructed successfully.

This is a new exploratory finite-frame experiment, not a reproduction of the unavailable original simulation. It remains exclusively Paper 2.
