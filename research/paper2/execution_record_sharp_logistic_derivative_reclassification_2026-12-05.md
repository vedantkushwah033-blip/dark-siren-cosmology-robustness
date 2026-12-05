# Paper 2 — exact logistic derivative bound: 360,000-draw sharp-certificate reclassification

**Date:** 2026-12-05  
**GitHub Actions analysis:** [47490399453](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47490399453)  
**Source raw dataset:** `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_second_seedset_rep10000/`  
**Analysis status:** completed; all formulas, statuses, and raw/summary hashes checked.

## 1. Mathematical refinement

The previous certificate used the valid but loose bound
[
\left|\frac{d}{d\eta}\{p(\eta)(1-p(\eta))\}\right|\le\frac14.
]
For (p=\operatorname{expit}(\eta)), the derivative is (p(1-p)(1-2p)). Its exact global absolute maximum is obtained at (p=(3-\sqrt3)/6) or its symmetric counterpart:
[
\boxed{c_*=\sup_\eta |q'(\eta)|=\frac{\sqrt3}{18}=0.0962250449.}
]
This is an analytic sharp constant, not a simulation-tuned threshold.

For the same sample-Hessian-whitened covariates (W_i=H_{S,F}^{-1/2}x_i), replace
[
L_S^{old}=\frac1{4n}\sum_{i\in S}\|W_i\|^3
]
by
[
L_S^{sharp}=\frac{\sqrt3}{18n}\sum_{i\in S}\|W_i\|^3
=\frac{2\sqrt3}{9}L_S^{old}.
]
All other constants and the threshold remain unchanged:
[
4.1L_S^{sharp}\|v_S\|\le\frac12,
\quad
\|\hat\theta_S-v_S\|\le4L_S^{sharp}\|v_S\|^2.
]

## 2. Reclassification of archived draws

The sharpened condition was deterministically re-evaluated on the 360,000 raw validation draws from the second independent frame set. No estimator was re-fit and no threshold was changed.

- Old (1/4)-based condition: 133 passes / 360,000.
- Exact (sqrt3/18) condition: **863 passes / 360,000**.
- Overall sharp-condition pass rate: **0.2397%**.
- Among successful MLEs: **0.2471%**.

The new condition certifies about 6.5 times as many draws as the old bound. It remains conservative, but it is materially less vacuous.

## 3. Results by validation size

| n | Sharp certificate passes / 60,000 | Pass rate | Wilson 95% interval |
|---:|---:|---:|---:|
| 100 | 5 | 0.0083% | 0.0036%–0.0195% |
| 300 | 11 | 0.0183% | 0.0102%–0.0328% |
| 600 | 39 | 0.0650% | 0.0476%–0.0888% |
| 1000 | 132 | 0.2200% | 0.1856%–0.2608% |
| 1200 | 219 | 0.3650% | 0.3198%–0.4165% |
| 1350 | 457 | 0.7617% | 0.6952%–0.8345% |

The pass count rises with the validation fraction in this dataset. Wilson intervals quantify Monte Carlo uncertainty conditional on these six realized frames; they do not establish a common frame-generation probability.

## 4. Certified-result checks

Across all 863 sharp-certified draws:
- 0 had all-zero/all-one outcomes or complete separation;
- 0 had a numerical line-search failure;
- 0 violated the sharp deterministic remainder bound.

The maximum observed certified remainder-to-bound ratio was **0.01634**. The independent script checked every raw/summary checksum, every attempt/status denominator, the exact (2\sqrt3/9) Lipschitz rescaling, certificate flags, and remainder inequalities. The result reports `checks_passed: true`, 36 design groups, and 360,000 rows.

## 5. Scientific interpretation and next validation

This analytic correction materially improves the certificate but does not make it a high-sensitivity classifier: fewer than 0.25% of successful fits were certified overall. Its low sensitivity is now measurable with tighter Monte Carlo precision.

Important provenance distinction: this file is a **post-hoc deterministic reclassification** of archived draws using a subsequently derived exact analytic constant. It is not an independent confirmatory simulation. A fresh, pre-specified fourth finite-frame set is being run with the sharp constant written directly into the simulation and independently audited. That separate run is needed before emphasizing the sharpened certificate as a validated theoretical result.

The result remains Paper 2 only.
