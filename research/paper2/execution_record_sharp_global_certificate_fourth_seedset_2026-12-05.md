# Paper 2 execution record — fourth independent frame set, exact sharp logistic derivative bound

**Execution date:** 2026-12-05  
**Successful simulation, independent certificate audit, and GitHub commit:** [GitHub Actions 47490487392](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47490487392)  
**Output directory:** `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fourth_seedset_sharp_10000/`  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`

## 1. Frozen design

This is a fresh validation of the analytically sharp global logistic Hessian derivative constant, not a reclassification of previously saved replicates.

Six newly generated finite frames were used:
- five rare-event frames, seeds 20261224–20261228;
- one reference frame, seed 20261229.

Each frame has (M=1500), with validation sizes (n=100,300,600,1000,1200,1350), 10,000 SRSWOR draws per cell. Total: **360,000 attempts**, 36 design groups.

The exact global derivative constant is
[
\sup_\eta\left|\frac{d}{d\eta}\{p(\eta)(1-p(\eta))\}\right|
=\frac{\sqrt3}{18}\simeq0.0962250449.
]
It replaces the earlier loose (1/4) bound. No empirical threshold or constant was tuned.

## 2. Sample-MLE outcomes

Across 360,000 draws:
- 347,904 successful nonlinear MLE fits;
- 12,096 failures;
- 10,863 all-zero samples;
- 1,190 complete-separation samples;
- 43 numerical line-search failures.

Fit failures are explicitly preserved, not repaired using penalization.

## 3. Sharp certificate results

The frozen sample-Hessian sufficient condition passed **1,130 of 360,000 attempts**:
- pass rate among all attempts: **0.3139%**;
- sensitivity among successful nonlinear MLE fits: **0.3248%**.

| Validation n | Certificate passes / 60,000 | Pass rate |
|---:|---:|---:|
| 100 | 4 | 0.0067% |
| 300 | 23 | 0.0383% |
| 600 | 38 | 0.0633% |
| 1000 | 125 | 0.2083% |
| 1200 | 276 | 0.4600% |
| 1350 | 664 | 1.1067% |

Frame-level pass counts:

| Frame | Realized parent-frame prevalence | Certificate passes / 12,000 |
|---|---:|---:|
| rare seed 20261224 | 1.333% | 7 |
| rare seed 20261225 | 1.467% | 27 |
| rare seed 20261226 | 1.400% | 33 |
| rare seed 20261227 | 1.533% | 13 |
| rare seed 20261228 | 1.867% | 40 |
| reference seed 20261229 | 6.467% | 1,010 |

The reference frame accounts for most passes; rare-frame pass rates are substantially lower. A single pooled rate must not be treated as a common frame-generation probability.

## 4. Certified remainder checks

Across all 1,130 certified draws:
- zero all-zero/all-one or complete-separation cases;
- zero numerical line-search failures;
- zero violations of the deterministic sample-information-norm remainder bound.

The maximum observed certified remainder divided by its stated bound was **0.01832**. The independent audit reports `checks_passed: true`, six scenarios, 36 groups, and 360,000 raw rows. It reconstructs the exact sharp/global Lipschitz rescaling, Hessian/score quantities, certificate decisions, remainders, status counts, and per-file hashes.

## 5. Interpretation

This fresh finite-frame set independently confirms that replacing (1/4) by the exact global derivative supremum makes the sufficient certificate more informative than the earlier loose condition. However, the certificate still passes only around 0.32% of successful sample-MLE fits in this run. It is a mathematically valid sufficient condition, not a practical MLE-existence classifier.

The pass-rate variation across realized finite frames is pronounced. The empirical certificate sensitivity is frame- and validation-size-dependent and should not be summarized as a universal probability.

The result supports continued theorem development, but does not establish novelty or a general probability guarantee. The exact SRSWOR one-step covariance identity remains a separate result and is not an exact finite-sample variance formula for the nonlinear sample MLE.

## 6. Durable records

The branch contains six scenario folders, each with:
- 60,000 per frame across the six sample sizes;
- `replicate_estimates.csv`;
- `design_summary.csv`;
- `manifest.json` with seed, frame target, software and SHA-256 values;
- `independent_sample_hessian_certificate_audit.json`.

The top-level `experiment_index.json` and `independent_sample_hessian_certificate_audit_index.json` record all 360,000 rows and the completed independent checks.

This is a new synthetic finite-frame experiment, not a reproduction of the unavailable original simulation. It remains exclusively Paper 2.
