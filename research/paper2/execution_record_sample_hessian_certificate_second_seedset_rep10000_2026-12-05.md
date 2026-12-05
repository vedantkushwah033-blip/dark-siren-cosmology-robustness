# Paper 2 execution record — 360,000-draw sample-Hessian certificate precision run

**Execution date:** 2026-12-05  
**GitHub Actions run:** [47489353611](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47489353611)  
**Output directory:** `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_second_seedset_rep10000/`  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`  
**Execution and independent audit:** successful; all raw output committed.

## 1. Frozen experiment

The independent second frame set previously tested with 2,000 draws per cell was extended to 10,000 draws per cell without changing its six frame seeds or the sufficient-condition constant.

- Six realized finite frames: one 6.0% reference frame and five rare-event frames.
- (M=1500).
- (nin{100,300,600,1000,1200,1350}).
- 10,000 independent SRSWOR validation draws per frame and sample size.
- 36 design groups; **360,000 raw replicate rows / attempted nonlinear MLE fits**.
- Python 3.12.16; NumPy 2.5.5.

The output has six per-frame raw CSVs, design summaries, manifests with seeds/targets/software/hashes, per-frame independent audits, and a top-level audit index.

## 2. Sample-MLE existence

Across 60,000 draws at each validation size:

| n | Successful MLE fits | Failed fits | Failure rate |
|---:|---:|---:|---:|
| 100 | 49,616 | 10,384 | **17.307%** |
| 300 | 59,671 | 329 | **0.548%** |
| 600 | 60,000 | 0 | 0% |
| 1000 | 60,000 | 0 | 0% |
| 1200 | 60,000 | 0 | 0% |
| 1350 | 60,000 | 0 | 0% |

Failure breakdown:
- (n=100): 9,250 all-zero samples, 1,073 complete-separation samples, and 61 numerical line-search failures.
- (n=300): 287 all-zero samples, 37 complete-separation samples, and 5 numerical line-search failures.
- No failures were recorded at (nge600) in this set of six frames.

The separation diagnostic is exact for the intercept-plus-one-continuous-covariate design used here. Numerical failures are not relabelled as mathematical non-existence.

## 3. Sample-Hessian-whitened certificate

The frozen sufficient condition is
[
4.1L_S\|v_S\|_2\le\frac12,
]
where (H_{S,F}=H_S(\hat\beta_F)succ0), (v_S=H_{S,F}^{-1/2}\bar u_S), and
(L_S=(4n)^{-1}\sum_{i\in S}\|H_{S,F}^{-1/2}x_i\|^3).

It passed **133 of 360,000 draws**:
- overall attempt pass rate: **0.03694%**;
- among successful MLE fits: **0.03808%**.

Pass counts by validation size:

| n | Certificate passes / 60,000 |
|---:|---:|
| 100 | 1 |
| 300 | 0 |
| 600 | 7 |
| 1000 | 16 |
| 1200 | 37 |
| 1350 | 72 |

The reference frame (seed 20261217, realized 6.0% event prevalence) accounted for 114 of the 133 passes. The five rare-event frames together accounted for 19 passes. In one rare frame (seed 20261215, realized 1.667% prevalence), there were 9 passes; another rare frame had none. This frame dependence reinforces that pass rate is not a stable universal property of the condition.

## 4. Certified remainder checks

Across the 133 certified draws:
- 0 had all-zero/all-one outcomes or complete separation;
- 0 had numerical line-search failure;
- 0 violated the deterministic sample-information-norm remainder bound.

The largest observed remainder-to-bound ratio was **0.006290**. These are checks on a sparse, selectively certified subset; they do not establish broad empirical coverage.

The independent audit reconstructed each sample Hessian from stored matrix entries, its eigenvalues and condition number, the inverse-square-root score vector, each pass/fail flag, the standardized nonlinear remainder, status totals, and the manifest checksums. Its index reports `checks_passed: true`, 6 scenarios, 36 groups, and 360,000 rows.

## 5. Research interpretation

The 10,000-draw precision run provides a better estimate of the certificate's low sensitivity than the earlier 2,000-draw runs. The condition remains too conservative to function as a practical MLE-existence classifier. Its pass rate varies strongly with the realized frame, especially between the reference and rare-event frames.

No threshold or constant was tuned after seeing this run. The result does not establish the condition's necessity, nor does the lack of certified counterexamples prove a general probability statement. Keep the proposition as a conservative sufficient theorem candidate, not a central practical diagnostic.

The ordinary SRSWOR one-step covariance identity remains separate: it is exact for the linear one-step estimator, while this certificate concerns existence and a local nonlinear remainder.

## 6. Durable data

All 360,000 raw records, summaries, six manifests, per-frame audit JSON files, and the top-level independent audit index are saved in the output directory above on the Paper 2 research branch. The run completed successfully and committed all output. This is a new synthetic finite-frame experiment, not a reproduction of the unavailable original simulation.
