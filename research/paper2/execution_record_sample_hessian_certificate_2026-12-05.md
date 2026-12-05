# Paper 2 execution record — sample-Hessian-whitened MLE certificate

**Execution date:** 2026-12-05  
**Successful experiment and independent-audit run:** [GitHub Actions 47488764735](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47488764735)  
**Output directory:** `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05/`  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`

## 1. Experiment

This run evaluated the sufficient condition derived in Section 15 of the Paper 2 mathematical note. It uses the validation-sample Hessian at the finite-frame target as its whitening matrix, rather than the full-frame information matrix.

- Six fixed frames: one moderate reference and five rare-event frames.
- Finite frame size (M=1500).
- Validation sizes (n=100,300,600,1000,1200,1350).
- 2,000 SRSWOR draws per frame and size.
- 36 design groups and **72,000 attempted nonlinear sample-MLE fits**.
- Raw per-draw output includes fit status, sample-Hessian eigenvalue/condition number, whitened score norm, Lipschitz bound, certificate decision, and observed information-norm remainder whenever the MLE exists.
- The frame-information one-step estimate is separately recorded; it is not conflated with the sample-Hessian Newton step.

## 2. Fit-status accounting

Across the 72,000 attempts:
- 70,238 successful fits;
- 1,762 failed fits;
- 1,539 all-zero samples;
- 211 complete-separation samples;
- 12 numerical line-search failures.

All failure categories were retained in the raw ledger and independently reconciled against the design summaries.

## 3. Certificate results

The sample-Hessian-whitened sufficient condition is
[
4.1 L_S\|v_S\|_2\le\frac12,
]
provided the sample Hessian (H_{S,F}=H_S(\hat\beta_F)) is positive definite. On a pass, the derived deterministic result guarantees a finite unique sample MLE and provides the information-norm remainder bound
[
\|H_{S,F}^{1/2}(\hat\beta_S-\hat\beta_F)-v_S\|_2
\le4L_S\|v_S\|_2^2.
]

It passed **12 of 72,000 draws** (0.0167% overall; 0.0171% of successful MLE fits). The non-zero design cells were:

| Scenario | Validation n | Passes | Pass rate |
|---|---:|---:|---:|
| rare frame, seed 20261207 (1.60%) | 100 | 1/2000 | 0.05% |
| rare frame, seed 20261210 (1.933%) | 1350 | 3/2000 | 0.15% |
| reference frame (6.20%) | 1000 | 2/2000 | 0.10% |
| reference frame (6.20%) | 1200 | 3/2000 | 0.15% |
| reference frame (6.20%) | 1350 | 3/2000 | 0.15% |

The condition passed no draws in the remaining 31 design cells. Despite removing the explicit full-frame Hessian-deviation term, this condition is also highly conservative in the tested designs.

## 4. Certified fit and remainder checks

Across the 12 certified draws:
- 0 were all-zero/all-one or complete-separation samples;
- 0 had a numerical fit failure;
- 0 violated the deterministic remainder bound.

The largest observed remainder-to-bound ratio was **0.005251**. Thus the observed remainder was at most about 0.53% of its stated upper bound among the certified draws. This is a very small selected subset, so the bound's empirical coverage should not be overstated.

The independent audit recalculated certificate flags and bound formulae, reconciled every group’s attempts/successes/failures and status counts, checked for certified failures, and verified raw/summary checksums against the manifests. The index reports `checks_passed: true`, 6 scenarios, 36 groups, and 72,000 raw rows.

## 5. Interpretation

The sample-Hessian coordinate choice produced 12 non-vacuous passes, compared with 11 passes for the earlier full-frame information-whitened condition and zero passes for the scalar-eigenvalue condition. However, 12/70,238 successful fits is only 0.0171% sensitivity. It is therefore not a useful practical MLE-existence classifier.

No certified counterexample or remainder violation was observed. That supports internal consistency for the 12 certified draws, not a universal probability guarantee or a broad theorem-validation claim.

Research decision: retain this as a conservative sufficient proposition and negative/low-sensitivity empirical diagnostic. Do not tune the constant or present this as a central empirical contribution. A more useful theorem would need a sharper local curvature argument without sacrificing rigorous control.

## 6. Durable outputs

All raw ledgers, summaries, six manifests, per-frame independent audits, and the audit index are committed to this Paper 2 branch in:

`research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05/`

The run is a new exploratory finite-frame simulation, not a reproduction of the unavailable original simulation. It remains strictly Paper 2.
