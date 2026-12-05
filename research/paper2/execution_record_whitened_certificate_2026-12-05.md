# Paper 2 execution record — information-whitened MLE existence certificate

**Execution date:** 2026-12-05  
**Successful experiment and independent-audit run:** [GitHub Actions 47488327775](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47488327775)  
**Output directory:** `research/paper2/experiments/finite_frame_whitened_certificate_2026-12-05/`  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`

## 1. Experiment completed

The information-whitened sufficient condition in Section 14 of the Paper 2 mathematical note was evaluated against the six realized finite frames used in the earlier rare-event programme.

- Finite-frame size: (M=1500).
- Six frames: one 6.2% reference frame and five rare-event frames (1.60%–2.07%).
- Validation sizes: (n=100,300,600,1000,1200,1350).
- 2,000 SRSWOR validation draws per frame and size.
- 36 design groups; **72,000 attempted sample fits**.
- 70,238 successful sample MLE fits; 1,762 failures.
- Every raw row records fit status, certificate inputs and decision, one-step estimate, and nonlinear remainder whenever the MLE exists.
- CPython 3.12.16 and NumPy 2.5.5.

The experiment and independent audit both completed successfully. The independent audit index reports `checks_passed: true`, 6 scenarios, 36 groups, and 72,000 raw rows.

## 2. Information-whitened certificate result

For each draw, the sufficient condition was
[
D_S+4.1L_S\|v_S\|_2\le\frac12,
]
where all scores and Hessians are expressed in the finite-frame information-whitened coordinates. On a certified draw, the stated deterministic result gives finite unique MLE existence and bounds the information-norm nonlinear remainder.

**The certificate passed 11 of 72,000 draws**, an overall pass rate of 0.0153%. The non-zero cells were:

| Finite frame | Validation size | Certified draws | Pass rate |
|---|---:|---:|---:|
| 6.20% reference frame | 1000 | 2/2000 | 0.10% |
| 6.20% reference frame | 1200 | 3/2000 | 0.15% |
| 6.20% reference frame | 1350 | 3/2000 | 0.15% |
| 1.933% rare frame (seed 20261210) | 1350 | 3/2000 | 0.15% |

There were no certificate passes at (n=100,300,600), or in the other four rare frames at any validation size. Of the 70,238 successful nonlinear MLE fits, 11 were certified, a sensitivity of approximately **0.0157%** among successful fits.

The certificate therefore improves on the earlier scalar-eigenvalue condition, which passed zero of 48,000 draws, but it remains extremely conservative and has very low empirical sensitivity. It is not a useful practical MLE-existence classifier in these tested designs.

## 3. False-positive and remainder checks

Across all 11 certified draws:
- 0 had mathematical non-existence (all-zero/all-one outcome or complete separation);
- 0 had a numerical fit failure;
- 0 violated the stated information-norm remainder bound.

The largest observed certified remainder divided by its bound was **0.1438**. Thus the largest observed remainder was about 14.4% of the certified upper bound. The independent auditor recalculated each certificate flag, each remainder-bound value, the standardized observed remainder, fit-status totals, and raw/summary checksums.

These checks support internal consistency of the implementation for the 11 certified draws. They do not establish that the certificate is sharp, necessary, or broadly useful. With only 11 passes, the empirical coverage of the bound is assessed on a very small selected subset.

## 4. Fit failures by validation size

| n | Attempts | Successful MLEs | Failed fits | Failure rate |
|---:|---:|---:|---:|---:|
| 100 | 12,000 | 10,270 | 1,730 | 14.42% |
| 300 | 12,000 | 11,968 | 32 | 0.267% |
| 600 | 12,000 | 12,000 | 0 | 0% |
| 1000 | 12,000 | 12,000 | 0 | 0% |
| 1200 | 12,000 | 12,000 | 0 | 0% |
| 1350 | 12,000 | 12,000 | 0 | 0% |

Across all 72,000 attempts, failures comprised 1,539 all-zero samples, 211 complete-separation samples, and 12 numerical line-search failures. The numerical failures are kept separate from mathematical non-existence.

## 5. Interpretation and research decision

The experiment supports a limited conclusion:

1. The information-whitened certificate is algebraically less crude than the scalar (lambda_{min}(A_M)) certificate and did certify a small number of draws.
2. In the tested designs it certified only 11 of 70,238 successful MLE draws. This is too little coverage to present it as a practical diagnostic.
3. No certified counterexample or remainder violation was observed, but the pass count is too small for a strong empirical validation claim.
4. The scalar and whitened certificates should be retained as proof-development artifacts, not as the central empirical contribution.

The next mathematical step should not be to tune the 4.1 constant to these results. A sharper certificate would require a new derivation with a defensible Hessian-localization argument, followed by a fresh pre-specified test. The exact covariance identity for the one-step estimator remains separate from the nonlinear-MLE remainder result.

## 6. Durable records

The Paper 2 branch stores:
- six per-frame raw replicate ledgers;
- six per-frame design summaries;
- six manifests with RNG seeds, finite-frame targets, software versions, and SHA-256 hashes;
- six per-frame independent audits;
- `experiment_index.json`;
- `independent_whitened_certificate_audit_index.json`.

The independent audit index reports **72,000 raw rows and 36/36 groups passed**. All files were committed by the successful workflow to the Paper 2 branch.

This is a new exploratory finite-frame simulation, not a reproduction of the unavailable original simulation. It remains strictly Paper 2.
