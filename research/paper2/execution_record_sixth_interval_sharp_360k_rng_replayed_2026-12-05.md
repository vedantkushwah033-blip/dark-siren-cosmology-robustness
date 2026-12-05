# Paper 2 execution record — sixth independent interval-sharp 360,000-draw experiment

**Date:** 2026-12-05  
**GitHub Actions run:** [47492411580](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47492411580)  
**Full RNG replay / refit audit:** completed successfully as part of the same workflow  
**Output directory:** `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_sixth_seedset_interval_sharp_10000/`  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`

## 1. Frozen design

A sixth independent finite-frame set was generated using seeds 20261236–20261241: five rare-event frames and one reference frame. Each frame has (M=1500). For each frame, 10,000 independent SRSWOR validation draws were run at (n=100,300,600,1000,1200,1350). Total: **360,000 attempted sample-MLE fits**, 36 design groups.

The interval-sharp condition was fixed in advance:
[
r=4.1\|v_S\|,qquad
L_S(r)=\frac1n\sum_{i\in S}c_i(r)\|W_i\|^3,
\qquad rL_S(r)\le\frac12,
]
where (c_i(r)) is the exact supremum of (|q'(t)|) on the logit interval reachable within radius (r), determined from interval endpoints and critical logits (\pm\log[(3+\sqrt3)/(3-\sqrt3)]).

## 2. Main results

Across the 360,000 attempts:
- **349,943 successful MLE fits**;
- **10,057 failed fits**;
- **20,774 certificate passes**;
- overall pass rate: **5.7706% of attempts**;
- pass rate among successful MLEs: **5.9364%**.

| Validation size n | Attempts | Successful fits | Certificate passes | Pass rate |
|---:|---:|---:|---:|---:|
| 100 | 60,000 | 50,292 | 155 | 0.2583% |
| 300 | 60,000 | 59,657 | 325 | 0.5417% |
| 600 | 60,000 | 59,994 | 983 | 1.6383% |
| 1000 | 60,000 | 60,000 | 2,845 | 4.7417% |
| 1200 | 60,000 | 60,000 | 5,644 | 9.4067% |
| 1350 | 60,000 | 60,000 | 10,822 | 18.0367% |

## 3. Fit-failure behaviour

All attempts remain in the raw denominator. The 10,057 failures consist of all-zero/all-one or complete-separation cases and the logged numerical line-search failures. No penalized fit was substituted for a non-existent unpenalized MLE.

The audit recorded zero certified mathematical non-existence cases and zero certified numerical failures.

## 4. Frame heterogeneity

| Frame | Realized events | Prevalence | MLE failures / 60,000 | Certificate passes / 60,000 |
|---|---:|---:|---:|---:|
| rare seed 20261236 | 31 | 2.067% | 1,364 | 2,444 (4.073%) |
| rare seed 20261237 | 29 | 1.933% | 1,537 | 2,807 (4.678%) |
| rare seed 20261238 | 23 | 1.533% | 2,364 | 1,459 (2.432%) |
| rare seed 20261239 | 16 | 1.067% | 3,587 | 1,216 (2.027%) |
| rare seed 20261240 | 32 | 2.133% | 1,198 | 2,792 (4.653%) |
| reference seed 20261241 | 107 | 7.133% | 7 | 10,056 (16.760%) |

The reference frame contributed 10,056 of 20,774 certificate passes (48.4%). The five rare-event frames together contributed 10,718 passes across 300,000 attempts (3.5727%). The result therefore confirms that certificate sensitivity varies across realized finite frames, even under a fixed sampling design and certificate.

## 5. Independent audit and exact reproduction

The workflow completed three independent integrity layers:
1. Reconstructed sample-Hessian eigenvalues, whitened score vectors, interval-local derivative suprema, Lipschitz bounds, certificate decisions, and nonlinear remainders from the raw records.
2. Replayed every scenario RNG stream from its seed, reproduced the six parent finite frames and all 360,000 validation sample memberships, and verified the stored SHA-256 sample fingerprints.
3. Refit all 360,000 nonlinear sample logistic models and reconciled statuses and coefficients with the committed attempt-level ledger.

The full replay audit reports:
- `checks_passed: true`;
- 6 scenarios, 36 groups, 360,000 rows;
- maximum sample-Hessian entry reconstruction error: (4.16\times10^{-17});
- maximum sample score-mean reconstruction error: 0;
- zero certified fit failures;
- zero certified remainder-bound violations;
- maximum observed certified remainder / bound ratio: **0.07515**.

The certificate remains a sufficient condition, not a necessary condition; a failed certificate is inconclusive. The findings are specific to this six-frame, intercept-plus-one-covariate synthetic logistic setup.

## 6. Durable records

Each of six scenario directories contains the 60,000-row raw ledger, summary table, seed/model/software/hash manifest, and independent certificate audit. Top-level files include `experiment_index.json`, `independent_interval_sharp_certificate_audit_index.json`, and `full_rng_replay_and_refit_audit.json`. The complete raw-data/audit bundle was also uploaded as a GitHub Actions artifact backup and all data were committed to the Paper 2 research branch.

This is a newly specified synthetic experiment, not a reproduction of the unavailable original project simulation. The research remains strictly Paper 2.
