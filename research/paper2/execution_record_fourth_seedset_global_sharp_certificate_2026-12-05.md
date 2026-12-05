# Paper 2 execution record — fourth independent frame set, exact global sharp derivative bound

**Date:** 2026-12-05  
**GitHub Actions run:** [47490487392](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47490487392)  
**Output directory:** `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fourth_seedset_sharp_10000/`  
**Audit status:** all 36 groups and 360,000 attempt records independently checked; `checks_passed=true`.

## 1. Frozen new simulation

This is a fresh independent frame set, not the earlier post-hoc reclassification. Six realized frames were generated with seeds 20261224–20261229: five rare-event frames and one reference frame. Each frame has (M=1500). For each, we ran 10,000 SRSWOR validation draws at (n=100,300,600,1000,1200,1350). Total: 360,000 attempted fits.

The certificate used the exact analytic global derivative constant
[
c_* = \sup_t |q'(t)|=\frac{\sqrt3}{18},
]
without empirical threshold selection:
[
4.1L_S^{sharp}\|v_S\|\le\frac12,qquad
L_S^{sharp}=\frac{\sqrt3}{18n}\sum_{i\in S}\|W_i\|^3.
]

## 2. Fit outcomes and certificate results

Across all 360,000 attempts:
- 347,904 successful unpenalized sample MLE fits;
- 12,096 failed fits;
- 1,130 certificate passes;
- 0 certified mathematical non-existence cases;
- 0 certified numerical fit failures;
- 0 observed certified remainder-bound violations.

The overall certificate pass rate was **0.3139% of attempted fits** and **0.3248% among successful fits**. The maximum certified remainder/bound ratio was **0.01832**.

| n | Attempts | Successful fits | Certificate passes | Pass rate |
|---:|---:|---:|---:|---:|
| 100 | 60,000 | 48,308 | 4 | 0.0067% |
| 300 | 60,000 | 59,598 | 23 | 0.0383% |
| 600 | 60,000 | 59,998 | 38 | 0.0633% |
| 1000 | 60,000 | 60,000 | 125 | 0.2083% |
| 1200 | 60,000 | 60,000 | 276 | 0.4600% |
| 1350 | 60,000 | 60,000 | 664 | 1.1067% |

## 3. Strong between-frame heterogeneity

The reference frame contributed 1,010 of 1,130 certificate passes (89.4%). Its pass rate was **1.6833%**. The five rare-event frames together contributed only 120 passes across 300,000 attempts, a descriptive pass rate of **0.0400%**.

Frame-level rates among the rare frames ranged from 0.0117% to 0.0667%; the reference frame rate was much larger. Thus the global sufficient condition's practical sensitivity is strongly dependent on the realized frame's event prevalence/information structure. A single overall pass rate conceals this heterogeneity.

## 4. Interpretation

This new independently seeded run confirms the exact global derivative improvement mathematically, but does **not** turn it into a high-sensitivity existence classifier. It is conservative, and substantially less informative in rare-event frames than in the reference frame. The low pass fraction is a limitation that must be stated clearly if this sufficient condition appears in the manuscript.

The result complements, rather than replaces, the 72,000-draw interval-sharp experiment. The interval-local bound is more informative because it uses the actual logit intervals rather than a worst-case global derivative bound. The two conditions should remain separately named and compared, not mixed in a single pass-rate claim.

## 5. Data integrity

The branch contains six complete scenario folders with raw 60,000-row ledgers, six design summaries, six manifests, per-frame independent certificate audits, the top-level experiment index, and the top-level audit index. Manifests include generator parameters, seeds, finite-frame targets, software versions, and SHA-256 values. The audit reconstructed all sample-Hessian eigensystems, whitened scores, certificate decisions, remainders, and fit status totals.

This remains a synthetic finite-frame statistical experiment in Paper 2 only; it is not a reproduction of unavailable original project inputs.
