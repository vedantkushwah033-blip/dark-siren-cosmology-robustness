# Paper 2 — interval-sharp sample-Hessian certificate (new independent frame set)

This exploratory 72,000-draw run evaluates the interval-restricted Hessian Lipschitz bound derived in Section 20 of the Paper 2 mathematical note.

For each SRSWOR draw:
- (r=4.1\|v_S\|);
- (eta_i=x_i^T\hat\beta_F), (W_i=H_{S,F}^{-1/2}x_i);
- (c_i(r)=\sup_{|t-\eta_i|\le r\|W_i\|}|q'(t)|), computed from interval endpoints and critical logits ±log((3+sqrt(3))/(3-sqrt(3)));
- (L_S(r)=n^{-1}\sum c_i(r)\|W_i\|^3).

The sufficient condition is (rL_S(r)\le1/2), with remainder bound (4L_S(r)\|v_S\|^2). This bound is no greater than the exact global sharp-constant bound.

Frozen design: six newly generated frame seeds 20261230–20261235, M=1500, n=100/300/600/1000/1200/1350, 2,000 SRSWOR draws per cell, 72,000 attempts total. The raw ledger records the local radius, Lipschitz constant, mean interval derivative supremum, critical-hit count, fit status and remainder. An independent audit checks the exact formulas, global-bound dominance, fit statuses, checksums and certified remainder.


## Completed initial run (2026-12-05)

The workflow [47490851460](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47490851460) completed successfully. The standard independent audit passed all 36 design groups and 72,000 raw attempts.

- Successful MLE fits: 69,342; failed fits: 2,658.
- Interval-sharp certificate passes: 3,569 (4.9569% of attempts; 5.1470% of successful fits).
- Certified mathematical/numerical failures: zero.
- Observed certified remainder-bound violations: zero.
- Maximum observed certified remainder/bound ratio: 0.06886.

Pass counts by n=100/300/600/1000/1200/1350 were 9/75/146/466/974/1,899. The reference frame had a 16.175% pass rate, versus 1.008%–3.517% across the five rare frames. This is a descriptive finite-frame result, not a universal pass probability.

A separate full RNG replay and MLE-refit audit has been registered to verify all validation memberships and reproduce every interval bound and MLE from the archived seeds. Its result is not yet available.

## Precision diagnostics

`interval_sharp_pass_precision_by_frame.csv` reports Wilson score 95% intervals within each realized frame and validation size. `interval_sharp_pass_precision_by_stratum.csv` reports rare-frame, reference-frame and all-frame descriptive aggregates, plus the mean, SD, minimum and maximum of frame-specific pass rates. The pooled Wilson intervals quantify Monte Carlo uncertainty conditional on the sampled frames; they are not a common frame-generation probability interval.
