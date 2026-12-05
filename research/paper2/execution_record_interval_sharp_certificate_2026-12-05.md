# Paper 2 execution record — interval-sharp sample-Hessian certificate

**Experiment date:** 2026-12-05  
**Successful simulation and standard independent audit:** [GitHub Actions 47490851460](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47490851460)  
**Output directory:** `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fifth_seedset_interval_sharp_2000/`  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`

## 1. Frozen design

This experiment evaluates the interval-sharp sufficient existence/remainder condition derived in Section 20 of the Paper 2 mathematical note. It uses six newly generated finite frames:
- five rare-event frames, seeds 20261230–20261234;
- one reference frame, seed 20261235.

Each frame has (M=1500), with validation sizes (n\in\{100,300,600,1000,1200,1350\}) and 2,000 independent SRSWOR validation draws per cell. Total: six frames, 36 design groups, **72,000 attempted sample-MLE fits**.

## 2. Interval-sharp condition

For a validation sample, let (H_{S,F}=H_S(\hat\beta_F)succ0), (W_i=H_{S,F}^{-1/2}x_i), (v_S=H_{S,F}^{-1/2}\bar u_S), (a_S=\|v_S\|), and (r=4.1a_S).

The interval-specific derivative bound is
[
c_i(r)=\sup_{|t-\eta_i|\le r\|W_i\|}|q'(t)|,
\quad
L_S(r)=\frac1n\sum_{i\in S}c_i(r)\|W_i\|^3,
]
where (q(t)=\operatorname{expit}(t)\{1-\operatorname{expit}(t)\}). The supremum is computed exactly from the interval endpoints and the two critical logits (\pm\log[(3+\sqrt3)/(3-\sqrt3)]), using the analytic maximum (\sqrt3/18) whenever an interval contains a critical point.

The certificate is
[
rL_S(r)\le\frac12.
]
On a pass, the deterministic proposition gives a finite unique sample MLE and the remainder bound
[
\|\hat\theta_S-v_S\|\le4L_S(r)a_S^2.
]
This is a sample-specific sufficient condition; not passing it does not imply MLE non-existence.

## 3. Sample-MLE fit outcomes

Across the 72,000 attempts:
- 69,342 successful MLE fits;
- 2,658 failed fits;
- 2,487 all-zero samples;
- 160 complete-separation samples;
- 11 numerical line-search failures.

No fit was repaired by penalization or silently removed from the attempted-fit denominator.

## 4. Certificate pass rates

The interval-sharp condition passed **3,569 of 72,000 draws**:
- overall draw pass rate: **4.9569%**;
- pass rate among successful MLE fits: **5.1470%**.

| Validation size n | Attempts | Certificate passes | Pass rate |
|---:|---:|---:|---:|
| 100 | 12,000 | 9 | 0.0750% |
| 300 | 12,000 | 75 | 0.6250% |
| 600 | 12,000 | 146 | 1.2167% |
| 1000 | 12,000 | 466 | 3.8833% |
| 1200 | 12,000 | 974 | 8.1167% |
| 1350 | 12,000 | 1,899 | 15.8250% |

This is substantially more selective than the previous global sample-Hessian certificate, whose post-hoc sharp-constant sensitivity on a separate dataset was around 0.25%. Here the local interval bound yields a much larger pass fraction, particularly at high validation fractions. These results are specific to the six new frames and should not be generalized as a universal certificate sensitivity.

## 5. Certified-remainder checks

Across all 3,569 certified draws:
- zero had mathematical non-existence (all-zero/all-one or complete separation);
- zero had numerical line-search failure;
- zero violated the stated interval-sharp remainder bound.

The maximum observed certified remainder divided by its bound was **0.06886**. The standard independent audit reports `checks_passed: true`, six scenarios, 36 groups, and 72,000 raw rows. It reconciles fit/status counts, sample-Hessian eigenvalues and score transformations, interval-local Lipschitz summaries, certificate decisions, and observed remainder inequalities against the raw ledgers and manifests.

## 6. Scientific interpretation

The interval-specific supremum preserves the actual logit locations and only uses the global derivative maximum where the sample-specific interval reaches a critical logit. This avoids applying the worst-case derivative bound to every sampled unit. In this new six-frame simulation, it materially increases the fraction of draws for which the sufficient existence/remainder condition is informative, while retaining zero observed certified failures and zero remainder-bound violations.

This is encouraging but not conclusive: the condition remains sufficient, not necessary, and the simulation covers only one intercept-plus-one-covariate logistic setup. A separate full RNG-replay/refit audit completed successfully in [GitHub Actions 47491244829](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47491244829). It regenerated all six finite frames and all 72,000 SRSWOR validation samples from their stored seeds, verified every membership SHA-256, recalculated the sample Hessians and interval-local derivative bounds, and refit all 72,000 nonlinear sample MLEs. The independent replay matched all 72,000 raw rows and all 36 groups; it confirmed 69,342 successful fits, 2,658 failures, 3,569 certificate passes, zero certified failures, and zero remainder-bound violations. Its committed report is `full_rng_replay_and_refit_audit.json`.

## 7. Durable data

The GitHub directory contains six scenario subdirectories, each with:
- attempt-level `replicate_estimates.csv`;
- `design_summary.csv`;
- `manifest.json` with seed, frame target, software version and SHA-256 checksums;
- `independent_interval_sharp_certificate_audit.json`.

The top-level `experiment_index.json` and `independent_interval_sharp_certificate_audit_index.json` are saved alongside them. All 72,000 raw attempts and the completed audit are committed to the Paper 2 research branch.

This is a newly specified synthetic finite-frame experiment, not a reproduction of the unavailable original project simulation. The work remains strictly Paper 2.


### Frame-to-frame sensitivity

The certificate pass rates differed materially across the six realized frames:

| Frame | Realized frame events | MLE failures / 12,000 | Certificate passes / 12,000 |
|---|---:|---:|---:|
| rare seed 20261230 | 19 (1.267%) | 571 | 287 (2.392%) |
| rare seed 20261231 | 20 (1.333%) | 518 | 393 (3.275%) |
| rare seed 20261232 | 25 (1.667%) | 417 | 422 (3.517%) |
| rare seed 20261233 | 16 (1.067%) | 728 | 121 (1.008%) |
| rare seed 20261234 | 26 (1.733%) | 421 | 405 (3.375%) |
| reference seed 20261235 | 101 (6.733%) | 3 | 1,941 (16.175%) |

The reference frame contributed 1,941 of the 3,569 passes (54.4%). The five rare frames contributed 1,628 passes (45.6%) across 60,000 attempts. This is a clear finite-frame dependence: the pooled pass rate is a descriptive weighted average, not a universal certificate probability.
