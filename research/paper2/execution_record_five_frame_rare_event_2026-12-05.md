# Paper 2 — five-frame rare-event validation study and paired selection audit

**Execution date:** 2026-12-05  
**Primary successful run:** [GitHub Actions 47486315807](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47486315807)  
**Paired success-selection audit:** [GitHub Actions 47486740768](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47486740768)  
**Output directory:** research/paper2/experiments/rare_event_srswor_2026-12-05_multiframe5seed/  
**Branch:** research/paper2-finite-validation-uncertainty-20261205

## 1. What was run

Six finite frames, each with M=1500, were studied: one moderate-event reference frame and five independent rare-event frames. For every frame, 10,000 independent SRSWOR validation draws were generated at n=100, 300, and 600.

- 18 design groups.
- 180,000 attempted nonlinear sample-MLE fits and 180,000 raw replicate records.
- A one-step estimate was recorded for every draw, including draws with no finite sample MLE.
- The nonlinear MLE remained unpenalized; no failed fit was repaired or silently discarded.
- Python 3.12.16 and NumPy 2.5.5.

### Finite-frame realizations

| Scenario | Seed | Generator beta | Frame events | Frame prevalence |
|---|---:|---:|---:|---:|
| moderate reference | 20261206 | (-3.0, 0.9) | 93 | 6.200% |
| rare frame 1 | 20261207 | (-4.5, 0.9) | 24 | 1.600% |
| rare frame 2 | 20261208 | (-4.5, 0.9) | 28 | 1.867% |
| rare frame 3 | 20261209 | (-4.5, 0.9) | 26 | 1.733% |
| rare frame 4 | 20261210 | (-4.5, 0.9) | 29 | 1.933% |
| rare frame 5 | 20261211 | (-4.5, 0.9) | 31 | 2.067% |

Each frame has its own finite-frame MLE target, information matrix, and score population. Results are conditional on that realized frame.

## 2. MLE existence and failure rates across five rare frames

For each validation size there were 50,000 attempts across the five rare frames.

| n | Total failures | Pooled failure rate | Frame-specific range | Median frame rate |
|---:|---:|---:|---:|---:|
| 100 | 8,435 / 50,000 | **16.87%** | 12.85%–21.48% | 16.24% |
| 300 | 121 / 50,000 | **0.242%** | 0.07%–0.42% | 0.27% |
| 600 | 0 / 50,000 | 0% | 0%–0% | 0% |

Failure breakdown across the five rare frames:
- n=100: 7,373 all-zero samples; 1,009 complete-separation samples; 53 numerical line-search failures.
- n=300: 102 all-zero samples; 18 complete-separation samples; 1 numerical line-search failure.
- n=600: no recorded failures.

For the 6.2% reference frame, the n=100 failure rate was 0.24% (24/10,000); there were no recorded failures at n=300 or 600.

The one-covariate separation check is specialized to an intercept plus a continuous scalar covariate; it is not a general multivariable separation algorithm. The numerical line-search status is kept distinct from mathematically non-existent finite MLEs.

## 3. One-step estimator: all-draw design covariance check

Define
[
\tilde\beta_S=\hat\beta_F+A_M^{-1}\bar u_S.
]
Under SRSWOR its conditional finite-frame covariance is exactly
[
V_{lin}(n)=\frac{1-n/M}{n}A_M^{-1}S_{u,M}A_M^{-1}.
]

The empirical all-draw one-step trace covariance ratio, divided by the exact linearized trace covariance, varied across the five rare frames as follows:

| n | Minimum | Maximum | Comment |
|---:|---:|---:|---|
| 100 | 0.9916 | 1.0190 | Within about 2% of one |
| 300 | 0.9831 | 1.0261 | Within about 2.7% of one |
| 600 | 0.9748 | 1.0067 | Within about 2.6% of one |

This is a finite Monte Carlo verification, not the proof of the identity. The exact result follows algebraically from the SRSWOR covariance of the finite-population score mean.

## 4. Paired nonlinear-MLE versus one-step covariance on the same successful draws

A new post-hoc audit computes the nonlinear-MLE covariance and the one-step covariance using the **same exact validation draws for which the nonlinear MLE succeeded**. This removes the earlier mismatch where a success-only nonlinear covariance was compared directly with an unconditional all-draw linearized covariance.

The ratio below is
[
\frac{\operatorname{tr}\{\widehat{\operatorname{Cov}}(\hat\beta_S\mid\text{success})\}}
{\operatorname{tr}\{\widehat{\operatorname{Cov}}(\tilde\beta_S\mid\text{same successful draws})\}}.
]

Across the five rare frames:

| n | Median paired trace ratio | Range |
|---:|---:|---:|
| 100 | 3.1163 | 1.8029–3.7556 |
| 300 | 2.0625 | 1.6981–2.5149 |
| 600 | 1.3003 | 1.2408–1.3816 |

The paired covariance contrast remains above one in all 15 rare-frame/design groups. It decreases with larger validation samples but is not eliminated at n=600. This is descriptive evidence for the five specified finite frames, not a universal inflation factor or a theorem.

## 5. Conditioning changes the one-step distribution's location

The same audit compares the one-step estimator among successful MLE draws with its all-draw distribution.

At n=100, the beta0 mean error of the all-draw one-step estimator was small across the five frames (between -0.0084 and +0.0192). After restricting to draws where the nonlinear MLE succeeded, the beta0 one-step mean error shifted to the positive range **+0.1461 to +0.2891**.

This shows why success-only covariance comparisons require care: conditioning on MLE existence changes the distribution, including its location. At n=600 there were no failures, so the success-only and all-draw sets coincide. The trace covariance of the success-only one-step estimator happened to remain close to the all-draw trace in this particular study, but that does not imply the conditional distributions are the same.

Consequently:
- all-draw one-step covariance versus (V_{lin}) is a design-based identity check;
- MLE versus one-step covariance on the same successful draws is a nonlinear-remainder diagnostic on the accepted subset;
- neither is an unconditional covariance for a nonlinear MLE that does not exist on all design draws.

## 6. Independent reconstruction and durable data

The primary run's audit index reports:
- `checks_passed: true`;
- 6 scenario folders;
- 18 design groups;
- 180,000 raw replicate rows.

The separate selection-conditioning audit reconstructed all 18 groups from the committed raw CSVs and saved:
- `selection_conditioning_audit.csv`;
- `selection_conditioning_audit.json`.

It independently recalculated the paired success-only covariance comparisons, all-draw one-step covariance ratios, success-only one-step covariance ratios, mean shifts, and raw/summary hashes.

All six scenario folders contain:
- `replicate_estimates.csv`;
- `design_summary.csv`;
- `manifest.json`;
- `independent_audit.json`.

The top-level index files record the scenario seeds, frame event counts, full-frame MLE targets, software versions, row counts, and SHA-256 digests.

## 7. Scientific interpretation and limitations

The strongest supported conclusions are:
1. For this finite-frame SRSWOR setup, the one-step covariance identity has been independently reconstructed and its empirical Monte Carlo trace ratios remain close to one across six frames and three validation sizes.
2. The unpenalized nonlinear logistic MLE has a substantial non-existence/numerical failure rate for n=100 in these rare-event frames, sharply reduced at n=300 and zero in this set of frames at n=600.
3. On the exact same successful draws, nonlinear-MLE covariance is larger than one-step covariance in every rare-frame/sample-size group in this experiment.
4. Conditioning on fit success visibly shifts the one-step estimator's mean at n=100, so success-only MLE summaries must not be interpreted as unconditional design summaries.

Limitations:
- Only five independently generated rare-event frames were used; this is not enough for a general frame-generation probability law.
- The model is correctly specified and has one continuous covariate plus intercept.
- The separation diagnostic is one-dimensional.
- The Newton routine's numerical convergence policy is part of the experiment and should be sensitivity-checked.
- The experiment is newly specified and **not a reproduction of the unavailable original project simulation**.
- No exact finite-sample variance theorem for the nonlinear MLE is claimed.
- No novelty claim is established.

The next theoretical task remains to prove a conditional-on-existence/localization remainder bound under SRSWOR and state how the failure event is handled. This work remains Paper 2 only.
