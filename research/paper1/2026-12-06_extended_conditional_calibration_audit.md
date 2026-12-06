# Paper 1 — Extended conditional calibration, prior-support and event-count audit

**Date:** 2026-12-06  
**Branch target:** `research/paper1-independent-artifact-audit-20261205`  
**Source:** original H0 100-replicate campaign artifact `14485703115`  
**Source manifest:** 14,106 entries; all SHA-256 checks passed before analysis.

## Scope and status

This is Paper 1 only. It examines the finite-parent, selection-normalized oracle likelihood before attempting the estimated-inclusion/IPW comparison. It does not develop Paper 2's validation-probability uncertainty method or Paper 3's missing-galaxy hierarchical model.

The source model is synthetic: 1,200 galaxies per parent, four detected events in the original benchmark, Gaussian distance noise 140 Mpc, threshold 250 Mpc, and fixed merger-rate weights. There are ten fixed parent populations. It is not LVK/GWTC data and does not estimate the real Hubble constant.

## Experiment A — expanded fixed-truth H0 sweep

- H0 values: 30, 50, 70, 90, 110, 130, 150, 170, 190, 210, 230, 250, 270, 290 km s⁻¹ Mpc⁻¹.
- 10 fixed parent populations.
- 50 independent event realizations per parent and H0 (500 per H0; 7,000 total).
- Four detected events per realization.
- Posterior prior Uniform(20,300), 561-point grid, spacing 0.5.
- The same parent-frame host mixture and exact selected likelihood were used throughout.

| True H0 | Mean posterior-median bias | RMSE | 68% coverage | 90% coverage | 95% coverage | Mean PIT |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | +2.10 | 6.39 | 0.664 | 0.876 | 0.938 | 0.440 |
| 50 | +3.81 | 11.94 | 0.646 | 0.864 | 0.936 | 0.455 |
| 70 | +5.81 | 17.85 | 0.676 | 0.882 | 0.942 | 0.445 |
| 90 | +7.40 | 21.78 | 0.646 | 0.900 | 0.962 | 0.439 |
| 110 | +11.92 | 30.28 | 0.628 | 0.882 | 0.950 | 0.422 |
| 130 | +16.46 | 38.52 | 0.670 | 0.866 | 0.928 | 0.411 |
| 150 | +17.13 | 39.11 | 0.656 | 0.886 | 0.936 | 0.408 |
| 170 | +17.87 | 40.80 | 0.634 | 0.906 | 0.976 | 0.405 |
| 190 | +15.45 | 37.96 | 0.706 | 0.964 | 0.986 | 0.408 |
| 210 | +9.08 | 33.37 | 0.782 | 0.978 | 0.990 | 0.434 |
| 230 | −1.49 | 27.66 | 0.908 | 0.986 | 0.996 | 0.499 |
| 250 | −15.11 | 28.98 | 0.900 | 0.978 | 0.990 | 0.598 |
| 270 | −30.12 | 38.39 | 0.798 | 0.954 | 0.980 | 0.728 |
| 290 | −43.63 | 47.99 | 0.154 | 0.858 | 0.946 | 0.892 |

Parent-cluster bootstrap intervals use ten parent frames and 20,000 resamples. Selected 68% coverage intervals:
- H0=70: [0.654, 0.698] — includes nominal 0.68.
- H0=150: [0.612, 0.702] — wide and includes nominal.
- H0=230: [0.884, 0.932] — pronounced overcoverage under the bounded prior.
- H0=290: [0.134, 0.174] — pronounced undercoverage near the prior upper edge.

The broad pattern is not monotone: the bounded-prior posterior is overconservative at H0=230–270, then sharply undercovers at H0=290. This is a fixed-truth diagnostic; the global prior-predictive SBC result cannot summarize these conditional differences.

## Experiment B — paired prior upper-bound sensitivity

Identical simulated event sets were re-analysed under Uniform(20,300), Uniform(20,500), and Uniform(20,1000). Four H0 values (70, 150, 230, 290), ten parents, ten event realizations per parent and H0 (100 event sets per H0), four detected events per set: 400 event sets and 1,200 posterior fits.

| H0 | Prior upper | Mean median bias | 68% coverage | 90% coverage | 95% coverage | Mean posterior mass above 300 |
|---:|---:|---:|---:|---:|---:|---:|
| 70 | 300 | +7.78 | 0.66 | 0.91 | 0.95 | 0.000 |
| 70 | 500 | +7.78 | 0.66 | 0.91 | 0.95 | <0.001 |
| 70 | 1000 | +7.78 | 0.66 | 0.91 | 0.95 | <0.001 |
| 150 | 300 | +16.94 | 0.61 | 0.90 | 0.95 | 0.000 |
| 150 | 500 | +24.99 | 0.59 | 0.88 | 0.93 | 0.076 |
| 150 | 1000 | +33.58 | 0.59 | 0.88 | 0.92 | 0.088 |
| 230 | 300 | +0.79 | 0.88 | 0.99 | 0.99 | 0.000 |
| 230 | 500 | +57.69 | 0.57 | 0.88 | 0.94 | 0.440 |
| 230 | 1000 | +135.00 | 0.47 | 0.70 | 0.82 | 0.525 |
| 290 | 300 | −43.52 | 0.15 | 0.90 | 0.97 | 0.000 |
| 290 | 500 | +36.16 | 0.80 | 1.00 | 1.00 | 0.531 |
| 290 | 1000 | +153.40 | 0.56 | 0.84 | 0.93 | 0.636 |

The paired comparison is decisive as a diagnostic: at H0=70, posterior medians barely change when the upper prior bound is expanded. At H0=230 and 290, they move dramatically, and the wider-prior posterior assigns substantial mass above 300. For H0=230 the mean posterior mass above 300 is about 44% under upper bound 500 and 52% under upper bound 1000; for H0=290 it is about 53% and 64%, respectively. At H0=150 the corresponding mean mass is about 8–9%.

This means the previous severe H0=290 result cannot be described simply as a generic likelihood failure or solely as a small numerical grid issue. The posterior is strongly sensitive to prior support in the high-H0 regime. At H0=230 the apparent overcoverage under the 20–300 prior is also partly a truncation artefact: extending support shifts the posterior and changes coverage sharply.

## Experiment C — event-count versus prior-support pilot

A nested event-count experiment tested H0=70, 230, 290; ten parents; five independent event sets per parent and H0. Each set contained 20 detected events; analyses used nested prefixes of 4, 10 and 20 events. The same event sets were analysed under Uniform(20,300) and Uniform(20,1000). Total: 150 event sets and 900 posterior fits.

| H0 | Events | Prior upper | Mean median bias | 68% coverage | Mean posterior mass >300 |
|---:|---:|---:|---:|---:|---:|
| 70 | 4 | 300 | +7.09 | 0.62 | 0.000 |
| 70 | 10 | 300 | +2.44 | 0.64 | 0.000 |
| 70 | 20 | 300 | +0.24 | 0.58 | 0.000 |
| 70 | 20 | 1000 | +0.24 | 0.58 | 0.000 |
| 230 | 4 | 300 | −5.31 | 0.92 | 0.000 |
| 230 | 4 | 1000 | +96.75 | 0.64 | 0.426 |
| 230 | 10 | 300 | −0.66 | 0.70 | 0.000 |
| 230 | 10 | 1000 | +34.10 | 0.54 | 0.262 |
| 230 | 20 | 300 | +4.44 | 0.70 | 0.000 |
| 230 | 20 | 1000 | +12.92 | 0.62 | 0.145 |
| 290 | 4 | 300 | −50.01 | 0.10 | 0.000 |
| 290 | 4 | 1000 | +122.35 | 0.50 | 0.622 |
| 290 | 10 | 300 | −32.99 | 0.30 | 0.000 |
| 290 | 10 | 1000 | +63.40 | 0.64 | 0.564 |
| 290 | 20 | 300 | −24.54 | 0.54 | 0.000 |
| 290 | 20 | 1000 | +33.54 | 0.62 | 0.519 |

This is a small pilot (50 event sets per H0/event-count/prior cell), not a powered coverage study. The direction is nevertheless informative: increasing the event count from 4 to 20 reduces prior sensitivity at H0=230, but does not eliminate it; at H0=290 substantial posterior mass remains above 300 even with 20 events. The 20-event pilot also narrows intervals substantially at H0=70, as expected.

## Scientific interpretation and next steps

1. **Do not yet compare estimated IPW against this oracle as if the oracle baseline were uniformly well-behaved.** First map where the selected likelihood is informative and where prior support dominates.
2. **The high-H0 regime is weakly identified under the current toy detection model.** Posterior mass above 300 under widened priors is a direct diagnostic; the bounded 20–300 analysis hid this.
3. **The H0=70 interior regime is comparatively insensitive to the upper prior bound.** It is a better controlled initial setting for the Paper 1 IPW comparison, while a separate high-H0 stress regime should be retained.
4. **The 4-event setting is intentionally sparse but too weak to support a universal calibration claim.** Event-count effects need larger replication and more parent frames.
5. **The next critical audit is a likelihood-shape and identifiability analysis:** plot normalized log-likelihoods over H0 for representative parent/event draws; examine the asymptotic H0→∞ limit of the selection-normalized likelihood; verify the numerator/denominator algebra independently; then test 4/10/20/50 events and multiple detection thresholds.
6. Only after the oracle behaviour is characterized should the finite-validation estimated-inclusion IPW comparison proceed. Keep catalogue inclusion probability, merger-host weighting and GW detection probability distinct.

## Limitations

- Only ten fixed parent populations were used; cluster uncertainty is therefore estimated from a small number of clusters.
- The expanded sweep has 500 replicates per H0, while the paired prior-support study has only 100 event sets per H0 and the event-count pilot only 50 per H0.
- These are synthetic low-redshift Euclidean experiments with Gaussian distance errors and a hard detection threshold.
- No real catalogue, real GW event, realistic sky localization, detector sensitivity curve, or observed H0 measurement is used.
- These results are preliminary diagnostics, not evidence of a field-level breakthrough.

## Reproducibility

- Source campaign artifact ID: `14485703115`.
- Source artifact SHA-256: `0d6141e8efda49aacba713f1be77548ae61002680461f8585c8d13cb96aad864`.
- All 14,106 source manifest entries verified.
- Raw outputs were generated locally; the reproducible extended workflow and event-count script are committed separately.
- Main/default branch was not modified.


## Experiment D — exact high-H0 likelihood asymptote

The selection-normalized likelihood has a finite, non-zero limit as H0 tends to infinity. Writing \(\mu_i(H_0)=c z_i/H_0\), then \(\mu_i\to0\). Because the fixed host weights \(w_i\) sum to one,

\[
\sum_i w_i\,\mathcal N(d_j;\mu_i(H_0),\sigma^2)
\longrightarrow \mathcal N(d_j;0,\sigma^2),
\]

and

\[
\sum_i w_i\,\Phi\!\left(\frac{\mu_i(H_0)-d_{\rm th}}{\sigma}\right)
\longrightarrow \Phi\!\left(-\frac{d_{\rm th}}{\sigma}\right).
\]

Therefore, for J detected events,

\[
\log L_\infty
=\sum_{j=1}^{J}\log\mathcal N(d_j;0,\sigma^2)
-J\log\Phi\!\left(-\frac{d_{\rm th}}{\sigma}\right),
\]

which is finite and independent of the galaxy redshifts. Thus the conditional-on-detection likelihood does not vanish at arbitrarily high H0. With an unbounded flat prior, the posterior integral would diverge; any finite uniform upper bound is therefore consequential in the weakly identified high-H0 regime.

I evaluated the exact finite-grid profile over H0∈[20,1000] at spacing 0.5 and compared its maximum with this analytic limit, using 50 event realizations at each H0 across ten fixed parent frames.

| True H0 | Mean max-minus-asymptote log likelihood | Mean logL(1000)-logL(300) |
|---:|---:|---:|
| 70 | 106.74 | −34.93 |
| 150 | 19.12 | −9.53 |
| 230 | 5.92 | −3.28 |
| 290 | 3.80 | −2.01 |

The asymptotic tail is negligible at H0=70 but increasingly competitive at H0=150–290. This analytically explains why the posterior changes dramatically when the prior upper bound is extended in the high-H0 regime. It is not merely a grid-resolution problem.

### Event-count effect on the asymptotic tail

A nested pilot (50 event sets per H0, ten parents) evaluates 4, 10 and 20 event prefixes from the same 20-event realization. The mean log-likelihood gap between the finite-grid maximum and the H0→∞ limit grows with event count:

| True H0 | Events | Mean max-minus-asymptote log likelihood |
|---:|---:|---:|
| 70 | 4 | 103.64 |
| 70 | 10 | 264.55 |
| 70 | 20 | 547.54 |
| 230 | 4 | 6.70 |
| 230 | 10 | 15.99 |
| 230 | 20 | 29.20 |
| 290 | 4 | 4.28 |
| 290 | 10 | 8.34 |
| 290 | 20 | 15.85 |

More detected events suppress the asymptotic tail, especially at H0=230, but the 20-event high-H0 case remains much less separated from the tail than the H0=70 case. These are 50-replicate-per-cell pilot results, not final calibration claims.

**Interpretation:** the present four-event conditional likelihood has a weakly identified high-H0 tail. This is an intrinsic consequence of the selected data model and conditioning, not evidence by itself that the likelihood code is wrong. The main Paper 1 IPW comparison should therefore be anchored in an interior regime such as H0=70, with high-H0 stress tests reported separately. Any attempt to remove the tail by adding event-rate information would require a separately derived point-process likelihood and an explicit merger-rate model; it must not be inserted as an ad hoc correction.


## Higher-replication GitHub campaign — superseding confirmation

A separate, larger GitHub Actions campaign has now archived raw replicate-level outputs under `research/paper1/raw_archive/2026-12-06_oracle_calibration/`. This is the stronger fixed-truth calibration reference: 14 H0 values × 10 parent populations × 100 replicates = 14,000 event sets (1,000 per H0), with four detected events per set. It supersedes the 500-per-H0 local sweep above for the H0 grid it covers.

| True H0 | n | Mean median bias | RMSE | 68% coverage | 90% coverage | 95% coverage |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | 1,000 | +2.30 | 7.08 | 0.660 | 0.872 | 0.924 |
| 50 | 1,000 | +4.48 | 13.82 | 0.646 | 0.888 | 0.940 |
| 70 | 1,000 | +5.98 | 19.83 | 0.670 | 0.872 | 0.929 |
| 90 | 1,000 | +7.69 | 23.41 | 0.655 | 0.879 | 0.936 |
| 110 | 1,000 | +12.10 | 30.87 | 0.648 | 0.870 | 0.928 |
| 130 | 1,000 | +14.44 | 35.53 | 0.651 | 0.868 | 0.936 |
| 150 | 1,000 | +17.33 | 39.71 | 0.654 | 0.887 | 0.945 |
| 170 | 1,000 | +18.65 | 41.98 | 0.621 | 0.895 | 0.959 |
| 190 | 1,000 | +13.08 | 36.50 | 0.719 | 0.965 | 0.992 |
| 210 | 1,000 | +7.40 | 33.04 | 0.796 | 0.974 | 0.994 |
| 230 | 1,000 | −1.27 | 29.75 | 0.890 | 0.972 | 0.985 |
| 250 | 1,000 | −13.25 | 28.15 | 0.900 | 0.979 | 0.992 |
| 270 | 1,000 | −29.94 | 37.71 | 0.785 | 0.962 | 0.988 |
| 290 | 1,000 | −45.38 | 49.76 | 0.135 | 0.840 | 0.951 |

The higher-replication result confirms the broad pattern from the local sweep: H0=230–250 is overcovered under the bounded 20–300 prior, while H0=290 has severe 68% undercoverage and a large negative median bias. H0=70's 68% coverage is 0.670 in this campaign, close to nominal, although its posterior-CDF PIT remains non-uniform (mean 0.454; KS p≈8.8×10⁻⁶). This reinforces the need to distinguish interval coverage from full posterior calibration.

The same GitHub campaign contains a 1,000-event-set-per-H0 prior-support comparison at H0=70 and 290:

| True H0 | Prior upper | Mean median bias | 68% coverage | 90% coverage | 95% coverage |
|---:|---:|---:|---:|---:|---:|
| 70 | 300 | +5.69 | 0.664 | 0.906 | 0.944 |
| 70 | 500 | +5.71 | 0.664 | 0.906 | 0.944 |
| 70 | 1000 | +5.72 | 0.664 | 0.906 | 0.944 |
| 290 | 300 | −44.09 | 0.126 | 0.853 | 0.957 |
| 290 | 500 | +36.42 | 0.776 | 0.993 | 0.998 |
| 290 | 1000 | +158.63 | 0.499 | 0.829 | 0.913 |

This larger paired experiment independently confirms that the upper prior bound barely affects H0=70, but materially changes H0=290. It strengthens the conclusion that high-H0 behaviour is dominated by the non-vanishing likelihood tail and prior support under the current conditional-on-detection model.

**Raw GitHub archive:** `research/paper1/raw_archive/2026-12-06_oracle_calibration/fixed_truth_h0_sweep/` and `research/paper1/raw_archive/2026-12-06_oracle_calibration/prior_upper_bound_sensitivity/`. Each folder includes replicate-level CSVs, parent summaries, design metadata and SHA-256 manifests.


## Experiment E — grouped out-of-sample predictive value of ESS and maximum weight

I ran a five-fold grouped cross-validation on the 599 successful rows from the 100-replicate paired IPW/oracle campaign. All six condition rows belonging to a parent/event replicate were kept in the same fold. The baseline model used only the six known gamma × validation-size condition indicators. The augmented model added two weight diagnostics: log minimum catalogue Kish ESS and log maximum normalized weight, standardized using training-fold data only. Cluster bootstrap resampling was performed over the 100 replicate groups (2,000 resamples).

| Outcome | Baseline | With diagnostics | Difference |
|---|---:|---:|---:|
| Noncoverage 68% — Brier | 0.2531 | 0.2495 | −0.0036 |
| Noncoverage 68% — AUC | 0.4383 | 0.5325 | +0.0942 |
| Noncoverage 90% — Brier | 0.1827 | 0.1782 | −0.0045 |
| Noncoverage 90% — AUC | 0.5138 | 0.5953 | +0.0815 |
| Noncoverage 95% — Brier | 0.1340 | 0.1319 | −0.0021 |
| Noncoverage 95% — AUC | 0.5110 | 0.5579 | +0.0470 |
| Absolute IPW-minus-oracle median-bias difference — MAE | 2.4553 | 2.4461 | −0.0093 |
| Absolute IPW-minus-oracle median-bias difference — RMSE | 3.1461 | 3.1463 | +0.0002 |

Replicate-cluster bootstrap 95% intervals for the AUC improvements:
- 68% noncoverage: [0.0122, 0.1741] (positive).
- 90% noncoverage: [−0.0031, 0.1681] (includes zero).
- 95% noncoverage: [−0.0331, 0.1339] (includes zero).

The corresponding Brier-score difference intervals all include zero; so do the log-loss difference intervals. The MAE difference for absolute median-bias error is −0.0093 with 95% interval [−0.0626, 0.0441], and the RMSE difference interval is [−0.0549, 0.0561].

**Interpretation:** adding ESS and maximum-weight diagnostics provides some out-of-sample ranking/discrimination for 68% interval noncoverage beyond the known experimental condition labels, with weaker evidence at 90% and 95%. It does not demonstrate reliable probability calibration, and it does not materially improve prediction of absolute median-bias error. Therefore ESS and maximum normalized weight should be presented as warning/triage diagnostics, not as a validated universal failure threshold or a substitute for downstream calibration checks.

**Reproducibility:** `scripts/audit_paper1_weight_diagnostic_cross_validation.py`; raw predictions, metrics, cluster-bootstrap draws, intervals, and design are archived under `research/paper1/raw_archive/2026-12-11_weight_diagnostic_grouped_cv_100rep/`.


## Experiment F — gamma-specific diagnostic interactions

The first grouped-CV model assumed the same ESS/maximum-weight relationship across all three curvature regimes. Since the descriptive correlations changed sign with gamma, I ran a more flexible pre-specified comparison on the same 599 successful paired rows: condition-only; condition plus global diagnostics; and condition plus gamma-specific diagnostic slopes. Five-fold grouped CV again held out complete replicate groups, with 2,000 replicate-cluster bootstrap resamples.

| Outcome | Condition only | Global diagnostics | Gamma-interaction diagnostics |
|---|---:|---:|---:|
| Noncoverage 68% — AUC | 0.416 | 0.493 | 0.499 |
| Noncoverage 68% — Brier | 0.2549 | 0.2567 | 0.2565 |
| Noncoverage 90% — AUC | 0.442 | 0.505 | 0.547 |
| Noncoverage 90% — Brier | 0.1867 | 0.1872 | 0.1834 |
| Noncoverage 95% — AUC | 0.481 | 0.448 | 0.475 |
| Noncoverage 95% — Brier | 0.1358 | 0.1384 | 0.1368 |
| Absolute median-bias difference — MAE | 2.496 | 2.475 | 2.231 |
| Absolute median-bias difference — RMSE | 3.191 | 3.189 | 2.855 |

For gamma-interaction diagnostics minus condition-only, replicate-cluster bootstrap 95% intervals were:
- Absolute median-bias difference MAE: [−0.360, −0.176].
- Absolute median-bias difference RMSE: [−0.452, −0.228].
- 68% noncoverage AUC difference: [+0.010, +0.157].
- 90% noncoverage AUC difference: [+0.024, +0.178].
- 95% noncoverage AUC difference: [−0.096, +0.079].
- Brier-score difference intervals include zero for all three coverage levels.

**Interpretation:** the gamma-specific diagnostic model materially improves grouped out-of-sample prediction of absolute IPW-minus-oracle median-bias error and improves ranking of 68%/90% noncoverage risk, while probability calibration (Brier/log-loss) does not show a clear improvement. The global diagnostic model alone does not improve continuous bias-error prediction. This supports the earlier observation that ESS/weight-concentration signals are curvature-dependent rather than governed by a universal monotone threshold.

This is still exploratory: only 100 replicate groups and three simulated curvature values are available, and the model is evaluated within those known regimes. It does not establish transfer to unseen misspecification forms or real catalogues. The 300-replicate campaign should replicate this analysis before the paper makes a strong diagnostic-prediction claim.

**Reproducibility:** `scripts/audit_paper1_weight_diagnostic_interaction_cv.py`; raw predictions, bootstrap draws, intervals and design are archived under `research/paper1/raw_archive/2026-12-13_weight_diagnostic_interaction_cv_100rep/`.
