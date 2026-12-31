# 08 — Competing estimator comparison

Date: 2026-12-26. Status: independent audit comparison; no original
manuscript comparison was available. A method comparison is only fair when
each method's target is stated. Methods that target different populations
are listed separately and are not ranked by bias against one another.

## 1. Targets used in this comparison

- **Parent mean** `mu_P = E_P[m]` in the four-stratum design of 06/07
  (`mu_P = 5.375`).
- **Trimmed/overlap population**: the weighted population induced by
  `min(1/pi, c)` or by overlap weights.
- **Calibrated population**: the population whose known auxiliary totals are
  imposed.
- **Selected population**: `Q(dx) ∝ pi(x) P(dx)`; this is not a target for
  parent inference unless the question is about the catalogue itself.
- **Dark-siren pseudo-true `H0*`**: the maximiser of the expected selected
  event likelihood under the working host-density limit (05).

## 2. Scalar estimator comparison

Notation: `w = 1/pi_hat`; HT uses known parent size `N` (or `n`), Hájek uses
the weight sum denominator. `m` is bounded. "Consistency" means consistency
for the parent mean `mu_P` under the stated model; it is not consistency for a
different target.

| Method | Target | Key assumptions | Consistency for `mu_P` | Bias under misspecified `pi` | Variance / failure properties | Weak-overlap behavior |
|---|---|---|---|---|---|---|
| Horvitz–Thompson with known `pi` | `mu_P` | correct `pi`, known `N`, positive `pi`, finite `E[m^2/pi]` | yes | not applicable (oracle) | design variance; can be huge | undefined/infinite variance if `pi -> 0`; sensitive to scale error |
| Hájek with known `pi` | `mu_P` | correct `pi`, positive `pi`, finite ratio moments | yes | not applicable (oracle) | self-normalised; smaller variance than HT in audit | finite-sample bias grows; undefined if all weights zero |
| Saturated plug-in (validation) | `mu(w_inf)` | validation model correct and identified; cells nonempty | yes if model correct | `O(1)` if prob limit wrong | adds validation variance; failure when a cell has zero validation successes | 2.0% undefined at `pi_min=0.01`; 21.8% at `0.001`; conditional bias -1.89 |
| Logistic parametric plug-in | `mu(w_inf)` | correct functional form (or condition (H)) | yes if correct | biased unless (H) holds | smooth weights; better than saturated when true curve is smooth | can extrapolate probabilities into unobserved region; no guarantee |
| Calibration / post-stratification to known totals | calibrated population | correct auxiliary totals and feasible positive weights | yes if totals imply `mu_P` | removes selected components of error; unrelated totals do not | can be stable if totals are right | empty stratum is repaired only if the total is known and positive; otherwise target is unattainable |
| GREG / regression | `mu_P` if outcome model correct; otherwise model-assisted target | outcome model or known totals | design-unbiased under correct outcome model; biased under misspecified outcome model | depends on both models | small variance if outcome model good | requires outcome model over the whole support; extrapolation risk |
| Entropy balancing | balanced moment population | correct specified moments; feasible weights | target is the moment-balanced population; equals `mu_P` only if the outcome is in the balanced span | can remove bias in balanced directions | stable weights when feasible | low-overlap cells still need support; infeasible if moments cannot be met |
| Doubly robust (AIPW) | `mu_P` | either `pi` correct or outcome model correct | yes under one correct model | consistent under one correct model; not under both wrong | can have large variance if either model extreme | bounded outcome helps; extreme weights remain; positivity still needed |
| Overlap weights / matching | overlap population | positivity; correct `pi` | no for `mu_P`; targets overlap population | targets a different estimand | bounded weights | designed for weak overlap, but changes the target |
| Stabilised / normalised weights | depends: Hájek = `mu_P`; HT with fixed total = `mu_P` if total right | same as base method | same as base method | same as base method | reduces scale of weights; does not remove relative extremes | cannot fix missing strata |
| Truncated weights (`min(1/pi_hat, c)`) | trimmed population | choice of `c`; correct `pi` before trimming | no for `mu_P` unless `c >= max 1/pi` | trades bias for variance | lower RMSE at weak overlap in audit (`c=50` bias -0.95 at `pi_min=0.01`) | target changes; must report trimmed target |
| Regularised / ridge logistic | `mu(w_inf(penalty))` | penalty and model class | not for `mu_P` in general | shrinks extreme weights; bias depends on penalty | avoids separation/zero weights | changes target; penalty must be pre-specified |
| Cross-fitted plug-in | `mu(w_inf)` | model class/regularity | same limit as the chosen learner | does not repair misspecification | removes own-observation bias; covariance needs cross-fitting | same weak-overlap failure |
| Nonparametric `pi` (series/kernel/forest) | `mu_P` | positivity, smoothness, rate conditions | yes asymptotically under regularity | less parametric bias, more variance | slower rates; tuning-sensitive | extreme weights remain; truncation often applied, changing target |

Notes. "Correct specification is sufficient" for HT and Hájek. For Hájek it
is not necessary: condition (H) `E_P[r(m - mu_P)] = 0`, `r = pi/pi_w`, is the
exact condition (04). Calibration can enforce (H) if a known total involves
`m`; unrelated totals cannot. The DR method is consistent when either model
is correct, but it is not a positivity fix.

## 3. What the audit measured for the scalar design

From `results/weak_overlap_grid.csv` (R = 4000; conditional rows use
successful replications only):

| pi_min | method | p success | bias | variance | RMSE |
|---:|---|---:|---:|---:|---:|
| 0.05 | HT known | 1.000 | -0.010 | 0.455 | 0.675 |
| 0.05 | HJ known | 1.000 | -0.026 | 0.145 | 0.382 |
| 0.05 | HJ plug-in | 1.000 | +0.032 | 0.293 | 0.542 |
| 0.05 | HJ Jeffreys fallback | 1.000 | -0.010 | 0.279 | 0.528 |
| 0.05 | post-stratification (known strata totals) | 1.000 | 0.000 | 0.000 | 0.000 |
| 0.05 | post-stratification (validation stratum sizes) | 1.000 | -0.002 | 0.011 | 0.106 |
| 0.01 | HT known | 1.000 | +0.024 | 2.294 | 1.515 |
| 0.01 | HJ known | 1.000 | -0.088 | 0.695 | 0.838 |
| 0.01 | HT plug-in | 0.980 | +0.992 | 11.636 | 3.552 |
| 0.01 | HJ plug-in | 0.980 | +0.183 | 1.617 | 1.285 |
| 0.01 | HJ Jeffreys fallback | 1.000 | +0.015 | 1.518 | 1.232 |
| 0.01 | HJ floor 0.005 fallback | 1.000 | +0.099 | 1.269 | 1.131 |
| 0.01 | post-stratification (known totals) | 0.982 | 0.000 | 0.000 | 0.000 |
| 0.01 | post-stratification (validation sizes) | 0.982 | +0.002 | 0.011 | 0.105 |
| 0.001 | HT known | 1.000 | +0.006 | 23.205 | 4.817 |
| 0.001 | HJ known | 1.000 | -0.794 | 4.288 | 2.218 |
| 0.001 | HJ plug-in | 0.782 | -1.892 | 0.705 | 2.070 |
| 0.001 | HJ Jeffreys fallback | 1.000 | -1.182 | 2.677 | 2.019 |
| 0.001 | HJ floor 0.005 fallback | 1.000 | -1.731 | 0.549 | 1.883 |
| 0.001 | post-stratification (known totals) | 0.327 | 0.000 | 0.000 | 0.000 |
| 0.001 | post-stratification (validation sizes) | 0.327 | +0.001 | 0.011 | 0.107 |

Post-stratification uses the known stratum proportions `q_k = 1/4` and the
fact that `m` is stratum-constant. It achieves zero bias when the catalogue
contains all four strata, because the stratum mean in the catalogue equals
`m_k` exactly. This is a toy advantage: in a real catalogue the outcome is not
constant within strata, and post-stratification only works for outcomes fully
explained by the post-strata. Its failure probability at `pi_min = 0.001`
is 67%, because the catalogue never contains the low stratum. The comparison
illustrates the main point: a method with the right auxiliary information can
beat IPW at weak overlap, but its validity depends on that information, not
on weighting.

## 4. Comparison summary for the scalar target

1. **HT known** has higher RMSE than Hájek known at every `pi_min`. HT is
   sensitive to scale error and retains extreme weights in the numerator.
2. **Plug-in weighting** adds variance and failure probability. At
   `pi_min = 0.01` it has p_success 0.98 and conditional HJ bias +0.18; at
   `0.001` p_success 0.78 and bias -1.89.
3. **Fallbacks** restore a defined estimate but do not restore unbiasedness.
   The fallback with the lowest RMSE at `0.001` (floor 0.005, RMSE 1.883)
   has bias -1.731 and targets a trimmed population.
4. **Post-stratification** is the only method with zero bias here, and only
   because the outcome is stratum-constant and the totals are known. Its
   failure probability is 67% at `pi_min = 0.001`; it is not a general fix.
5. **Doubly robust, GREG, entropy balancing and cross-fitting were not
   simulated in this audit.** Their properties in the table follow from the
   standard theory cited in 09; claiming numerical superiority for them
   without a run would be misleading. The audit therefore does not rank them
   against the simulated methods.

## 5. Nonlinear dark-siren comparison

For the dark-siren target, the relevant comparison is between host-density
limits, not between scalar weighted means. From 05 and 11:

| Working inclusion model / scenario | Host-density distortion `L1` | Pseudo-target `H0*` | Target distortion |
|---|---:|---:|---:|
| S0 correct linear (truth quadratic with `gamma=0`) | 1.5e-17 | 69.998 | -0.002 |
| S1 linear fitted to quadratic truth `gamma=1` | 0.1666 | 73.228 | +3.228 |
| S2 correct quadratic | 5.0e-17 | 69.998 | -0.002 |
| S3 floor 0.10, linear fit | 0.1198 | 72.614 | +2.614 |
| S4 floor 0.02, linear fit | 0.0484 | 71.136 | +1.136 |
| S5 outcome-dependent, interaction omitted | 0.0960 | 71.334 | +1.334 |

A scalar calibration or trimming method would not in general remove these
distortions, because the event likelihood depends on the full weighted host
density and on the detection normalisation. Calibration to the correct mean
redshift would leave the mean-preserving counterexample of 05/12 biased
(`H0*` shifts by +0.020 at `eps = 0.2` with the mean fixed to machine
precision). Any competing method for the dark-siren target must be evaluated
on the full pseudo-target, not on a single moment.

## 6. Fair-comparison warning

Bias comparisons across the following pairs are not meaningful unless the
target is held fixed:

- HT with known total vs Hájek (different normalisations, different targets
  under scale error).
- Truncated/overlap weights vs untrimmed IPW (different populations).
- Calibrated vs uncalibrated (different populations if totals differ).
- Dark-siren correct vs misspecified working model (different pseudo-targets).

The manuscript must state the target of each method and must not present a
lower RMSE from a target-changing method as evidence that the target is
recovered.
