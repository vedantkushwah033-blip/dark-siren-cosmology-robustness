# 06 — Weak-overlap theoretical analysis

Date: 2026-12-26. Status: independent derivation and targeted Monte Carlo.
The original Paper 3 weak-overlap section and `p3_estimator_limits.py` were not
available. This file does not claim to reproduce the reported 75/4000 result
(see 07 and 11). All numbers below come from the new audit experiment in
`scripts/weak_overlap_audit.py`, seed 2026122601, R = 4000.

## 1. Why weak overlap breaks the scalar limits

The limits in 04 need `w_n` to be integrable on the selected support. When
`pi(x) -> 0`, inverse-probability weights explode. Two separate things can fail:

1. **The variance limit.** The Horvitz–Thompson variance involves
   `E_P[ m(X)^2 (1 - pi(X)) / pi(X) ]`, and the Hájek variance involves the
   corresponding ratio terms. If `E_P[m^2 / pi]` is infinite, the asymptotic
   variance is infinite even though the estimator is well defined in each
   sample. Increasing the sample size does not give a finite standard error
   limit.
2. **The estimator itself.** If a validation stratum has no selected units, the
   saturated plug-in estimate `pi_hat = 0`, so the weight `1/pi_hat` is
   undefined. If the catalogue has no selected units in a stratum, any target
   that needs that stratum is not estimable from the catalogue.

## 2. Exact moment threshold for a power-law inclusion curve

Take `X ~ Uniform(0,1)` and `pi(x) = x^alpha` on `(0,1]`, with bounded
`0 <= m(x) <= C`. Then for the unnormalised HT estimator

```
E_P[ 1/pi(X) ]  = integral_0^1 x^{-alpha} dx = 1/(1 - alpha)   for alpha < 1,
                 = infinity                                   for alpha >= 1.
E_P[ m(X)^2 (1-pi(X))/pi(X) ] <= C^2 * E_P[1/pi(X)] < infinity  iff alpha < 1.
```

So the HT variance limit is finite **iff `alpha < 1`** (for bounded `m`; for
`m(x) ~ x^{-beta}` the condition becomes `alpha + 2 beta < 1`). At
`alpha -> 1^-` the variance diverges like `(1-alpha)^{-1}`. If the true
inclusion curve decays as `pi(x) ~ x^alpha` with `alpha >= 1`, no finite
variance limit exists, and the bootstrap or any variance estimator is
unstable. This is the standard positivity/overlap requirement of IPW
(Rosenbaum and Rubin 1983; Crump et al. 2009; Ma and Wang 2020), restated
for this design; it is not a new theorem.

For the Hájek estimator the same threshold applies to the influence function
unless the extreme-weight units have zero outcome deviation. If `m` is
constant on the low-overlap region, the numerator and denominator cancels the
extreme weights and the ratio can remain stable. This special cancellation is
fragile and does not hold for the four-stratum design below, where the low-π
stratum has the largest `m`.

## 3. The audit design

Four strata, equal parent probability `q_k = 1/4`, outcomes
`m = (1, 2.5, 6, 12)`, so the parent mean is `mu_P = 5.375`. True inclusion
probabilities `pi = (0.85, 0.60, 0.25, pi_min)` were varied over
`pi_min in {0.05, 0.02, 0.01, 0.005, 0.002, 0.001}`. Validation and catalogue
parent samples each have size 1600. Selection is Bernoulli within stratum.
The saturated plug-in estimates one inclusion probability per stratum.

The exact cell probabilities are `c_k = q_k pi_k`. For the lowest stratum
`c_4 = pi_min / 4`. The exact probabilities are:

```
P(validation low stratum has zero selected)
    = P(catalogue low stratum empty)
    = (1 - c_4)^{1600} .
P(saturated plug-in undefined)
    = P(validation low zero) * [1 - P(catalogue low empty)]
    = (1 - c_4)^{1600} * [1 - (1 - c_4)^{1600}] .
P(any stratum empty in the catalogue)
    = 1 - P(all four strata have at least one selected)
    = inclusion-exclusion over subsets S:
      sum_{j>=1} (-1)^{j+1} sum_{|S|=j} (1 - sum_{k in S} c_k)^{1600} .
```

These formulas are saved in `results/weak_overlap_events.csv` next to the
Monte Carlo rates.

## 4. Failure probabilities (unconditional)

| pi_min | plug-in undefined MC (SE) | plug-in undefined exact | catalogue empty any MC | catalogue empty any exact | validation zero selected any MC | validation zero selected any exact |
|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.00000 (0) | 1.82e-09 | 0.00000 | 1.82e-09 | 0.00000 | 1.82e-09 |
| 0.02 | 0.00025 (0.00025) | 0.000329 | 0.00000 | 0.000329 | 0.00025 | 0.000329 |
| 0.01 | 0.02025 (0.00223) | 0.01789 | 0.01850 | 0.01822 | 0.02100 | 0.01822 |
| 0.005 | 0.11050 (0.00496) | 0.11690 | 0.12750 | 0.13517 | 0.12825 | 0.13517 |
| 0.002 | 0.23450 (0.00670) | 0.24742 | 0.46675 | 0.44924 | 0.43850 | 0.44924 |
| 0.001 | 0.21775 (0.00653) | 0.22100 | 0.67325 | 0.67029 | 0.68175 | 0.67029 |

The Monte Carlo rates agree with the exact formula within about two MC
standard errors. At `pi_min = 0.01` the saturated plug-in is undefined in
about 2.0% of replications (81/4000 in this run); at `pi_min = 0.001` the
low stratum is missing from the catalogue in 67% of replications.

The plug-in undefined rate peaks near `pi_min = 0.002` and then falls at
`0.001` because the catalogue low stratum becomes empty as often as the
validation low stratum: when both are empty the estimator is not defined as
a plug-in, and the replication drops out of the "undefined because pi_hat=0
on a selected unit" count. This non-monotonicity is a property of the failure
definition, not a sign that weak overlap improves. The catalogue-empty rate
rises monotonically to 0.67.

## 5. Conditioning on successful estimation

The saturated plug-in succeeds only when every catalogue-occupied stratum has
a validation estimate `pi_hat > 0`. Conditional summaries below use only those
replications. This conditioning is itself informative: at `pi_min = 0.001`
the estimator succeeds in 78.2% of replications, and the failures are the
replications with the most extreme weights. Reporting only the conditional
bias therefore hides the failures.

| pi_min | method | n success | p success | bias | variance | RMSE | SE bias |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0.01 | HT known | 4000 | 1.000 | +0.024 | 2.294 | 1.515 | 0.024 |
| 0.01 | HJ known | 4000 | 1.000 | -0.088 | 0.695 | 0.838 | 0.013 |
| 0.01 | HT saturated plug-in (conditional) | 3919 | 0.980 | +0.992 | 11.636 | 3.552 | 0.054 |
| 0.01 | HJ saturated plug-in (conditional) | 3919 | 0.980 | +0.183 | 1.617 | 1.285 | 0.020 |
| 0.001 | HT known | 4000 | 1.000 | +0.006 | 23.205 | 4.817 | 0.076 |
| 0.001 | HJ known | 4000 | 1.000 | -0.794 | 4.288 | 2.218 | 0.033 |
| 0.001 | HT saturated plug-in (conditional) | 3129 | 0.782 | -2.535 | 1.661 | 2.844 | 0.023 |
| 0.001 | HJ saturated plug-in (conditional) | 3129 | 0.782 | -1.892 | 0.705 | 2.070 | 0.015 |
| 0.001 | HJ Jeffreys fallback (unconditional) | 4000 | 1.000 | -1.182 | 2.677 | 2.019 | 0.026 |

Two points follow.

- The saturated plug-in conditional bias is **negative and large** at
  `pi_min = 0.001`: `-1.892` for Hájek and `-2.535` for HT. The conditional
  variance (`0.705` for Hájek) is much smaller than the unconditional variance
  of the fallback (`2.677`), so the conditional summary looks artificially
  precise. This is exactly the "condition on successful estimation" trap.
- Even the oracle-weight Hájek estimator has finite-sample bias `-0.794` at
  `pi_min = 0.001` and RMSE `2.22`. The design is so extreme that the ratio
  estimator is strongly skewed; more catalogue data would reduce variance, but
  1600 parent units per draw is not enough for near-degenerate cells.

The bias-vs-RMSE comparison does not favour any unregularised estimator at
`pi_min <= 0.002`: RMSE is 1.3–4.8 in units where the parent mean is 5.375.

## 6. Pre-specified fallback rules

Before seeing the runs, five fallback rules were fixed for zero validation
counts: Jeffreys smoothing `(s+0.5)/(n+1)`, Laplace smoothing `(s+1)/(n+2)`,
a weight floor `max(pi_hat, 0.005)`, a sensitivity floor `max(pi_hat, 0.001)`,
and pooling the zero stratum to the overall selected rate. All are evaluated
on every replication, so their summaries are unconditional.

| pi_min | rule | bias | variance | RMSE | p defined |
|---:|---|---:|---:|---:|---:|
| 0.01 | Jeffreys | +0.015 | 1.518 | 1.232 | 1.000 |
| 0.01 | Laplace | -0.204 | 1.123 | 1.079 | 1.000 |
| 0.01 | floor 0.005 | +0.099 | 1.269 | 1.131 | 1.000 |
| 0.01 | floor 0.001 | +0.266 | 1.938 | 1.417 | 1.000 |
| 0.01 | pool | +0.136 | 1.692 | 1.308 | 1.000 |
| 0.001 | Jeffreys | -1.182 | 2.677 | 2.019 | 1.000 |
| 0.001 | Laplace | -1.517 | 1.219 | 1.877 | 1.000 |
| 0.001 | floor 0.005 | -1.731 | 0.549 | 1.883 | 1.000 |
| 0.001 | floor 0.001 | -1.015 | 3.420 | 2.109 | 1.000 |
| 0.001 | pool | -1.957 | 0.570 | 2.097 | 1.000 |

All fallbacks remove the undefined-event, but none removes the target bias:
at `pi_min = 0.001` every rule has absolute bias above 1.0. A weight floor
reduces variance by cutting the influence of the rare stratum, but it changes
the estimand (it estimates a trimmed population, see 08 and Section 7). The
floor 0.005 at `pi_min = 0.001` has the smallest variance (`0.549`) and one of
the largest biases (`-1.731`); lower RMSE alone is not evidence of validity.
The Jeffreys rule was the best of these five at the weakest point by RMSE
(`2.019`), but its bias is still `-1.182`.

## 7. Trimming bias is a target change

Weight trimming caps `w = 1/pi` at `c`. For the baseline design
`pi = (0.85, 0.60, 0.25, 0.01)`, the population trimmed target is

```
mu(c) = E_P[ pi min(1/pi, c) m ] / E_P[ pi min(1/pi, c) ] .
```

The analytic values (`results/weak_overlap_trimming_analytic.csv`) are:

| cap c | trimmed target | bias | mass of low stratum in weighted population |
|---:|---:|---:|---:|
| infinity | 5.375 | 0.000 | 0.250 |
| 100 | 5.375 | 0.000 | 0.250 |
| 50 | 4.429 | -0.946 | 0.143 |
| 25 | 3.846 | -1.529 | 0.077 |
| 10 | 3.452 | -1.923 | 0.032 |
| 1 | 2.322 | -3.053 | 0.006 |

Capping at 100 does nothing because `1/0.01 = 100`. Below 100 the rare
high-outcome stratum is progressively down-weighted, so the trimmed target
moves toward the low-outcome strata. In the Monte Carlo at `pi_min = 0.01`,
trimming known weights at 50 gives Hájek bias `-0.975` (RMSE 1.116), and at 10
gives `-1.923` (RMSE 1.930). Trimming lowers variance and MSE, but the
reduction comes from changing the estimand. Any paper that recommends
trimming must report the trimmed target and the bias it introduces, not only
the RMSE.

## 8. Stabilisation and effective sample size

Kish effective sample size for weighted selected catalogue units is
`ESS = (sum w_i)^2 / sum w_i^2`. Summary values from
`results/weak_overlap_ess.csv`:

| pi_min | weights | mean ESS | SD | p05 | median | p95 |
|---:|---|---:|---:|---:|---:|---:|
| 0.05 | oracle | 242.0 | 18.5 | 215.5 | 240.1 | 276.1 |
| 0.01 | oracle | 76.4 | 66.0 | 47.9 | 60.7 | 133.6 |
| 0.01 | plug-in (success) | 81.3 | 80.1 | 13.3 | 60.5 | 191.6 |
| 0.01 | Jeffreys fallback | 90.2 | 80.8 | 18.4 | 70.4 | 205.2 |
| 0.001 | oracle | 356.0 | 245.0 | 4.7 | 515.7 | 549.9 |
| 0.001 | plug-in (success) | 455.3 | 176.6 | 15.1 | 519.9 | 568.7 |
| 0.001 | Jeffreys fallback | 359.6 | 240.8 | 5.9 | 508.1 | 566.5 |

At `pi_min = 0.001` the ESS distribution is bimodal: about two thirds of
replications have no selected low-stratum unit, so the weighted catalogue
contains only moderate weights and the ESS is large (median about 516);
when a low-stratum unit appears with weight 1000, the ESS drops to single
digits (p05 about 5). The mean ESS is therefore high even though the
estimator is unreliable in the majority of replications. A single mean ESS
diagnostic is misleading for weak overlap; the lower tail and the fraction of
replications with a missing stratum should be reported.

Stabilised weights (for example dividing by the mean weight, or using
Hájek normalisation) change the scale but not the relative weights. They
cannot repair a missing stratum, and they can make the HT estimator equal to
Hájek when the denominator is constrained. If the target is the HT total, a
stabilisation that changes the total weight changes the target.

## 9. Estimated versus known weights

In this design the plug-in estimator estimates one Bernoulli probability per
stratum from the validation sample. With 1600 validation units and
`pi_min = 0.01`, the lowest stratum has expected 4 selected validation units,
so `p_hat` is noisy and can be zero. Adding the validation estimation error
to the oracle estimator roughly doubles the variance at `pi_min = 0.01`
(oracle variance 0.695, plug-in conditional variance 1.617) and adds bias.
The direction is consistent with 04: with an independent validation sample,
estimated weights add variance and do not improve the target. The fallback
rules trade a small amount of bias for a large reduction in the failure
probability, but at very weak overlap they cannot recover the parent target.

## 10. What is standard and what is new here

**Standard, from the literature.**

- Positivity/overlap is required for finite IPW variance; the power-law
  threshold `alpha < 1` is the elementary moment calculation above.
- Empty strata make the empirical propensity undefined; smoothing,
  trimming and weight floors are standard practical responses, and each
  changes the estimand or adds bias (Crump et al. 2009; Ma and Wang 2020;
  Haziza and Beaumont 2017 for survey nonresponse).
- Conditioning on successful estimation biases summaries and is not a
  valid inference (the missing-data/selection literature).

**Specific to this audit.**

- The exact empty-stratum and undefined-plug-in probabilities for the
  four-stratum two-sample design, with Monte Carlo agreement.
- The measured non-monotonicity of the "plug-in undefined" event, and the
  bimodality of ESS at very small `pi_min`.
- The explicit bias/RMSE table for pre-specified fallbacks and trimming at
  `pi_min` down to 0.001.

No result here establishes a new weak-overlap theorem. The original
manuscript's claimed 75/4000 weak-overlap failure count could not be checked
because the script, seed and design are missing; our independent design
gives 81/4000 saturated plug-in failures at `pi_min = 0.01` (MC 0.02025).
That numerical coincidence is not a reproduction and must not be reported as
one. See 07 and 11.
