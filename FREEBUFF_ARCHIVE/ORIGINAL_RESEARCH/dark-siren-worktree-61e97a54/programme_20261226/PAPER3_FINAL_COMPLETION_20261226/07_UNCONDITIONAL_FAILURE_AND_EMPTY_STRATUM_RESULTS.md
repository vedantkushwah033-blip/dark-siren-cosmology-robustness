# 07 — Unconditional failure and empty-stratum results

Date: 2026-12-26. Status: new independent Monte Carlo audit. This file reports
the ten failure/weak-overlap items required by the mission. The original
`p3_estimator_limits.py` and its data are absent; these are new results, not a
reproduction. All numbers are from `scripts/weak_overlap_audit.py`
(seed 2026122601, R = 4000, 4100 rows of output across methods and π grids).
The figures are `figures/weak_overlap_failure_and_rmse.png` and
`figures/weak_overlap_trimming_bias.png`.

## Design in one paragraph

Four strata with parent probabilities 1/4 each and values `m = (1, 2.5, 6, 12)`
give parent mean `mu_P = 5.375`. Inclusion probabilities are
`(0.85, 0.60, 0.25, pi_min)`. Validation parent sample size is 1600 and
catalogue parent sample size is 1600, independent. A saturated plug-in fits one
inclusion probability per stratum on the validation sample and uses the
catalogue to form HT and Hájek estimates. Known-weight oracle versions and five
pre-specified fallbacks are also computed. Every replication is retained; no
replication is discarded.

## Item 1 — Unconditional replug-in failure probability

| pi_min | plug-in undefined MC | SE | exact | p_plugin_success |
|---:|---:|---:|---:|---:|
| 0.05 | 0.00000 | 0 | 1.82e-09 | 1.00000 |
| 0.02 | 0.00025 | 0.00025 | 0.00033 | 0.99975 |
| 0.01 | 0.02025 | 0.00223 | 0.01789 | 0.97975 |
| 0.005 | 0.11050 | 0.00496 | 0.11690 | 0.88950 |
| 0.002 | 0.23450 | 0.00670 | 0.24742 | 0.76550 |
| 0.001 | 0.21775 | 0.00653 | 0.22100 | 0.78225 |

At the mission baseline `pi_min = 0.01`, 81 of 4000 replications have an
undefined saturated plug-in. The exact formula gives 0.01789 (about 71.6 of
4000). The difference is within Monte Carlo error (`SE 0.00223`).
**This 81/4000 is not the original report's 75/4000.** The original design is
unknown, so the two numbers must not be equated.

## Item 2 — Catalogue-empty and validation-zero events

| pi_min | cat empty any MC | cat empty any exact | cat empty low MC | validation zero any MC | validation zero any exact |
|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.00000 | 1.82e-09 | 0.00000 | 0.00000 | 1.82e-09 |
| 0.02 | 0.00000 | 0.00033 | 0.00000 | 0.00025 | 0.00033 |
| 0.01 | 0.01850 | 0.01822 | 0.01850 | 0.02100 | 0.01822 |
| 0.005 | 0.12750 | 0.13517 | 0.12750 | 0.12825 | 0.13517 |
| 0.002 | 0.46675 | 0.44924 | 0.46675 | 0.43850 | 0.44924 |
| 0.001 | 0.67325 | 0.67029 | 0.67325 | 0.68175 | 0.67029 |

Because the low stratum has the smallest cell probability, "any stratum
empty" is almost always "the low stratum is empty". At `pi_min = 0.001`, the
catalogue has no low-stratum unit in 67% of replications. No estimator can
recover the parent mean from such a catalogue without a model or a known
total; the oracle-weight estimator also lacks the required units.

## Item 3 — Exact empty-stratum formula and agreement

For cell probabilities `c_k = q_k pi_k`, each family's zero-event
probability is `(1 - c_4)^N`. At `pi_min = 0.01`,
`c_4 = 0.0025` and `N = 1600`, so `(0.9975)^1600 = 0.018224`. The saturated
plug-in is undefined when the validation low count is zero and the catalogue
low count is positive:

```
P(undefined) = (1 - c_4)^{1600} * [1 - (1 - c_4)^{1600}] = 0.017892.
```

The Monte Carlo values agree within two standard errors over the whole grid
(see `results/weak_overlap_events.csv`). The any-stratum formula uses
inclusion-exclusion over the four cells and also matches. This validates the
simulation code for the failure events.

## Item 4 — Conditioning bias of successful saturated plug-in

| pi_min | n success | p success | HJ conditional bias | HJ conditional variance | HJ conditional RMSE | MCSE bias |
|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 3919 | 0.97975 | +0.183 | 1.617 | 1.285 | 0.020 |
| 0.005 | 3558 | 0.88950 | -0.139 | 2.046 | 1.437 | 0.024 |
| 0.002 | 3062 | 0.76550 | -1.302 | 1.648 | 1.828 | 0.023 |
| 0.001 | 3129 | 0.78225 | -1.892 | 0.705 | 2.070 | 0.015 |

The HT conditional biases at the same points are `+0.992`, `+0.403`,
`-1.614`, and `-2.535`. The sign changes with `pi_min`, and at `0.001` the
bias is larger than the parent mean's spread. Conditioning makes the
variance look small (`0.705` at `0.001`) because the hardest replications are
removed. Any table that reports only "successful" fits must also report the
success probability and the failures.

## Item 5 — Comparison with oracle-weight estimators

The oracle known-weight Hájek estimator is defined in every replication, but
it is not unbiased at very weak overlap:

| pi_min | HJ known bias | HJ known variance | HJ known RMSE | HT known RMSE |
|---:|---:|---:|---:|---:|
| 0.01 | -0.088 | 0.695 | 0.838 | 1.515 |
| 0.005 | -0.193 | 1.286 | 1.150 | 2.065 |
| 0.002 | -0.519 | 2.909 | 1.783 | 3.376 |
| 0.001 | -0.794 | 4.288 | 2.218 | 4.817 |

The finite-sample downward bias grows as `pi_min` falls. It is a
ratio-estimator bias driven by the rare high-weight stratum and does not
contradict the probability limit in 04; it shows that the limit is a poor
guide at `n = 1600`. HT known RMSE is about 1.7–2.2 times HJ known RMSE at
all `pi_min`, because HT keeps the extreme scale error while HJ cancels it
through the denominator.

## Item 6 — Pre-specified fallback rules

| pi_min | Jeffreys bias/RMSE | Laplace bias/RMSE | floor 0.005 bias/RMSE | floor 0.001 bias/RMSE | pool bias/RMSE |
|---:|---:|---:|---:|---:|---:|
| 0.01 | +0.015 / 1.232 | -0.204 / 1.079 | +0.099 / 1.131 | +0.266 / 1.417 | +0.136 / 1.308 |
| 0.005 | -0.128 / 1.558 | -0.499 / 1.310 | -0.421 / 1.166 | +0.232 / 1.765 | -0.362 / 1.534 |
| 0.002 | -0.704 / 1.888 | -1.126 / 1.676 | -1.336 / 1.633 | -0.435 / 2.021 | -1.507 / 1.916 |
| 0.001 | -1.182 / 2.019 | -1.517 / 1.877 | -1.731 / 1.883 | -1.015 / 2.109 | -1.957 / 2.097 |

All five rules give a defined estimate in every replication. None is
unbiased at `pi_min = 0.001`. The variance of the floored estimator is the
smallest at `0.001` (`0.549`), which is the expected consequence of capping
large weights; the bias is `-1.731`. The fallback chosen before the runs
for the audit summary was Jeffreys with floor sensitivity `0.001`; at
`pi_min = 0.001` both floors and Jeffreys remain biased. Fallbacks are
stabilisers, not repairs.

## Item 7 — Trimming changes the target

At `pi_min = 0.01`, `1/pi_min = 100`. Analytic trimming of known weights:

| cap | target | bias |
|---:|---:|---:|
| infinity / 100 | 5.375 | 0.000 |
| 50 | 4.429 | -0.946 |
| 25 | 3.846 | -1.529 |
| 10 | 3.452 | -1.923 |
| 1 | 2.322 | -3.053 |

Monte Carlo at `pi_min = 0.01` reproduces the same pattern for HJ known:
cap 50 bias `-0.975` (RMSE 1.116), cap 10 bias `-1.923` (RMSE 1.930). HT
known behaves similarly. Trimming reduces RMSE at strong weak overlap but
the reduced RMSE measures the trimmed target, not the parent mean. See
`figures/weak_overlap_trimming_bias.png`.

## Item 8 — Stabilisation and effective sample size

At `pi_min = 0.001` the oracle-weight ESS has mean 356, SD 245, p05 4.7,
median 516, p95 550. The distribution is bimodal: high ESS when the low
stratum is unselected (two thirds of draws), very low ESS when a weight-1000
unit appears. The plug-in-success ESS has mean 455, SD 177, p05 15, median
520. The Jeffreys fallback has mean 360, SD 241, p05 5.9.

A high mean ESS at weak overlap is therefore not a sign of good overlap. The
paper must report the lower tail of ESS and the fraction of empty strata.
Stabilised weights do not change relative weights and cannot fix a missing
stratum; if they change the total weight, they change the HT target.

## Item 9 — Trend across `pi_min` and Monte Carlo uncertainty

- Plug-in failure probability rises from 0 at `0.05` to 0.020 at `0.01`,
  0.111 at `0.005`, 0.235 at `0.002`, and 0.218 at `0.001`. The last value
  falls because the catalogue-low-empty and validation-low-zero events
  overlap at `0.001`; the catalogue-empty probability itself rises to 0.673.
- Conditional HJ bias moves from +0.183 at `0.01` to -1.302 at `0.002` and
  -1.892 at `0.001`.
- Oracle HJ RMSE moves from 0.838 at `0.01` to 2.218 at `0.001`.
- All Monte Carlo SEs are in the result CSVs. The largest SE for the plug-in
  failure probability is `0.00670` at `0.002`; conditional bias SEs are
  `0.015–0.024` at the two weakest points.

## Item 10 — Relation to the original 75/4000 claim

The original script, seed, stratum values and failure definition are missing.
Our independent design gives 81/4000 saturated plug-in failures at
`pi_min = 0.01`, with exact probability 0.01789 and MC probability 0.02025
(SE 0.00223). We cannot say whether the original 75/4000 used the same
definition, the same `pi_min`, or the same number of strata. We record it as
**unverifiable**, not replicated. Any manuscript statement that cites
75/4000 must be withdrawn until the original code is recovered.

## Summary

Weak overlap causes three distinct problems: (i) undefined propensity
estimates in empty validation cells, (ii) missing catalogue strata that no
weighting can repair, and (iii) large finite-sample bias and variance even
with known weights. Saturated plug-in summaries conditioned on success hide
these problems. Pre-specified fallbacks and trimming can make every estimate
defined, but they do not restore the parent target; trimming changes the
target explicitly. These are standard survey/IPW facts; the audit quantifies
them for this design and does not establish a new theorem.
