# Paper 2 execution record — third independent six-frame sample-Hessian certificate set

**Execution date:** 2026-12-05  
**Experiment, independent certificate audit, and GitHub persistence:** [Actions run 47491492809](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47491492809)  
**Independent raw covariance reconstruction:** [Actions run 47492021855](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47492021855)  
**Output directory:** `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_third_seedset_rep10000/`

## 1. Frozen design and durable output

This third independently generated frame set evaluated the sample-Hessian-whitened sufficient condition with the original (1/4) global Hessian-Lipschitz bound.

- Five rare-event frames: seeds 20261218–20261222.
- One reference frame: seed 20261223.
- (M=1500), (n\in\{100,300,600,1000,1200,1350\}).
- 10,000 SRSWOR draws per frame/size.
- 36 design groups and **360,000 attempt-level records**.

The experiment and independent certificate audit both passed. The workflow also uploaded the complete experiment directory as an additional GitHub Actions artifact and committed the full raw output, summaries, manifests, and audit JSON files to the Paper 2 branch.

## 2. Parent-frame realizations

| Frame | Seed | Events | Realized prevalence |
|---|---:|---:|---:|
| Rare 11 | 20261218 | 27 | 1.800% |
| Rare 12 | 20261219 | 22 | 1.467% |
| Rare 13 | 20261220 | 28 | 1.867% |
| Rare 14 | 20261221 | 21 | 1.400% |
| Rare 15 | 20261222 | 27 | 1.800% |
| Reference 3 | 20261223 | 92 | 6.133% |

Each frame has its own fixed-frame logistic target, information matrix, score population, and design distribution.

## 3. Nonlinear MLE existence/failure

Across 360,000 validation draws:
- 349,678 successful unpenalized logistic MLE fits;
- 10,322 failures;
- 9,074 all-zero samples;
- 1,158 complete-separation samples;
- 90 numerical line-search failures.

| n | Attempts | Failed fits | Failure rate |
|---:|---:|---:|---:|
| 100 | 60,000 | 10,043 | 16.7383% |
| 300 | 60,000 | 279 | 0.4650% |
| 600 | 60,000 | 0 | 0% |
| 1000 | 60,000 | 0 | 0% |
| 1200 | 60,000 | 0 | 0% |
| 1350 | 60,000 | 0 | 0% |

The failures remain distinct in the raw ledger. No failed estimate was repaired using penalization.

## 4. Original sample-Hessian certificate sensitivity

With the (1/4) global derivative bound, the sufficient condition passed **143/360,000 attempts**:
- 0.03972% of all draws;
- 0.04089% of successful sample MLE fits.

By validation size:

| n | Passes / 60,000 | Pass rate |
|---:|---:|---:|
| 100 | 1 | 0.00167% |
| 300 | 6 | 0.0100% |
| 600 | 6 | 0.0100% |
| 1000 | 14 | 0.0233% |
| 1200 | 36 | 0.0600% |
| 1350 | 80 | 0.1333% |

The certificate passed no draw at the first three sizes in most rare frames. The reference frame accounts for most passes. This repeats the low-sensitivity result from the first two frame sets and is not a practical fit-existence classifier.

Among 143 certified draws:
- zero mathematical non-existence cases;
- zero certified numerical failures;
- zero observed remainder-bound violations.

The maximum certified observed-remainder/bound ratio was **0.006725**.

## 5. Independent covariance reconstruction

The separate raw-ledger covariance audit passed all six scenarios and 36 design groups, independently recalculating one-step and successful-MLE covariance matrices and their coefficient mean errors from the 360,000 raw rows.

Across all groups, empirical one-step covariance trace divided by its exact finite-frame linearized covariance trace ranged from **0.9812 to 1.0330**.

The nonlinear-MLE covariance was compared with the one-step covariance on exactly the same successful draws:

| n | Median paired MLE / one-step trace ratio | Across-frame range |
|---:|---:|---:|
| 100 | 2.7711 | 2.2526–3.7058 |
| 300 | 2.1061 | 1.1732–3.1905 |
| 600 | 1.2845 | 1.0754–1.4951 |
| 1000 | 1.1464 | 1.0460–1.1918 |
| 1200 | 1.1152 | 1.0400–1.1514 |
| 1350 | 1.0987 | 1.0308–1.1280 |

The paired nonlinear-MLE covariance is above the one-step covariance in all 36 groups. The median discrepancy decreases as validation size grows but remains above one at (n=1350). These are design-specific paired finite-frame summaries, not a universal variance correction.

## 6. Independent audit and checksums

The primary audit index reports `checks_passed: true`, six frame folders, 36 design groups, and 360,000 rows. The covariance audit independently recomputed:
- all-draw one-step covariance and mean-error matrices;
- success-only nonlinear-MLE covariance and mean-error matrices;
- paired MLE/one-step covariance ratios on identical successful draws;
- all attempt/status totals;
- raw/summary SHA-256 checksums.

The top-level covariance output is `independent_raw_covariance_audit.json`.

## 7. Interpretation

The third frame set independently confirms that:
1. The one-step SRSWOR covariance is numerically reproduced by the raw repeated-sample experiment.
2. The nonlinear sample MLE can fail in a substantial fraction of (n=100) draws under rare events, with a much smaller failure frequency at (n=300) and none observed at (n\ge600) in these six frames.
3. The nonlinear-MLE covariance is larger than the one-step covariance in each of the 36 paired design groups.
4. The original (1/4) sample-Hessian certificate remains extremely conservative (143 passes in 360,000 attempts).

The exact global derivative constant and interval-sharp certificate are separate, later mathematical refinements and must not be retroactively attributed to this original-bound run.

This is a newly specified synthetic finite-frame experiment, not reproduction of the unavailable original simulation. It remains strictly Paper 2.
