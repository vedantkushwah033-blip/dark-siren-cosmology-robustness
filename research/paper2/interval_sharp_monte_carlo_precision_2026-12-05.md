# Paper 2 — interval-sharp certificate Monte Carlo precision assessment

**Date:** 2026-12-05  
**Precision workflow:** [GitHub Actions 47491610584](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47491610584)  
**Source data:** `research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fifth_seedset_interval_sharp_2000/`  
**Method:** 95% Wilson score intervals for independent SRSWOR validation draws, conditional on each realized finite frame.

## 1. Purpose and interpretation

The interval-sharp experiment contains six finite frames, six validation sizes, and 2,000 draws per frame-size cell. These intervals quantify Monte Carlo uncertainty in the reported pass and MLE-failure proportions for each fixed frame/design. They do not describe uncertainty over a common population of regenerated frames.

The six-frame pooled columns below are descriptive weighted summaries. Since the realized frames have different prevalence and covariate geometry, the pooled estimates are not interpreted as a single common frame-level probability.

## 2. Pooled validation-size results

| n | Validation fraction | Certificate passes / 12,000 | Pass rate | Wilson 95% interval | MLE failures / 12,000 |
|---:|---:|---:|---:|---:|---:|
| 100 | 6.67% | 9 | 0.0750% | 0.0395%–0.1425% | 2,547 |
| 300 | 20.00% | 75 | 0.6250% | 0.4989%–0.7827% | 110 |
| 600 | 40.00% | 146 | 1.2167% | 1.0355%–1.4290% | 1 |
| 1000 | 66.67% | 466 | 3.8833% | 3.5522%–4.2440% | 0 |
| 1200 | 80.00% | 974 | 8.1167% | 7.6414%–8.6188% | 0 |
| 1350 | 90.00% | 1,899 | 15.8250% | 15.1829%–16.4889% | 0 |

The pass proportion increases substantially with validation fraction in this six-frame design. The lower sample sizes also have materially higher MLE failure rates.

For the successful-fit sensitivity denominator, Wilson intervals are the same as the attempt-denominator intervals whenever there are no failures (n≥1000). At n=100, 300, and 600, the precise sensitivity values and intervals are saved in `interval_sharp_mc_precision.json`.

## 3. Between-frame heterogeneity

The frame-specific pass-rate range at each validation size was:

| n | Minimum frame pass rate | Maximum frame pass rate |
|---:|---:|---:|
| 100 | 0.00% | 0.45% |
| 300 | 0.05% | 2.25% |
| 600 | 0.00% | 4.60% |
| 1000 | 0.65% | 14.30% |
| 1200 | 3.05% | 26.50% |
| 1350 | 2.25% | 48.95% |

The reference frame had 48.95% pass rate at n=1350, while the five rare frames ranged from 2.25% to 12.45%. This confirms that pass rates depend strongly on the realized frame. Do not infer a universal sensitivity from the pooled column.

## 4. MLE-failure Monte Carlo precision

There were no observed failures at n≥1000, but the 95% Wilson upper bound is approximately 0.0320% for each pooled 12,000-draw group. Thus “zero observed failures” should not be restated as “the MLE always exists.” At lower sizes, the pooled failure rates and Wilson intervals were:

| n | Failure rate | Wilson 95% interval |
|---:|---:|---:|
| 100 | 21.225% | 20.503%–21.966% |
| 300 | 0.9167% | 0.7612%–1.1036% |
| 600 | 0.00833% | 0.00147%–0.04719% |

Again, these are weighted summaries across six different realized fixed frames.

## 5. Reproducible precision outputs

The completed workflow verified the input raw and summary CSV SHA-256 values against all six manifests and saved:
- `interval_sharp_mc_precision_by_frame.csv` — 36 frame-size rows;
- `interval_sharp_mc_precision_by_n.csv` — six descriptive pooled validation-size rows;
- `interval_sharp_mc_precision.json` — method, Wilson quantiles, input hashes, and interpretive warnings.

The precision workflow completed successfully and committed all three outputs to the Paper 2 branch.

This analysis is strictly Paper 2: finite-population validation sampling, MLE existence, and uncertainty in the interval-sharp sufficient certificate.
