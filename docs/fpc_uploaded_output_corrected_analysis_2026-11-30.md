# Corrected analysis of the uploaded FPC numerical output
**Source:** conversation file `Pasted text.txt`, read in full on 30 November 2026.  
**Raw file:** 497 lines; 496 data rows; 32 setting groups.  
**Analysis status:** arithmetic recalculation from the available table only. The generating script and full replicate-level data are still unavailable.

## 1. Critical correction to the previous audit

The earlier audit note misinterpreted the `or_fpc` column. The values in `or_fpc` are on the same variance scale as `emp`; they are **not themselves inflation ratios**. Similarly, `or_nofpc` is the corresponding no-FPC oracle variance. This is directly supported by the table's numerical structure: across rows, `or_nofpc / or_fpc` equals (M/(M-n)) up to displayed precision.

Thus:
- T1 fixed-frame comparison: compare `emp` with `or_fpc`.
- T2 regenerated-frame comparison: compare `emp` with `or_nofpc`, not `or_fpc`, because the regenerated-frame superpopulation target does not use an additional finite-frame correction.
- Relative excess is (100\{\text{empirical variance}/\text{design-matched oracle variance}-1\}\).

This corrects the prior note's incorrect interpretation of the `or_fpc` field. The previous note is replaced by this corrected interpretation.

## 2. Aggregation

For each group ((test,M,n,z_c,model)), the table below reports the ratio of the arithmetic mean empirical variance to the arithmetic mean design-matched oracle variance. For T1, the 30 rows are 30 frame-level units. The SD column is the sample SD of the 30 frame-specific empirical/oracle ratios. It describes between-frame dispersion in these stored results; it is not a complete Monte Carlo confidence interval. For T2, each group is one aggregate row with `n_ok=3000`; no across-frame SD can be calculated from this file.

## 3. Corrected results

| Test | M | n | zc | Model | Units | Empirical/oracle | Relative excess | Ratio SD across frames | FPC sandwich coverage |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| T1 | 1500 | 500 | 0.07 | quad | 30 | 1.064 | 6.4% | 0.082 | 94.9% |
| T2 | 1500 | 500 | 0.07 | quad | 1 | 1.065 | 6.5% | — | 88.9% |
| T1 | 1500 | 500 | 0.07 | linear | 30 | 1.054 | 5.4% | 0.088 | 95.1% |
| T2 | 1500 | 500 | 0.07 | linear | 1 | 1.108 | 10.8% | — | 87.8% |
| T1 | 1500 | 500 | 0.10 | quad | 30 | 1.032 | 3.2% | 0.099 | 94.4% |
| T2 | 1500 | 500 | 0.10 | quad | 1 | 0.997 | -0.3% | — | 90.1% |
| T1 | 1500 | 500 | 0.10 | linear | 30 | 1.070 | 7.0% | 0.092 | 94.5% |
| T2 | 1500 | 500 | 0.10 | linear | 1 | 0.992 | -0.8% | — | 89.6% |
| T1 | 4000 | 100 | 0.07 | quad | 30 | 1.553 | 55.3% | 0.259 | 94.7% |
| T2 | 4000 | 100 | 0.07 | quad | 1 | 1.544 | 54.4% | — | 94.0% |
| T1 | 4000 | 100 | 0.07 | linear | 30 | 1.409 | 40.9% | 0.197 | 94.2% |
| T2 | 4000 | 100 | 0.07 | linear | 1 | 1.490 | 49.0% | — | 94.3% |
| T1 | 4000 | 100 | 0.10 | quad | 30 | 1.170 | 17.0% | 0.091 | 94.7% |
| T2 | 4000 | 100 | 0.10 | quad | 1 | 1.168 | 16.8% | — | 94.4% |
| T1 | 4000 | 100 | 0.10 | linear | 30 | 1.157 | 15.7% | 0.138 | 94.4% |
| T2 | 4000 | 100 | 0.10 | linear | 1 | 1.168 | 16.8% | — | 94.2% |
| T1 | 4000 | 300 | 0.07 | quad | 30 | 1.121 | 12.1% | 0.098 | 95.0% |
| T2 | 4000 | 300 | 0.07 | quad | 1 | 1.122 | 12.2% | — | 94.3% |
| T1 | 4000 | 300 | 0.07 | linear | 30 | 1.113 | 11.3% | 0.116 | 94.6% |
| T2 | 4000 | 300 | 0.07 | linear | 1 | 1.158 | 15.8% | — | 93.7% |
| T1 | 4000 | 300 | 0.10 | quad | 30 | 1.030 | 3.0% | 0.086 | 95.1% |
| T2 | 4000 | 300 | 0.10 | quad | 1 | 1.052 | 5.2% | — | 94.7% |
| T1 | 4000 | 300 | 0.10 | linear | 30 | 1.039 | 3.9% | 0.081 | 95.1% |
| T2 | 4000 | 300 | 0.10 | linear | 1 | 1.006 | 0.6% | — | 94.5% |
| T1 | 4000 | 500 | 0.07 | quad | 30 | 1.070 | 7.0% | 0.086 | 95.1% |
| T2 | 4000 | 500 | 0.07 | quad | 1 | 1.096 | 9.6% | — | 92.6% |
| T1 | 4000 | 500 | 0.07 | linear | 30 | 1.043 | 4.3% | 0.110 | 95.2% |
| T2 | 4000 | 500 | 0.07 | linear | 1 | 1.100 | 10.0% | — | 92.9% |
| T1 | 4000 | 500 | 0.10 | quad | 30 | 1.016 | 1.6% | 0.096 | 95.2% |
| T2 | 4000 | 500 | 0.10 | quad | 1 | 1.056 | 5.6% | — | 92.8% |
| T1 | 4000 | 500 | 0.10 | linear | 30 | 1.044 | 4.4% | 0.088 | 94.7% |
| T2 | 4000 | 500 | 0.10 | linear | 1 | 1.029 | 2.9% | — | 93.4% |

## 4. What the corrected table supports

For T1 (fixed frame):
- At (n=500), relative excess ranges from approximately 1.6% to 7.0% in these settings.
- At (n=300), it ranges from approximately 3.0% to 12.1%.
- At (n=100), it ranges from approximately 15.7% to 55.3%; the largest value occurs for (z_c=0.07), quadratic model.

For T2 (regenerated frame), comparing against `or_nofpc`:
- At (n=500), relative excess ranges from approximately 2.9% to 10.0%.
- At (n=300), it ranges from approximately 0.6% to 15.8%.
- At (n=100), it ranges from approximately 16.8% to 54.4%.

These are descriptive ranges over the displayed settings, not universal bounds. They broadly support the previously reported pattern that residual excess is smaller at larger (n) and can be substantial at (n=100), but this table's settings are limited to the values shown here.

## 5. Important limitations

1. The data-generating script and definitions of `emp`, `or_fpc`, `or_nofpc`, `mean_sand`, and `mean_sand_fpc` are not included. The oracle labels and variance-scale interpretation are inferred from column names and the exact finite-population scaling relation; the producing code must confirm this before publication.
2. T1 has 30 frame-level rows per group, each with `n_ok=300`; some linear-model frames have 298 or 299. The table does not expose the full failed-fit records.
3. T2 has one row per group and `n_ok=3000`; raw replication-level values are absent, so its Monte Carlo uncertainty cannot be reconstructed.
4. The reported coverage columns are averages of stored frame-level coverage proportions for T1 and single aggregate coverage proportions for T2. Do not treat these as independent Bernoulli observations or calculate a naive binomial CI from the aggregated proportions.
5. The `mean_sand` and `mean_sand_fpc` columns are retained in the CSV but not interpreted in this note until their exact definitions are confirmed.
6. This file may be an earlier or intermediate run. It cannot be equated automatically with the later claimed 64-setting independent implementation or new oracle check.

## 6. Publication gate

Before putting these values in the manuscript:
- obtain the producing script and configuration;
- confirm variance component/parameter and estimator definitions;
- confirm oracle construction and whether `or_nofpc/or_fpc=M/(M-n)` is intentional;
- recover replicate-level T2 output and Monte Carlo uncertainty;
- report fit failures and frame exclusions;
- rerun from frozen code and preserve hashes/seeds;
- cross-check against the separate 64-setting independent implementation.

Until these checks are done, this is a corrected descriptive analysis of the uploaded table, not a fully reproducible final oracle validation.
