# Corrected interpretation of the prior FPC output
**Date:** 30 November 2026  
**Source inspected:** conversation upload `Pasted text.txt`, 497 lines (header + 496 data rows), read in full using Files.  
**This file supersedes the earlier, incorrect interpretation of the `or_fpc` field.**

## 1. Correct column interpretation

The file columns are:
`test, M, n, zc, kind, unit, n_ok, emp, or_fpc, or_nofpc, mean_sand, mean_sand_fpc, cov95_sand, cov95_sand_fpc`.

The values in `emp`, `or_fpc`, and `or_nofpc` are on a variance scale. `or_fpc` is the FPC oracle variance and `or_nofpc` is the no-FPC oracle variance. Their ratio satisfies
[
\frac{or\_nofpc}{or\_fpc}\approx\frac{M}{M-n},
]
as expected from the finite-population multiplier. Therefore `or_fpc` itself is **not** a variance-inflation ratio. The correct empirical/oracle comparison is:
- T1 fixed frame: `emp / or_fpc`.
- T2 regenerated frame: `emp / or_nofpc`.

The earlier note incorrectly called averages of `or_fpc` "oracle ratios". Do not use those old interpretations.

## 2. Corrected design-matched excess ranges

Using the ratio of group-mean empirical variance to group-mean design-matched oracle variance:

| Design | n | Relative excess range over listed model and zc settings |
|---|---:|---:|
| T1 fixed frame | 100 | 15.7%–55.3% |
| T1 fixed frame | 300 | 3.0%–12.1% |
| T1 fixed frame | 500 | 1.6%–7.0% |
| T2 regenerated frame | 100 | 16.8%–54.4% |
| T2 regenerated frame | 300 | 0.6%–15.8% |
| T2 regenerated frame | 500 | 2.9%–10.0% |

These descriptive ranges are consistent with the broad earlier report of residual inflation diminishing at larger validation sample sizes and reaching roughly 56% for (n=100). They are not universal bounds.

## 3. Aggregation and uncertainty caveats

- T1 contains 30 frame-level rows per setting, generally with `n_ok=300` per frame. The frame-level SD of the empirical/oracle ratio is useful descriptive information but is not the full Monte Carlo uncertainty decomposition.
- T2 contains one aggregate row per setting with `n_ok=3000`. Replicate-level values are absent, so Monte Carlo uncertainty cannot be reconstructed.
- Coverage values are stored aggregates. Do not treat them as raw independent Bernoulli trials or calculate naive binomial intervals from them.
- The definitions of `mean_sand` and `mean_sand_fpc` are not confirmed by the output file alone.
- The source script, configuration, seed provenance, failed-fit logs, and relationship to the separately reported 64-setting implementation remain missing.

## 4. Required publication checks

Before citing these results:
1. Obtain the generating script and exact definitions of all output columns.
2. Confirm that the oracle values refer to the same parameter component and estimator as `emp`.
3. Confirm the intended T1/T2 design-matched oracle.
4. Recover T2 replicate-level output and Monte Carlo uncertainty.
5. Reconcile the file with the later independent implementation.
6. Document attempted, successful, and failed fits.
7. Rerun the results from frozen source code and preserve seeds/configuration.

The analysis in this note is a corrected arithmetic summary of the uploaded table, not a complete independent reproduction of the simulation.
