# Audit note: previously uploaded FPC output versus later oracle-check report
**Date:** 30 November 2026  
**Source inspected:** conversation upload `Pasted text.txt`, 497 lines (header + 496 data rows), read through Files.  
**Purpose:** preserve a potential provenance/definition discrepancy; not to reinterpret the data without its generating code.

## 1. Observed file structure

The file has these columns:
`test, M, n, zc, kind, unit, n_ok, emp, or_fpc, or_nofpc, mean_sand, mean_sand_fpc, cov95_sand, cov95_sand_fpc`.

There are 496 data rows and 32 groups by `test, M, n, zc, kind`. T1 groups generally have 30 frame-level rows (units 0–29); T2 groups have one row with `n_ok=3000`.

## 2. Literal averages of the `or_fpc` column

The following are simple arithmetic means of the stored `or_fpc` column, not validated variance ratios and not pooled estimates. They are shown only to help locate discrepancies.

| test | M | n | zc | model | rows | mean `or_fpc` |
|---|---:|---:|---:|---|---:|---:|
| T1 | 4000 | 100 | 0.07 | quadratic | 30 | 3.1439 |
| T1 | 4000 | 100 | 0.07 | linear | 30 | 4.6918 |
| T1 | 4000 | 100 | 0.10 | quadratic | 30 | 0.9162 |
| T1 | 4000 | 100 | 0.10 | linear | 30 | 2.2450 |
| T1 | 4000 | 300 | 0.07 | quadratic | 30 | 1.0046 |
| T1 | 4000 | 300 | 0.07 | linear | 30 | 1.5148 |
| T1 | 4000 | 300 | 0.10 | quadratic | 30 | 0.2943 |
| T1 | 4000 | 300 | 0.10 | linear | 30 | 0.7037 |
| T1 | 4000 | 500 | 0.07 | quadratic | 30 | 0.5724 |
| T1 | 4000 | 500 | 0.07 | linear | 30 | 0.8503 |
| T1 | 4000 | 500 | 0.10 | quadratic | 30 | 0.1670 |
| T1 | 4000 | 500 | 0.10 | linear | 30 | 0.3929 |
| T1 | 1500 | 500 | 0.07 | quadratic | 30 | 0.4270 |
| T1 | 1500 | 500 | 0.07 | linear | 30 | 0.6496 |
| T1 | 1500 | 500 | 0.10 | quadratic | 30 | 0.1274 |
| T1 | 1500 | 500 | 0.10 | linear | 30 | 0.3106 |

## 3. Important interpretation warning

A later project-status message reports a *new* oracle check in which the fixed-frame multiplier (1-n/M) is supported, with residual inflation said to be about 1–13% for (n\ge300) and up to 56% at (n=100) in rare-event settings.

The `Pasted text.txt` file cannot be assumed to be that new oracle output. Its column names do not define the estimand or denominator, and its literal `or_fpc` values vary widely across settings. Without the producing script and precise definitions, we cannot decide whether these numbers are:
- a different variance ratio;
- a scale/parameter-specific variance quantity rather than an inflation factor;
- based on a different version of the design or code;
- or genuinely inconsistent with the later report.

**Do not cite the table above as the new oracle-check result. Do not merge it with the later 1–56% statement.**

## 4. Required reconciliation

1. Obtain the exact script that generated `Pasted text.txt`.
2. Define every output column mathematically, especially `emp`, `or_fpc`, `or_nofpc`, `mean_sand`, and `mean_sand_fpc`.
3. Identify the parameter component represented by each variance.
4. Confirm whether T1 rows are frame-specific and whether the displayed means are equal-frame averages or pooled estimates.
5. Confirm whether T2 uses a distinct superpopulation oracle and why its `or_fpc` field is populated.
6. Compare the file's commit/config/seed provenance with the later 64-setting independent implementation and new oracle check.
7. Recalculate both datasets from raw replicates using one frozen analysis script and publish a crosswalk table.
8. Only after reconciliation, decide which results belong in the paper.

## 5. Consequence for manuscript readiness

The oracle-check table remains **blocked** until this discrepancy is resolved. The later reported 1–13% / up-to-56% residual-inflation figures remain user-reported, not independently verified. The older output is preserved as a separate evidence object and must not be silently discarded or silently substituted.
