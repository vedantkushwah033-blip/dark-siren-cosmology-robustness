# Independent re-audit of archived FPC table — 6 December 2026

## Scope and provenance

This is a fresh computational re-audit of the already archived aggregate table, not a simulation rerun and not a recovery of missing replicate-level data.

- Source branch: `research/fpc-research-checkpoint-20261130`
- Raw input: `data/fpc_uploaded_output_2026-11-30.tsv`
- Raw input blob SHA: `865ab32bc6eb129dcc013798a035642be2ed1d9a`
- Existing corrected summary: `data/fpc_uploaded_output_corrected_summary_2026-11-30.csv`
- Existing summary blob SHA: `c374fb33af307bae82d1503883b4ccd32bdb6703`
- Recalculation: independent parser and group-summary implementation executed in this session against the fetched raw TSV.
- The 496 rows are aggregate frame/replicate summaries; they do not permit reconstruction of replicate-level Monte Carlo standard errors or failed-fit records beyond the counts encoded in the rows.

## Checks performed

| Check | Result |
|---|---:|
| Raw data rows | 496 |
| Setting groups | 32 |
| Existing summary rows | 32 |
| T1 groups / T2 groups | 16 / 16 |
| Maximum absolute FPC identity error, `or_fpc - or_nofpc*(1-n/M)` | 2.575717e-14 |
| Maximum absolute difference from existing corrected summary | 0.000000e+0 |
| Summary mismatches at tolerance 1e-10 | 0 |
| Rows below nominal successful-fit count | 5 |

The FPC-column identity holds to floating-point precision. The independently recomputed 32-row summary agrees with the archived corrected summary exactly at the displayed numeric precision (maximum difference 0.000000e+0).

## Failure-count reconciliation

Using the row-level nominal thresholds encoded by the table structure (T1: 300; T2: 3,000), this re-audit finds **5 rows** with fewer successful fits:

- T1, M=4000, n=100, zc=0.07, model=linear, unit=3: n_ok=299
- T1, M=4000, n=100, zc=0.07, model=linear, unit=17: n_ok=299
- T1, M=4000, n=100, zc=0.07, model=linear, unit=19: n_ok=299
- T1, M=4000, n=100, zc=0.07, model=linear, unit=29: n_ok=298
- T2, M=4000, n=100, zc=0.07, model=linear, unit=0: n_ok=2998

This differs from the earlier continuation note's statement of seven implied unsuccessful-fit records (five T1 and two T2). The accessible 496-row TSV yields 4 T1 and 1 T2 records below those thresholds. This discrepancy must be reconciled against the original generator, attempt ledger, and any other version of the table before adopting either count in a manuscript. This audit does not infer what happened to omitted attempts.

## Descriptive results

- T1 uses the FPC-adjusted oracle column for the group comparison; T2 uses the no-FPC oracle column, matching the archived summarizer's stated design.
- Across T1 groups, empirical/oracle ratios range from 1.0163 to 1.5529.
- Across T2 groups, empirical/oracle ratios range from 0.9919 to 1.5437.
- The largest T2 ratio occurs in the M=4000, n=100, zc=0.07, quadratic setting (1.5437). This is a descriptive aggregate-table comparison, not a significance test.

The complete recomputed group table is saved alongside this report as `fpc_uploaded_output_independent_reaudit_2026-12-06.csv`.

## Limitations and interpretation

1. This verifies arithmetic and internal consistency of the archived aggregate table; it does not validate the data-generating process, code independence, sampling implementation, or scientific estimand.
2. The original generator, frozen configuration, seeds, full attempt ledger, and T2 replicate-level data remain unavailable on the inspected branch.
3. No new Monte Carlo simulation was launched. No claim of confirmatory replication, byte-identical rerun, or historical Experiment A recovery is made.
4. The prior-art finding recorded in the 3 December continuation note remains relevant: the broad unconditional-estimating-equation/no-FPC distinction is not a novelty claim.
5. The five-versus-seven failed-fit discrepancy is a provenance issue requiring source-level reconciliation.

## Reproduction

The source TSV and original summary remain unchanged on the source branch. The CSV beside this report contains the independently recalculated group summaries. The computation uses only the columns in the archived TSV and ordinary arithmetic; it cannot recreate missing replicate-level data.
