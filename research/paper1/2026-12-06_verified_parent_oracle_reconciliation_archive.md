# Paper 1 — Verified archival of the 2,000-replicate parent-oracle reconciliation

**Verification date:** 2026-12-06  
**Scope:** Paper 1 only.  
**Branch:** `research/paper1-independent-artifact-audit-20261205`

## GitHub Actions execution

The streamlined reconciliation workflow completed successfully:

- Workflow run: `47500116469`
- Job: `reconcile`
- Job ID: `145612414403`
- Job conclusion: `success`
- Head commit: `6ac5547be370af07626640781d30a49987530272`
- Artifact ID: `15924875130`
- Artifact name: `paper1-parent-oracle-reconciliation-2026-12-05`
- Artifact size: 170,447 bytes
- GitHub artifact SHA-256: `01a87350a31b3c6a1242cc4efb9fb899d36f2ab5618d82c9057459b3bdccacf9`
- GitHub expiry: 2027-03-05

The workflow downloaded the original source campaign artifact, executed the committed reconciliation script, and uploaded all reconciliation outputs. A prior workflow attempt (run `47499997012`) also completed successfully and uploaded a duplicate output artifact; the streamlined run above is the canonical artifact for this record.

## Independent post-upload verification

I downloaded artifact `15924875130` from GitHub and inspected the ZIP archive. It contains exactly:

- `fixed_parent_reconciliation/replicates.csv` — 2,000 replicate-level records (441,412 bytes).
- `fixed_parent_reconciliation/parent_summary.csv` — 10 parent-level records (676 bytes).
- `fixed_parent_reconciliation/summary.json` — aggregate results (743 bytes).
- `fixed_parent_reconciliation/manifest.json` — output SHA-256 manifest (268 bytes).

Independent checks after download:

- Replicate rows: **2,000**.
- Distinct parent populations: **10**.
- Replicates per parent: **200 each**.
- Parent summary rows: **10**.
- Recomputed mean posterior-median bias: **+6.7537800422 km s⁻¹ Mpc⁻¹**, matching the archived summary.
- Archived summary status: `COMPLETED`.
- All three data-file SHA-256 values match the output manifest.

| File | SHA-256 |
|---|---|
| `parent_summary.csv` | `ca7729e988a04af864b7c30b09f5664631055a9c7aa9ee5d59f4b8f9c7d3fe19` |
| `replicates.csv` | `5bb38576769f59caeb8c273599e8a1a10f6ce4ab5e61da58da0f1f4340f9841e` |
| `summary.json` | `77384fc7e61eee32f1ca820cfbe6eeecbd72d7ff9cbee101cc2ef464ae76ca89` |

## Scientific result retained

The archived run reports:

- Mean median bias: **+6.753780** km s⁻¹ Mpc⁻¹.
- Median-bias SD: **18.879796** km s⁻¹ Mpc⁻¹.
- Median-bias MCSE: **0.422165** km s⁻¹ Mpc⁻¹.
- RMSE: **20.046995** km s⁻¹ Mpc⁻¹.
- 68% coverage: **0.642**; Wilson 95% interval **[0.620735, 0.662720]**.
- Parent-cluster SE for 68% coverage: **0.007572**.
- 90% coverage: **0.8765**.
- 95% coverage: **0.9295**.
- Mean 68% interval width: **23.854697** km s⁻¹ Mpc⁻¹.

This is a fixed-parent repeated-sampling diagnostic, **not simulation-based calibration (SBC)**. It is a synthetic low-redshift Euclidean benchmark, not an analysis of LVK/GWTC or observational data. The result does not establish a universal calibration rate or an estimator-superiority claim.

## Archival status and limitation

The full 2,000-row replicate-level dataset is now verified in a GitHub Actions artifact, rather than only existing in the local analysis environment. The artifact is retained by GitHub until 2027-03-05 according to the API metadata. It is not a permanent repository-file archive; preserve or re-upload it before expiry if long-term retention is required.

The committed source script and workflow remain on the Paper 1 branch. No changes were made to `main`.

## Evidence status

| Item | Status |
|---|---|
| Workflow job success | REMOTE-VERIFIED |
| GitHub artifact exists and is not expired | REMOTE-VERIFIED |
| ZIP contents inspected after download | VERIFIED |
| 2,000 replicate rows / 10 parents / 200 per parent | VERIFIED |
| Output checksums match manifest | VERIFIED |
| Mean bias recomputed from replicate CSV | VERIFIED |
| Scientific explanation for remaining 0.642 vs 0.672 difference | UNRESOLVED |
