# Paper 2 execution record — archived-table audit

**Date:** 2026-12-05  
**Branch:** `research/paper2-finite-validation-uncertainty-20261205`  
**Workflow:** `Paper 2 archived-table audit`  
**Run ID:** `47484643189`  
**Run URL:** https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47484643189  
**Head commit:** `6d17c5041d11b523600935f3a86de3657672b56f`  
**Runner:** GitHub-hosted Ubuntu 26.04, CPython 3.12.16  
**Status:** SUCCESS

## Command executed

```bash
python scripts/audit_paper2_archived_fpc_table.py
```

## Exact stdout

```text
rows=496
groups=32
max_oracle_identity_abs_error=8.65973959208e-15
output=research/paper2/archived_table_group_audit_2026-12-05.csv
```

## Output artifact

- Artifact: `paper2-archived-table-audit`
- Artifact ID: `15917349536`
- Size: 914 bytes
- SHA-256 (artifact ZIP): `3b3814e39e05ccd2a0a40ce19ef8330fe5aa15aad25ecab71858f6f67176b406`
- Retention expiry: 2027-03-05

## Interpretation

The audit independently checks the arithmetic identity
`or_nofpc / or_fpc = M / (M - n)` for every archived row and recomputes the 32 design/model/setting group summaries using `emp/or_fpc` for T1 and `emp/or_nofpc` for T2.

The maximum absolute discrepancy is approximately (8.66\times10^{-15}), consistent with floating-point rounding.

This run is an **arithmetic audit of an archived aggregate table**. It is not a rerun of the original simulation, does not validate the original data-generating process or oracle estimands, and cannot recover T2 replicate-level Monte Carlo uncertainty.

## Provenance

The workflow checks out the dedicated Paper 2 branch, runs the committed audit script against the archived TSV already present in that branch, and uploads the generated CSV artifact. No default-branch files are modified by the workflow.
