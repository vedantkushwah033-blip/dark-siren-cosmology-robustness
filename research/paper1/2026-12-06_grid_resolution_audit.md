# Paper 1 — H0 grid-resolution audit and full-output archival

**Date:** 2026-12-06  
**Branch:** `research/paper1-independent-artifact-audit-20261205`  
**Workflow run:** `47644280047`  
**Job:** `146065495857` (`reconcile`, success)  
**Head commit:** `cc3b85735e7732f7290efa46b781e7f5f5fca880`

## Design

Using the same 10 fixed parent populations, the same 2,000 event realizations, and identical random streams, I evaluated the full-parent oracle posterior on two H0 grids:

- Coarse: 281 points on [20, 300], spacing 1.0 km s⁻¹ Mpc⁻¹.
- Fine: 561 points on [20, 300], spacing 0.5 km s⁻¹ Mpc⁻¹.

The audit is paired at the event level. It changes only numerical grid resolution; it does not alter the event generator, parent populations, host weights, selection normalization, prior, or data.

## Results

| Metric | Result |
|---|---:|
| Replicates | 2,000 |
| Parent populations | 10 |
| Replicates per parent | 200 |
| Mean absolute posterior-median shift | 0.001311 km s⁻¹ Mpc⁻¹ |
| Median absolute posterior-median shift | 0.000817 km s⁻¹ Mpc⁻¹ |
| 95th percentile absolute median shift | 0.004231 km s⁻¹ Mpc⁻¹ |
| Maximum absolute median shift | 0.013924 km s⁻¹ Mpc⁻¹ |
| Maximum absolute q16 shift | 0.030784 km s⁻¹ Mpc⁻¹ |
| Maximum absolute q84 shift | 0.028840 km s⁻¹ Mpc⁻¹ |
| 68% coverage, coarse / fine | 0.642 / 0.642 |
| 90% coverage, coarse / fine | 0.8765 / 0.8765 |
| 95% coverage, coarse / fine | 0.9295 / 0.9295 |
| Replicates whose 68% coverage status changed | 0 |

The 281-point grid and 561-point grid produce exactly the same coverage classifications at all three interval levels for all 2,000 event realizations. Posterior quantile shifts are very small relative to the observed bias and interval widths.

## Interpretation

**The H0 grid resolution is not a material explanation for the observed 0.642 68%-coverage result in this experiment.** The maximum posterior-median shift is 0.014 km s⁻¹ Mpc⁻¹, compared with a mean posterior-median bias of approximately +6.754 km s⁻¹ Mpc⁻¹. No replicate changes 68%, 90%, or 95% coverage classification when the grid is doubled.

This removes one numerical approximation as a plausible driver of the baseline undercoverage. It does not identify the remaining cause. The next Paper 1 investigation should focus on the selected-event likelihood and generative conditioning, prior/host-weight sensitivity, and parent-frame variation. This is a fixed-truth repeated-sampling audit, not SBC.

## GitHub artifact and integrity verification

GitHub artifact:
- ID: `15985661269`
- Name: `paper1-parent-oracle-reconciliation-2026-12-05`
- Size: 343,007 bytes
- GitHub SHA-256: `6324a4056a82d9c8b00097161ab7540a31ac7128cc5aab8be4f25f5f434b8927`
- Expiry: 2027-03-06

I downloaded the artifact and inspected all eight files. Both output manifests were checked independently; all six data/summary files matched their SHA-256 entries. The archive includes:
- 2,000-row parent-oracle replicate CSV.
- 10-row parent-oracle summary CSV.
- Parent-oracle aggregate JSON and manifest.
- 2,000-row paired grid-resolution CSV.
- 10-row grid-resolution parent summary.
- Grid-resolution aggregate JSON and manifest.

Grid-resolution output hashes:
- `grid_resolution_replicates.csv`: `ec5c0abdd1db318f9fddc18f0533d45693c3572dafd44b49508e6781a8769963`
- `grid_resolution_parent_summary.csv`: `b13bc2da43ea2821c214eb6bc9c37c1ece2f7ebbe7f0f2e1aebb94bccd8328f5`
- `grid_resolution_summary.json`: `ebafe2e238fad8f0ff9f08a2efbb3a4a815948a7a0b57de9973a2201c8f53ffa`

The full replicate-level files are preserved in the GitHub Actions artifact for 90 days. Aggregate grid-resolution results and the parent summary are committed in this branch. This artifact is not a permanent archive; preserve it again before expiry if needed.

## Reproducibility status

- Script: `scripts/audit_paper1_grid_resolution_2000.py`
- Workflow: `.github/workflows/paper1-parent-oracle-reconciliation.yml`
- Full output artifact: verified after download.
- No changes to `main`.
