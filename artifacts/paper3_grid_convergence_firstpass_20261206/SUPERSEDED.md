# Superseded first-pass grid-convergence study

This directory is the **first pass** of the Task 2 posterior-grid convergence
study, generated on 2026-12-06 from the old fixed-support design.

- It held the H0 support fixed at `[55, 85]` and tested only resolution inside
  that box (ladder `C0`–`C4`).
- Its summary status is `FAIL`: the coarse-to-fine median shift and TVD
  thresholds were not met. That failure is itself the finding — the fixed
  `[55, 85]` support truncates the posterior.
- It is retained as historical evidence and is **superseded numerically** by
  `artifacts/paper3_grid_convergence_extended_20261206/`, which varies the
  support and uses nested H0 grids over `[10, 120]`.
- See `docs/paper3_grid_convergence_extended_20261206.md` for the readout.

The file checksums in `paper3_grid_convergence_manifest.json` describe the
original generation and are not updated by this note.
