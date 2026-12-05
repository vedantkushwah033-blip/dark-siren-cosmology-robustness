# Paper 2 — third independent sample-Hessian certificate frame set (10000 draws/cell)

This precision replication uses six newly generated finite frames, with seeds independent of the first two frame sets:
- five rare-event frames, generator coefficients (-4.5, 0.9), seeds 20261218–20261222;
- one moderate reference frame, generator coefficients (-3.0, 0.9), seed 20261223.

Frozen design:
- M=1500;
- n=100, 300, 600, 1000, 1200, 1350;
- 10,000 independent SRSWOR draws per frame and sample size;
- 36 design cells and 360,000 raw attempted-fit records.

The raw ledger stores sample-membership SHA-256 fingerprints, sample-Hessian entries/eigenvalues/condition number, score means and whitened score vector, the sufficient-certificate decision, nonlinear-MLE status, and observed standardized remainder. A separate audit independently reconstructs the Hessian eigensystem, score, pass/fail flags, bound, status totals and checksums.

The 4.1 condition constant is frozen from the previously derived proposition; it is not tuned to this third set. These newly generated frames provide a genuine between-frame replication, not another run on the same realized finite frames.
