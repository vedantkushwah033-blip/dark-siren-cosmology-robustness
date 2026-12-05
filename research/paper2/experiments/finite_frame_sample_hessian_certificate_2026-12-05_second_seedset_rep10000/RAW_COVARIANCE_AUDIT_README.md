# Paper 2 — raw-ledger covariance audit

This companion audit independently reconstructs key covariance summaries directly from the 360,000 committed replicate records in the second-seedset 10,000-draw precision run.

For all 36 design groups it independently computes:
- all-draw one-step covariance and coefficient mean error;
- successful-fit nonlinear MLE covariance and mean error;
- paired nonlinear-MLE / one-step covariance ratio using exactly the same successful draws;
- one-step successful-subset / all-draw covariance ratio;
- status counts.

It compares the reconstructed moments against the separately written design summary, and checks every source CSV against its SHA-256 manifest. It does not treat success-only MLE covariance as unconditional variance.
