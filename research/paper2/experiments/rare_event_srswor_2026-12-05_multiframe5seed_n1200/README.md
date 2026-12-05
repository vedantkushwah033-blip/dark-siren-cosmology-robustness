# Paper 2 — 80% validation fraction (n=1200)

This batch extends the prior validation fractions to n/M=0.8 (M=1500), with design correction multiplier 1-n/M=0.2.

- Six finite frames: one moderate-event reference plus five independently generated rare-event frames.
- 10,000 independent SRSWOR draws per frame.
- 60,000 attempted nonlinear logistic-MLE fits total.
- Every draw records fit status and one-step estimate; the one-step estimator is defined even when the nonlinear MLE does not exist.
- Independent audit reconstructs nonlinear-MLE covariance, all-draw one-step covariance, mean errors, fit counts/statuses, and checksums.

All outputs are stored separately from the n=1000 and n=100/300/600 batches. This is a new exploratory finite-frame experiment, not reproduction of the unavailable original project simulation.
