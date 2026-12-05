# Paper 2 — 90% validation fraction (n=1350)

This batch extends the finite-frame SRSWOR validation-fraction grid to n/M=0.9 for M=1500. The exact finite-population multiplier is 0.1.

- Six finite frames: one moderate-prevalence reference and five rare-prevalence frames.
- 10,000 repeated validation draws per frame.
- 60,000 attempted nonlinear logistic-MLE fits.
- Each raw record includes the all-draw one-step estimate and explicit nonlinear MLE status.
- Independent audit checks covariance reconstruction, mean errors, fit status counts and hashes.

All results are saved separately in the n1350 folder, with no overwrite of prior runs. This is a new exploratory finite-frame experiment, not a reproduction of the unavailable original simulation.
