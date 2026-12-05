# Paper 2 rare-event second-seed sensitivity batch

This batch extends the rare-event design with a second independently generated finite frame at the same rare-event generating coefficients (-4.5, 0.9), using seed 20261208. The first two scenarios are rerun unchanged for a self-contained audit bundle. For each scenario, 10,000 SRSWOR samples are drawn at n=100, 300, and 600.

Each raw row records nonlinear MLE existence/failure and the all-draw one-step estimate. The audit independently reconstructs covariance summaries, success/failure counts, one-step estimates, and SHA-256 checksums.

The output is exploratory finite-frame evidence, not a reproduction of the missing original simulation.
