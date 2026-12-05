# Paper 2 — finite-frame MLE existence and remainder certificate experiment

This experiment evaluates a sufficient sample-specific deterministic certificate derived in the Paper 2 mathematical note. For every SRSWOR draw it stores the validation score norm, Hessian deviation at the frame target, sample-specific Hessian-Lipschitz constant, certificate decision, nonlinear MLE status, observed remainder (when MLE exists), and the certified bound.

Frozen design: six existing finite-frame scenarios, M=1500, n=100/300/600/1000, default 2,000 validation draws per design group (48,000 draws total). The runner uses identical scenario seeds and generator specifications as the previously archived five-frame study but writes to a separate output directory.

The certificate is sufficient, not necessary. A failed certificate does not imply that the sample MLE fails to exist. Certified mathematical non-existence or a certified remainder-bound violation blocks the audit. Numerical convergence failures are classified separately from complete separation and all-zero/all-one samples.

This is a newly specified diagnostic and not a reproduction of the original missing simulation.
