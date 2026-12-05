# Paper 2 — sample-Hessian certificate, independent second frame set

This companion experiment reruns the sample-Hessian-whitened deterministic certificate on six independently generated frames:
- one new moderate-prevalence frame (seed 20261217);
- five new rare-event frames (seeds 20261212–20261216).

Design: M=1500; n=100,300,600,1000,1200,1350; 2,000 SRSWOR draws per cell; 72,000 attempted fits.

Each raw replicate stores:
- a SHA-256 fingerprint of the selected finite-frame unit IDs;
- sample Hessian entries and eigenvalue/condition number;
- unwhitened score mean and sample-Hessian-whitened score vector/norm;
- Lipschitz constant and certificate flag;
- nonlinear MLE estimates, fit status and sample-information-norm remainder;
- certificate bound and validation event count.

The auditor independently reconstructs the sample-Hessian eigenvalues, matrix inverse square root, whitened score vector, certificate decision, remainder and bound, then checks fit status totals and manifest hashes. This companion dataset is separate from the first six-frame set.
