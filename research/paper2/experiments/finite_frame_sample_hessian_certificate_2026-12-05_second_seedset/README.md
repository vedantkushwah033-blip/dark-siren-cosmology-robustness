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


## Completed result (2026-12-05)

The independent second frame set ran 72,000 attempts across 36 groups. Its auditor passed. The sample-Hessian certificate passed 21 draws (0.0292% overall; 0.0301% of successful fits), with no certified non-existent MLE, no certified numerical failure, and no observed remainder-bound violation. The maximum certified observed-remainder/bound ratio was 0.006015.

The raw ledger stores sample membership SHA-256 fingerprints, sample Hessian entries/eigenvalues/condition number, score means, the whitened score vector, fit status, certificate decision, and nonlinear remainder. See the execution report `research/paper2/execution_record_sample_hessian_certificate_second_seedset_2026-12-05.md`.
