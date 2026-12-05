# Paper 2 — sample-Hessian certificate high-replicate precision run

This is a 5x replicate-count extension of the independent second-frame-set experiment. It preserves the same six frame seeds and six validation sizes but increases validation draws from 2,000 to **10,000 per design cell**.

- Six frames × six sample sizes × 10,000 = **360,000 attempted fits**.
- Each raw row retains sample-membership SHA-256, sample Hessian matrix entries/eigenvalue/condition number, score mean, sample-Hessian-whitened score vector, Lipschitz bound, certificate flag, nonlinear fit status, and observed remainder/bound.
- The independent auditor reconstructs the Hessian eigensystem, whitened score, certificate condition, nonlinear remainder, fit statuses, and hashes.

This is a separate output directory; the 2,000-replicate companion archive is left unchanged. The purpose is to estimate the very low certificate pass rate with more precision, not to tune the theorem constant.
