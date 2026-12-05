# Paper 2 — sample-Hessian-whitened MLE existence certificate

This experiment tests the sufficient condition derived in Section 15 of the Paper 2 mathematical note. Unlike the prior full-frame information-whitened criterion, this reparameterization uses the validation-sample Hessian evaluated at the finite-frame MLE.

For each SRSWOR draw, the sample Hessian (H_{S,F}=H_S(\hat\beta_F)) is checked for positive definiteness. If positive definite, define:
- (W_i=H_{S,F}^{-1/2}x_i);
- (v_S=H_{S,F}^{-1/2}\bar u_S);
- (L_S=(4n)^{-1}\sum_{i\in S}\|W_i\|^3).

The sufficient event is (4.1L_S\|v_S\|\le1/2). On that event, the ordinary unpenalized sample logistic MLE exists uniquely and its sample-information-norm remainder relative to the sample Newton step is at most (4L_S\|v_S\|^2).

Frozen design: same six finite frames, M=1500, n=100,300,600,1000,1200,1350, 2,000 draws per cell (72,000 total). The sample-Hessian certificate is not the full-frame one-step covariance formula. All raw records, Hessian eigenvalues/condition numbers, scores, Lipschitz terms, certificate flags, nonlinear remainders, and audit results are preserved.

The certificate is sufficient, not necessary. Failed certification does not imply MLE non-existence. Numerical solver failure is recorded separately from mathematical separation.


## Completed result (2026-12-05)

The workflow completed 72,000 attempts and the independent audit passed across all 36 groups. The certificate passed 12 draws (0.0167% of attempts; 0.0171% of successful MLE fits). There were zero certified mathematical failures, zero certified numerical failures, and no observed remainder-bound violations. The largest certified observed-remainder/bound ratio was 0.005251.

The condition is non-vacuous but extremely low-sensitivity and should not be presented as a practical fit-existence classifier. See `research/paper2/execution_record_sample_hessian_certificate_2026-12-05.md`.
