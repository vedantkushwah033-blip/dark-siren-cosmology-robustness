# Paper 2 — information-whitened MLE existence/remainder certificate

This is a derived reparameterization of the deterministic certificate in the Paper 2 mathematical note. It preserves the score direction and the full finite-frame information geometry instead of dividing all terms by the smallest eigenvalue of the original information matrix.

For each realized frame:
- (A_M) is the finite-frame logistic information matrix at the frame MLE.
- (z_i=A_M^{-1/2}x_i).
- (v_S=n^{-1}sum_{i\in S}z_i(R_i-p_i(\hat\beta_F))).
- (D_S=\|n^{-1}\sum_{i\in S}p_i(1-p_i)z_iz_i^\top-I\|_{op}).
- (L_S=(4n)^{-1}\sum_{i\in S}\|z_i\|^3).

The pre-derived sufficient condition is (D_S+4.1L_S\|v_S\|\le1/2). On this event, a finite unique sample MLE exists and its information-norm remainder is bounded by (2D_S\|v_S\|+4L_S\|v_S\|^2). Failure to satisfy the condition is inconclusive.

Frozen run: six frame seeds, M=1500, n=100,300,600,1000,1200,1350, 2,000 draws per cell. Total 72,000 attempts. The output records every draw, fit status, certificate decision, standardized remainder, and bound. An independent auditor reconstructs flags, counts, checksums, and certified remainder inequalities.

This is a candidate sufficient condition derived before the experiment, not a post-hoc threshold. It remains an exploratory test; no theorem novelty or practical performance is assumed.


## Completed result (2026-12-05)

The successful run used 72,000 draws (six frames × six sample sizes × 2,000). The independent audit passed for all 36 groups. The information-whitened sufficient certificate passed 11 draws (0.0153% overall; 0.0157% of successful MLE fits), with zero certified mathematical or numerical failures and no observed remainder-bound violation. The maximum observed certified remainder/bound ratio was 0.1438.

The condition was non-vacuous but had very low empirical sensitivity; it is not a useful practical classifier in these tested designs. See `research/paper2/execution_record_whitened_certificate_2026-12-05.md`.
