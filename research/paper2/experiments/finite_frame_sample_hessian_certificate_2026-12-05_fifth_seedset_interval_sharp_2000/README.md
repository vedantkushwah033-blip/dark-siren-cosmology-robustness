# Paper 2 — interval-sharp sample-Hessian certificate (new independent frame set)

This exploratory 72,000-draw run evaluates the interval-restricted Hessian Lipschitz bound derived in Section 20 of the Paper 2 mathematical note.

For each SRSWOR draw:
- (r=4.1\|v_S\|);
- (eta_i=x_i^T\hat\beta_F), (W_i=H_{S,F}^{-1/2}x_i);
- (c_i(r)=\sup_{|t-\eta_i|\le r\|W_i\|}|q'(t)|), computed from interval endpoints and critical logits ±log((3+sqrt(3))/(3-sqrt(3)));
- (L_S(r)=n^{-1}\sum c_i(r)\|W_i\|^3).

The sufficient condition is (rL_S(r)\le1/2), with remainder bound (4L_S(r)\|v_S\|^2). This bound is no greater than the exact global sharp-constant bound.

Frozen design: six newly generated frame seeds 20261230–20261235, M=1500, n=100/300/600/1000/1200/1350, 2,000 SRSWOR draws per cell, 72,000 attempts total. The raw ledger records the local radius, Lipschitz constant, mean interval derivative supremum, critical-hit count, fit status and remainder. An independent audit checks the exact formulas, global-bound dominance, fit statuses, checksums and certified remainder.
