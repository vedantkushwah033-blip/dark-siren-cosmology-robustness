# Paper 2 — sixth independent interval-sharp finite-frame experiment

This is a fresh, pre-specified six-frame replication of the Section 20 interval-sharp sample-Hessian existence/remainder condition.

New parent-frame seeds:
- five rare-event logistic frames, generator coefficients (-4.5, 0.9), seeds 20261236–20261240;
- one reference frame, generator coefficients (-3.0, 0.9), seed 20261241.

Frozen experiment:
- parent frame size M=1500;
- validation sizes n=100, 300, 600, 1000, 1200, 1350;
- 10,000 independent SRSWOR draws per frame/design cell;
- six frames × six sizes × 10,000 = 360,000 attempts.

The exact interval-local derivative supremum is evaluated using the interval endpoints and critical logits ±log((3+sqrt(3))/(3-sqrt(3))). The certificate is r L_S(r) <= 1/2 with r=4.1||v_S||. No threshold or constant is tuned to earlier experiments.

Every attempt is retained, including all-zero, complete-separation and numerical failures. The raw ledger includes SHA-256 sample-membership fingerprints and the local interval/Hessian/score components needed for verification.

The GitHub Actions workflow runs a standard audit and a full RNG-replay/refit audit. The latter regenerates all six finite frames, replays all 360,000 validation draws, checks each membership fingerprint, recomputes the interval bound, and refits every nonlinear MLE. The workflow additionally uploads an artifact backup and commits the complete output to the Paper 2 research branch.
