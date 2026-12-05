# Paper 2 execution record — finite-frame MLE existence/remainder certificate stress test

**Execution date:** 2026-12-05  
**Experiment and independent audit:** [GitHub Actions 47487215860](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47487215860)  
**Certificate conservatism analysis:** [GitHub Actions 47487456605](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47487456605)  
**Output directory:** research/paper2/experiments/finite_frame_existence_certificate_2026-12-05/

## 1. Experiment

The deterministic local MLE-existence and remainder sufficient condition in the Paper 2 mathematical note was evaluated on six fixed finite frames:
- one moderate-prevalence reference frame;
- five rare-event frames with independently generated parent populations.

Each frame has M=1500. For n=100, 300, 600, and 1000, 2,000 SRSWOR validation draws were generated. This is 24 design groups and **48,000 attempted nonlinear sample-MLE fits**. Every draw records the score norm, sample Hessian deviation, sample-specific Hessian-Lipschitz bound, certificate decision, MLE status, one-step estimate, observed nonlinear remainder when the MLE exists, and claimed sufficient bound.

## 2. Mathematical certificate evaluated

With (lambda_0=\lambda_{\min}(A_M)>0),
[
b_S=\|\bar u_S\|_2,quad
\Delta_S=\|H_S(\hat\beta_F)-A_M\|_{op},quad
L_S=\frac1{4n}\sum_{i\in S}\|x_i\|_2^3,
]
the proposed sufficient event was
[
\Delta_S+\frac{4.1L_Sb_S}{\lambda_0}
\le\frac{\lambda_0}{2}.
]
On this event, the deterministic proof note states that the finite sample MLE exists uniquely and that
[
\|r_S\|_2\le
\frac{2\Delta_Sb_S}{\lambda_0^2}
+\frac{4L_Sb_S^2}{\lambda_0^3}.
]

This is a sufficient condition. Failing the condition does not imply non-existence of the MLE.

## 3. Main result: the sufficient certificate was too conservative

Across all **48,000 attempts**, the certificate passed **zero times**. The independent audit found:
- 0 cases in which a certified sample had mathematical non-existence (all-zero/all-one outcome or complete separation);
- 0 certified numerical failures;
- 0 certificate-bound violations (vacuous because no draws were certified);
- all certificate-flag calculations, remainder-bound calculations, status counts, and manifest hashes reconstructed successfully.

The analysis of the normalized left-hand side
[
Q_S=
\frac{\Delta_S+4.1L_Sb_S/\lambda_0}{\lambda_0/2}
]
found:
- minimum (Q_S) across every draw and design group: **1.5513**;
- maximum group-median (Q_S): **2233.28**;
- median of the 24 group medians: **434.69**;
- every observed (Q_S) was greater than 1, hence no certificate pass.

Even the minimum observed draw exceeded the certificate threshold by 55.1%. The proposed sufficient condition is therefore not a useful empirical classifier in these designs. Its failure does not disprove the proof; it demonstrates that the bound is far too conservative for the present covariate/prevalence geometry.

## 4. What makes it conservative

The normalized curvature term (4.1L_Sb_S/\lambda_0) dominates the Hessian-deviation term in nearly every group. Across the 24 groups:
- the median of group medians for the normalized Hessian-deviation component was 0.649;
- the median of group medians for the normalized curvature component was 432.82.

The main weakness is the scalar Euclidean lower-eigenvalue treatment: division by (lambda_{\min}(A_M)) discards the direction of the score and the anisotropic information geometry. This turns a sufficient local condition into an extremely conservative one, especially for rare-event logistic frames.

## 5. Research decision

Do **not** present this certificate as a practically validated MLE-existence test or as a central empirical contribution. Retain the derivation as a mathematically valid but empirically vacuous sufficient condition for the tested designs.

The next theoretical route is to seek a matrix-/information-geometric local argument that retains the score direction and the full Hessian, rather than collapsing everything to (lambda_{\min}(A_M)). Any replacement must be proved before being tested; do not tune a threshold after seeing the simulation and call it a theorem.

## 6. Durable records

The branch contains:
- 48,000-row raw replicate ledger split into six scenario directories;
- 24-group design summaries;
- six scenario manifests with checksums;
- `certificate_audit_index.json` and per-scenario `independent_certificate_audit.json`;
- `certificate_conservatism_diagnostics.csv/json` with quantiles of the normalized condition components.

Primary audit index: `checks_passed: true`, 24 groups, 48,000 raw rows. The diagnostic CSV SHA-256 is `73b18435199ddddc089505a616fd32557a198d6182259bfebf8670c4d66f2423`.

This is new exploratory synthetic work, not reproduction of the unavailable original simulation. It remains exclusively Paper 2.
