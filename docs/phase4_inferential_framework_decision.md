# Phase 4 (decision record and feasibility only): inferential framework

Date: 2026-12-18 (IST). Owner decisions recorded verbatim in substance; no code written, no simulation run. Derivations below are by hand (status `DERIVED`), not yet checked with SymPy or numerics beyond the one-dataset diagnostic already in the repo.

## 1. Owner decisions (2026-12-18 15:49 IST)
* **F1**: the primary target is the **correctly normalised cut posterior**; plug-in and joint posteriors are retained as comparison procedures "where mathematically appropriate"; the existing arm E must **not** be called a cut posterior; derive `Z(theta)` and establish whether the cut construction is mathematically and computationally valid.
* **F2**: `H0` remains the primary estimand. No redefinition as a finite-population functional to match the old title; revisit the title after the mathematics.
* **F3**: distinguish conditional inference given the realised catalogue from unconditional inference over repeated catalogue generation; investigate the realised-catalogue conditional setting first; assess the extra variance term `b D Sigma_c D'` separately; do not claim that P's unconditional coverage has been verified by fixed-catalogue experiments.
* Conditional reopening only; Gate A NO-GO preserved; no manuscript.

## 2. Definitions (notation: `theta` = inclusion-model coefficients, `h` = H0, `V` = validation data, `E` = detected-event distances, `C` = realised catalogue)
Module 1: `p(theta | V) ∝ pi(theta) p(V | theta)` (logistic-Bernoulli). Module 2 (pseudo-likelihood given the plug-in catalogue host law, docs/11 section 3):
`L(E | h, theta, C) = prod_e [ sum_{i in C} g_i(theta) phi(d_e; c z_i / h, sigma) ] / beta(h; theta)^{n_e}`, `g_i(theta) ∝ w(z_i)/pi(z_i; theta)`, `beta(h;theta) = sum_i g_i(theta) P(d >= d_thr | z_i, h)`.
For fixed `(h, theta, C)` this is a proper density of the detected distances (conditional on detection), so `Z(theta) := ∫ pi(h) L(E | h, theta, C) dh` is a finite, positive normalising constant for every `theta` for which `beta(h;theta) > 0` on the support of `pi(h)`.

* **Joint (feedback) pseudo-posterior**: `p_J(theta, h | V, E) ∝ pi(theta) p(V|theta) pi(h) L(E|h,theta,C)`; its `h`-marginal is `p_J(h) ∝ pi(h) ∫ p(theta|V) L(E|h,theta,C) d theta` = existing arm E (docs/11 section 4; Phase II report; `inclusion_posterior.py:310-312`). The `theta`-marginal is reweighted by `Z(theta)` relative to `p(theta|V)`: events feed back on `theta`.
* **Cut posterior** (Plummer 2015 eq. (2); Pompe eq. (5), with module-1 parameter `theta` and module-2 parameter `h`): `p_cut(theta, h) = p(theta | V) p(h | E, theta, C)`, `p(h | E, theta, C) = pi(h) L(E|h,theta,C) / Z(theta)`. Hence `p_cut(h) = ∫ p(theta | V) [pi(h) L(E|h,theta,C)/Z(theta)] d theta`.
* **Plug-in**: `p(h | E, theta_hat, C)` at a point `theta_hat` (arm D uses the posterior mode).
* **Relationship** (docs/11, re-derived here): with quadrature nodes `theta_k`, weights `w_k = p(theta_k|V)`: joint weights `∝ w_k Z_k`; cut weights `w_k` with per-node normalised likelihood. They coincide iff `Z(theta)` is constant on the support of `p(theta | V)`. This is exact (DERIVED), and does not depend on asymptotics.

## 3. Validity of the cut construction for this model
**Mathematical validity (well-definedness).** `UNVERIFIED in detail, plausible`: needs (i) `beta(h;theta) > 0` and bounded away from 0 uniformly over the credible region of `theta` and the support `[50, 90]` of `h`, so `Z(theta) < inf` and positive; (ii) `p(theta|V)` proper (Gaussian priors make it so); (iii) measurability/continuity in `theta` for the mixture to be a probability measure. A cut posterior is a proper probability distribution by construction (`p(theta|V)` times a normalised conditional); it is "not a true posterior" of any joint model (Plummer p. 2), so Bayesian coherence/calibration guarantees do not apply; frequentist properties are what Pompe-type theory addresses (see `phase3_proposition_and_theory_audit.md`).

**Why a cut is the natural primary target here (reasoning, not a theorem).** In the generator the events' law depends on `theta` only through the *realised* catalogue's relation to the frame; the pseudo-model treats `C` as a fixed plug-in and has no likelihood for how `C` was thinned from `U`. The `theta`-dependence of `g_i(theta)` in module 2 is a device for reweighting the catalogue back toward the parent; it is not a probability model for how `theta` generated `E`. Letting `E` update `theta` through `Z(theta)` therefore transmits pseudo-model misspecification (catalogue noise, plug-in approximation) into the selection-model posterior. Cutting blocks that route. This is the standard motivation for modular inference (Liu, Bayarri, Berger; Jacob et al.; Plummer) and has not been tested here. Status: argument only.

**Computational validity.** Given the quantities the code already computes (per-node selected log-likelihood `L_k(h)` on the `h` grid and the node weights `w_k`), the cut needs: `Z_k = trapz_h(pi(h) exp(L_k(h)))`, per node, then `p_cut(h) = sum_k w_k pi(h) exp(L_k(h)) / Z_k`. Cost: one extra reduction per node over the same grid; no new likelihood evaluations. The diagnostic `trackb_diagnostic/cut_vs_repo_posterior.py` already does this offline for one dataset. Known weaknesses: (a) importance-quadrature ESS about 20 out of 225 nodes in that smoke run (cut weights `w_k` rely on few nodes); (b) coarse `h` grid (81 points) so `Z_k` is a coarse integral; (c) `L_k` underflow handled by log-sum-exp per node (must be done per node, not globally, or `Z_k` ratios are wrong); (d) the cut needs `p(theta|V)` itself, not just its mode, so arm D is not an approximation of it. Status: feasible; correctness of an implementation UNTESTED.

**Evidence on how much it matters.** One dataset (n_parent 1200, n_det 30, n_val 300, degree 1): posterior mean/sd/95% interval: joint 73.79 / 4.59 / [64.11, 82.08]; cut 73.27 / 4.63 / [63.55, 81.67]; plug-in 73.12 / 4.27 / [64.18, 80.93]; total variation distance between `theta` weights, cut versus joint, 0.117 (`trackb_diagnostic/cut_vs_repo_single_dataset.json`). This shows the constructions differ numerically in one draw; it is not a study and says nothing about coverage.

## 4. Asymptotic relation between cut and joint (heuristic, DERIVED, unverified)
Write `ell_E(h, theta)` for the event log-likelihood and `h_hat(theta)` its maximiser. For large `n_e`, `Z(theta) ≈ exp(max_h ell_E) * sqrt(2 pi / n_e J2) * pi(h_hat(theta))`, so the joint reweights `theta` by `exp(ell_E(h_hat(theta), theta))`, i.e. by the event *profile* likelihood in `theta`. The reweighting is non-trivial at the `n_v^{-1/2}` scale of `p(theta|V)` iff the events carry information about `theta` comparable to the validation sample, i.e. when `a = n_e/n_v` is not small and `d h_hat / d theta != 0`. When `a -> 0` the two coincide to first order. This matches docs/12 direction D ("known, not new").

## 5. Conditional versus unconditional inference (F3), what can and cannot be tested
| Target | Setting | What theory says (unverified) | Valid experiment |
|---|---|---|---|
| `h*(theta0, C)` (catalogue-specific pseudo-true value) | fixed realised `C` | cut credible sets nominal only if information equalities hold; otherwise PBMI-type correction (Pompe Thm 3) | fixed-catalogue replicates over `(V, E)` |
| `h0` | fixed realised `C` | offset `D(phi_hat_C - phi_U)` is a **fixed bias** for that catalogue; coverage `Phi(1.96-delta_C) - Phi(-1.96-delta_C)`, no nominal guarantee | fixed-catalogue replicates measure `delta_C`, not P's formula |
| `h0` | repeated catalogue generation (new `U` and `C` each replicate, or new thinning of a fixed `U`) | Proposition P: `2 Phi(1.96/sqrt(1+rho)) - 1` | replicated-catalogue design; the only design that can test P |
The pilot scripts on the audited branch draw a new parent per replicate (so they are replicated-frame designs), but they used the joint arm and no cut arm, so nothing existing tests P for a cut.

## 6. What this document does not do
It does not run SymPy checks, does not implement a cut arm, does not choose `rho`'s numeric value for the DGP, and does not decide which experiments to run. A computed `rho` (delta-method evaluation of `D Sigma_c D'` for the actual DGP) would be a numerical, not simulated, calculation and still needs owner approval under the "no code" instruction.
