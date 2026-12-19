# Phase 6, Task 3: analytic variance gap between the correctly normalised cut posterior and the joint posterior

Date: 2026-12-19 (IST). Pure derivation; no code run, no simulation. Notation as in `phase4_inferential_framework_decision.md`. Labels: **EXACT** (finite-sample identity), **DERIVED** (asymptotic, hand derivation under stated regularity), **ASSUMED**, **UNRESOLVED**.

## 1. The two posteriors
Let `p_V(theta) = pi(theta) p(V|theta)/p(V)` (module-1 posterior), `L(h,theta) = L(E | h, theta, C)` (module-2 pseudo-likelihood given the realised catalogue), `Z(theta) = ∫ pi(h) L(h,theta) dh`, `q(h | theta) = pi(h) L(h,theta)/Z(theta)`.
* **Cut:** `pi_cut(theta,h) = p_V(theta) q(h|theta)`.
* **Joint (existing arm E):** `pi_J(theta,h) = p_V(theta) pi(h) L(h,theta)/Zbar = p_V(theta) [Z(theta)/Zbar] q(h|theta)`, `Zbar = E_{p_V} Z`.
In the discrete-node implementation: cut weights `w_k`, joint weights `w_k Z_k / Σ_j w_j Z_j`, same node-wise conditional `q(h|theta_k)`.

## 2. Exact relation (EXACT)
1. Both have the **same conditional** `q(h|theta)`; they differ only in the `theta`-marginal: `p_V` versus `p_J(theta) = p_V(theta) Z(theta)/Zbar`. Radon-Nikodym derivative `dp_J/dp_V = Z/Zbar`.
2. For any functional `f(h)` with `m_f(theta) = E_q[f|theta]`: `E_cut f = E_{p_V} m_f`, `E_J f = E_{p_V}[Z m_f]/E_{p_V}[Z] = E_cut f + Cov_V(Z/Zbar, m_f)`. Hence **mean gap `= Cov_V(Z/Zbar, m_h)`**.
3. Total variation between the `theta`-marginals: `1/2 E_V |Z/Zbar - 1|` (the one-dataset diagnostic reports 0.117).
4. Variances (law of total variance, same `v(theta) = Var_q(h|theta)` in both): `Var_cut(h) = E_V v + Var_V(m_h)`; `Var_J(h) = E_J v + Var_J(m_h)`.
5. **They coincide iff `Z(theta)` is `p_V`-a.s. constant** (then `p_J = p_V`). Sufficient: events carry no `theta`-dependence in the pseudo-likelihood (`L` does not depend on `theta`), which is the situation of a genuinely modular model where module 2 does not use `theta`. In ours `L` depends on `theta` through `g_i(theta) ∝ w_i/pi_theta(z_i)`, so equality fails generically.

## 3. Asymptotics (DERIVED)
Regime: `n_v, n_e -> inf`, `a = n_e/n_v` fixed or `-> 0`; conditionally on a realised catalogue sequence satisfying the Pompe-type conditions (`phase6_pompe_proof_audit.md` section 4); correct specification of both modules at `(theta0, h0)` (information equalities); `p_V ≈ N(theta_V, (n_v I)^{-1})` with `I = E[pi(1-pi) phi phi']` per validation draw.
Event log-likelihood `ell(h,theta) = log L`; `h_hat(theta) = argmax_h ell`; per-event information `J = I_hh`, cross `I_h theta`, `I_theta theta`; profile `P(theta) = ell(h_hat(theta), theta)`; `g := ∇ h_hat(theta) = -I_hh^{-1} I_h theta` (per-event Fisher blocks at `(h0, theta0)`; agrees with the earlier delta-method `g`).
**Laplace in `h`:** `log Z(theta) = P(theta) + log pi(h_hat(theta)) - 1/2 log(n_e J_C(theta)) + 1/2 log 2 pi + O(1/n_e)`, `q(h|theta) ≈ N(h_hat(theta), (n_e J)^{-1})`.
**Cut:** `E h ≈ h_hat(theta_V)`, `Var_cut(h) = 1/(n_e J) + g' (n_v I)^{-1} g`.   (3.1)
**Joint:** expand `P(theta) = P(theta_V) + xi'(theta - theta_V) - 1/2 n_e (theta - theta_V)' G (theta - theta_V) + ...`, `xi = ∇P(theta_V) = O_p(sqrt n_e)`, with
`G = I_theta theta - I_theta h I_hh^{-1} I_h theta` (the information about `theta` carried by the events **after profiling out `h`**; Schur complement; positive semidefinite).
Then `p_J ≈ N(theta_J, (n_v I + n_e G)^{-1})`, `theta_J = theta_V + (n_v I + n_e G)^{-1} xi`, and
`Var_J(h) = 1/(n_e J) + g' (n_v I + n_e G)^{-1} g`,  `E_J h - E_cut h ≈ g'(n_v I + n_e G)^{-1} xi`.   (3.2)
Check: (3.2) equals the `h`-block of the inverse of the joint information `[[n_e I_hh, n_e I_h theta],[n_e I_theta h, n_v I + n_e I_theta theta]]` (block inversion/Woodbury), as it must for a Gaussian joint posterior.
Also `xi = xi_0 - n_e G (theta_V - theta0)` with `xi_0 ~ N(0, n_e G)` (score noise of the events at the truth), so validation noise enters the joint's shift as well.

## 4. The gap
**Variance.** `Var_cut - Var_J = g' [ (n_v I)^{-1} - (n_v I + n_e G)^{-1} ] g = (1/n_v) u' [ a Mt (1 + a Mt)^{-1} ] u ≥ 0`, with `u = I^{-1/2} g`, `Mt = I^{-1/2} G I^{-1/2}`. So **the cut is never narrower than the joint in the Gaussian regime**, and the gap is bounded by `g' I^{-1} g / n_v` (the entire validation-noise term).
**Order of the gap.**
* `a -> a_inf > 0`: `a Mt (1 + a Mt)^{-1}` is `O(1)`, so the gap is `O(1/n_v)`, **the same order as `Var_cut`: first-order difference, persisting asymptotically** (unless `G = 0` or `g = 0`).
* `a -> 0`: gap `≈ (n_e/n_v^2) g' I^{-1} G I^{-1} g`; relative to `Var_cut ≈ 1/(n_e J)` this is `a^2 c^2` with `c^2 := J g' I^{-1} G I^{-1} g`. **Second order in `a`** (negligible as `a -> 0`).
**Location.** The mean shift has sd `≈ (sqrt(n_e)/n_v) ||G^{1/2} I^{-1} g||`; relative to the event-dominated sd `(n_e J)^{-1/2}` this is `a c`. **First order in `a`** (location), second in variance.
**Conditions for coincidence at first order:** (i) `G = 0` (the `theta`-score of an event is a multiple of its `h`-score; non-generic); (ii) `g = 0` (`h_hat` insensitive to `theta`); (iii) `a -> 0`.
**Closed forms for `g` and `G`** (DERIVED; same ingredients as the delta-method of `phase5_rho_delta_method.md`): the per-event `theta_j`-score is `S_j(d) = ∫ [ phi(d;z)/N0(d) - B(z)/beta0 ] nu_j(dz)`, `nu_j = -(s_j - mu0(s_j)) mu0`, `s_j = (1-pi) phi_j`; then `I_theta theta = E[S S']`, `I_h theta = E[(∂_h log f) S']`, `G` as above. Their numerical values require quadrature of the type already used for `rho`; **not computed in this round** (no new scripts authorised).

## 5. Catalogue-dependent normalising constants
`Z(theta; C)` depends on `C` through `g_i(theta; C)` (hence `P`, `J_C`) and through `beta(h; theta; C)`. In (3.2): `G` and `g` are the realised-catalogue quantities (equal to the population ones up to `O(n_c^{-1/2})`). The terms `log pi(h_hat)` (flat prior: constant in the interior) and `-1/2 log J_C(theta)` have `O(1)` `theta`-gradients, so they shift `theta_J` by `O(1/n_v)`, i.e. relative order `n^{-1/2}` against the sd: **higher-order**, except near the prior boundary where `pi(h_hat(theta))` truncates. **Catalogue noise acts on the joint through `xi`:** with `mu_hat_C - mu0 = O(n_c^{-1/2})`, `E[xi | C] = n_e K (mu_hat_C - mu0)` for a cross-information `K`, shifting `theta_J` by `O(n_e n_c^{-1/2}/n_v) = a O(n_c^{-1/2})`, the same order as the sd when `a > 0`. The joint thus **feeds catalogue noise back into `theta`**; the cut does not. Whether this raises or lowers calibration of the joint relative to the cut is UNRESOLVED (depends on the sign of `g'(n_v I + n_e G)^{-1} K` direction).

## 6. Misspecification (DERIVED, qualitative; numbers from the earlier population calculation)
* **Module 1 misspecified** (logistic family does not contain `pi`): `p_V` concentrates at the KL projection `theta*_V` with spread `I^{-1}/n_v` (not the sandwich `I^{-1} K I^{-1}/n_v`); both cut and joint inherit this wrong spread (a Pompe information-equality failure). Cut pseudo-true value `h*_cut = h*(mu_{theta*_V})`: `66.58` for `gamma = -1`, `73.23` for `gamma = +1` (population limit, degree-1 fit).
* **Joint pseudo-true value moves:** `theta_J* = theta*_V - (n_v I + n_e G)^{-1} n_e ∇P*(theta*_V)`, where `∇P* ≠ 0` under misspecification. The shift is `O(a)` and **does not vanish with `n`**, while posterior sds vanish: the gap between the cut and joint centres grows relative to the sd like `sqrt n`. So under misspecification **the difference is first order, persistent, and the two procedures target different pseudo-true values.** Which is closer to `h0` is not determined: both are biased in general.
* **Module 2 misspecified** (here: plug-in catalogue noise, wrong weight model): this is exactly the situation where the modular literature prefers the cut (Jacob et al.; Pompe Sec 5), because the joint lets the wrong module-2 likelihood move `theta`.

## 7. Connection to the single-dataset observation (0.11 sd) -- no practical inference
Dataset: `n_parent 1200, n_det 30, n_val 300, degree 1`, `a = 0.1`. Reported: mean `73.27` (cut) vs `73.79` (joint), shift `0.52 = 0.11 sd` (sd `4.63`); sd `4.59` (joint) vs `4.63` (cut), so `Var_J/Var_cut = 0.983`, relative variance gap `1.7%`.
* Sign: cut at least as wide as joint -- consistent with section 4 (VERIFIED as consistent, not as a test).
* Magnitude: section 4 predicts relative variance gap `≈ a^2 c^2` and typical shift `≈ a c` (in sd units). The observed `1.7%` gives `a c ≈ 0.13`; the shift gives `0.11` (a single random draw with sd `a c`). Both would be matched by `c ≈ 1.1-1.3`. **This agreement shows the single dataset is compatible with an `O(a c)` effect with `c ≈ 1`; it is one draw on a coarse grid with importance-quadrature ESS ≈ 20, so it estimates neither `c` nor practical significance.**
* Practical significance: for `a = 0.1` and `c ~ 1` the cut/joint difference is about 1-2% in variance and about 0.1 sd in location, smaller than the catalogue noise (`rho ≈ 0.5` at this design, `phase5_rho_delta_method.md`) and the misspecification bias (`≈ 0.8 sd`). For `a ≈ 1` (n_e comparable to n_val) the same formulas give an `O(1)` difference. **UNRESOLVED until `c` is computed.**

## 8. What prevents a complete result
(i) `G` and `g` not evaluated numerically; (ii) formal justification of (3.2) requires the Pompe-type conditions along the catalogue sequence; (iii) non-Gaussian finite-sample regime (ESS 20 over 225 nodes in the diagnostic; weight sparsity at high `z`); (iv) behaviour under the actual `Z(theta)` boundary effects with the `[50,90]` prior; (v) no analytic statement for the floor-logistic DGP.
