# Phase 5a: delta-method calculation of the catalogue-noise share rho

Date: 2026-12-18 (IST). Deterministic calculation only: numerical quadrature of closed-form expressions, no random numbers, no Monte Carlo, no repo code touched. Script: `research/isba_reopening/rho_delta_method.py` (standalone; constants copied from `src/dark_siren_robustness/generative_selection.py`), output `research/isba_reopening/rho_delta_method_results.json`. Status labels: `DERIVED` (by hand), `NUMERIC` (quadrature result), `CHECKED` (agrees with an independent finite-difference computation), `UNVERIFIED`.

## 1. Setting (taken from the actual generator and scripts)
* Parent redshift density `f(z) ∝ 1 + 2.2 exp(-0.5((z-0.105)/0.025)^2) + 1.6 exp(-0.5((z-0.275)/0.040)^2)` on `[0.01, 0.40]` (`latent_galaxy_intensity`).
* Event host weight `w(z) = 1 + 1.5 (z - z_min)/(z_max - z_min)`; hosts drawn from the realised frame `U` with replacement, so the events' host law (population limit) is `mu0(z) ∝ f(z) w(z)`.
* Event distance `d | z ~ N(c z / h, sigma^2)`, `sigma = 140`, detected iff `d >= T = 250`, `h0 = 70`.
* Catalogue: Bernoulli thinning of `U` with `pi(z)`. Quadratic-logit DGP `pi = expit(alpha + beta x + gamma (x^2 - c))`, `x = (z - 0.205)/0.195`, `beta = -3.9`, `alpha` calibrated by the repo's rule (rate of the `gamma = 0` reference); parent-averaged retention `pibar = 0.5102`; `pi` ranges 0.020 to 0.980.
* Model (module 2, docs/11 section 3): host law `mu_theta ∝ w / pi_theta` over the catalogue; event density `f(d | h, mu) = [∫ phi(d; cz/h, sigma) mu(dz)] / beta(h, mu)` for `d >= T`, `beta(h, mu) = ∫ P(d >= T | z, h) mu(dz)`.
* Module 1: logistic fit of validation labels with `n_val` i.i.d. pairs from the parent (degree 1 or 2).
Scenario sizes are the defaults of the repo's scripts: `run_quadratic_five_arm_replicates.py` (n_parent 1200, n_detected 30, validation sizes 100/300/500), `run_quadratic_five_arm_smoke.py` (validation up to 1000), and the generator defaults (n_parent 12000, n_detected 250).

## 2. Derivation (population-limit delta method; conditional on the frame `U`)
Write `mu` for the host law used by the model and `S(h, mu) = E_{d ~ f(.|h0, mu0)}[ d/dh log f(d | h, mu) ]`. The pseudo-true value is `h*(mu)` with `S(h*(mu), mu) = 0`; `h*(mu0) = h0` (correct specification, `DERIVED`). `J := -∂S/∂h at (h0, mu0)` equals the Fisher information per event `E[(∂_h log f)^2]` by the information equality (`CHECKED`, section 4).

**(a) Sensitivity to the host law.** Differentiating `S` in the direction `nu` (a signed measure of mass 0):
`∂_mu S [nu] = ∫ kappa(z) nu(dz)`, where
`kappa(z) = ∫_T^inf f0(d) [ ∂_h phi(d;z)/N0(d) - ∂_h N0(d) phi(d;z)/N0(d)^2 ] dd - [ ∂_h B(z)/beta0 - ∂_h beta0 B(z)/beta0^2 ]`,
`N0(d) = ∫ phi(d;z) mu0(dz)`, `B(z,h) = P(d >= T | z, h)`, `f0 = N0/beta0`. Hence `h*(mu0 + nu) - h0 ≈ ∫ psi dnu` with `psi = kappa/J`.

**(b) Catalogue-noise variance (design variance of the Hajek plug-in, conditional on `U`).** The catalogue host law is `mu_hat(g) = sum_{i in C} (w_i/pi_i) g(z_i) / sum_{i in C} w_i/pi_i`. Linearising and using independent Bernoulli retention,
`Var_C[ mu_hat(psi) ] ≈ (1/(sum_i w_i)^2) sum_i ((1 - pi_i)/pi_i) w_i^2 (psi_i - psibar)^2`,
which in the large-`N` limit is `Var_C = (1/(N wbar^2)) E_f[ ((1-pi)/pi) w^2 (psi - psibar)^2 ]`, `wbar = E_f[w]`, `psibar = mu0(psi)`. This is the `D Sigma_c D'/n_c` of Proposition P, written for the actual functional (`DERIVED`).

**(c) Validation (module-1) term.** For `mu_theta(g) = ∑ w g/pi_theta / ∑ w/pi_theta`, population limit `d mu_theta(g)/d theta_j = -Cov_{mu0}(g, s_j)` with `s_j = ∂_{theta_j} log pi_theta = (1 - pi) phi_j` (logistic). Therefore `g_j := d h*/d theta_j = -Cov_{mu0}(psi, s_j)`. Validation information per labelled draw `I = E_f[ pi (1-pi) phi phi' ]`, so the validation contribution to the variance of the plug-in centre is `g' I^{-1} g / n_val`.

**(d) Event term and ratio.** `V_E/n_e = 1/(n_e J)`. The cut posterior's reported variance (Pompe eq. (14) structure, under information equalities) is `1/(n_e J) + g' I^{-1} g / n_val`. Then
`rho = Var_C / ( 1/(n_e J) + g' I^{-1} g / n_val )`, and the factorised form `rho = (n_e/n_c) kappa1 / (1 + a kappa2)` with `n_c = N pibar`, `kappa1 = n_c Var_C J`, `kappa2 = J g' I^{-1} g`, `a = n_e/n_val`.
`P`'s coverage prediction: `2 Phi(1.96 / sqrt(1 + rho)) - 1` (`DERIVED`, correct only under H1-H3 and information equalities).

## 3. Assumptions used
A1 correct specification (`gamma = 0` with degree 1; `gamma = +-1` with degree 2); A2 large-`N` linearisation of the Hajek ratio estimator; A3 population limit for `mu0` (the frame-level variation of `p_U` is shared with the events and conditioned away); A4 information equalities for both modules; A5 prior and stopping-rule effects ignored (the event likelihood is a conditional density given detection, so the "first n detected" stopping does not change the conditional law); A6 module 1 and the catalogue independent given `U`.

## 4. Numerical checks (all `CHECKED`, no simulation)
* Normalisations: `∫ f = ∫ mu0 = 1`; `∫ f0 = 1.0001` (quadrature error); score mean under truth `3e-6`.
* Information equality: `J = 0.0025830` (outer-product) vs `-dS/dh = 0.0025830` (central finite difference).
* Host-measure derivative: perturbing `mu0` by `eps * nu` and re-solving `S = 0`: `(h*(mu0+eps nu) - h*(mu0))/eps = -2.3891` (eps 1e-3) and `-2.3855` (eps 1e-2) against the delta-method `nu(kappa)/J = -2.3909`.
* Validation sensitivity: `dh*/dalpha`, `dh*/dbeta` by finite differences of re-solved `h*(mu_theta)`: `-2.6460, -4.1182`; delta-method `-2.6435, -4.1135`.
(Quadrature baseline `h*(mu0) = 70.0012`, i.e. discretisation error `1e-3`.)

## 5. Results (`NUMERIC`); `gamma = 0`, degree 1, `pibar = 0.5102`, `J = 0.002583` so `sd_E = 1/sqrt(n_e J)`
Standard deviations in km/s/Mpc: event part `sd_E` (n_e = 30: 3.59; n_e = 250: 1.24); validation part `sd_theta` (n_val = 100/300/1000: 2.98/1.72/0.94).

| N | n_c | n_e | n_val | n_e/n_c | sd catalogue | sd reported (cut) | rho | P-predicted coverage |
|---|---|---|---|---|---|---|---|---|
| 1,200 | 612 | 30 | 100 | 0.049 | 2.83 | 4.67 | 0.369 | 0.906 |
| 1,200 | 612 | 30 | 300 | 0.049 | 2.83 | 3.98 | 0.506 | 0.890 |
| 1,200 | 612 | 30 | 1000 | 0.049 | 2.83 | 3.71 | 0.582 | 0.881 |
| 4,000 | 2,041 | 30 | 300 | 0.0147 | 1.55 | 3.98 | 0.152 | 0.932 |
| 12,000 | 6,122 | 250 | 300 | 0.041 | 0.90 | 2.12 | 0.178 | 0.929 |
| 12,000 | 6,122 | 250 | 1000 | 0.041 | 0.90 | 1.56 | 0.329 | 0.911 |
| 1,200 | 612 | 250 | 300 | 0.408 | 2.83 | 2.12 | 1.781 | 0.760 |
| 1,200 | 612 | 250 | 1000 | 0.408 | 2.83 | 1.56 | 3.295 | 0.656 |
| 120,000 | 61,223 | 250 | 300 | 0.0041 | 0.28 | 2.12 | 0.0178 | 0.948 |
Correctly specified quadratic cases (degree 2), N = 1200, n_e = 30, n_val = 300: `gamma = -1`: rho 0.560 (coverage 0.883); `gamma = +1`: rho 0.182 (0.929). `kappa1 = n_c Var_C J = 12.69`.

## 6. Reliability caveats (important)
* **Heavy-tailed catalogue weights.** `99%` of the catalogue variance comes from `z in [0.3, 0.4]`, where `pi` is 0.02-0.1; the expected number of catalogued galaxies there is **17 at N = 1,200** (about 170 at N = 12,000). The effective sample size of the Hajek weights is `0.208 n_c` (127 at N = 1,200). The linearised variance at N = 1,200 is therefore indicative only; heavy-tailed weights make a normal approximation and the variance estimate unreliable. Verifying that would need simulation, which is not authorised.
* The numbers are model-asymptotic predictions, not verified coverages.
* `Var_C` assumes the plug-in uses true `pi`; estimating `theta` is the separate validation term (they are independent given `U`).
* Floor-logistic DGP not computed (misspecified; H2 fails).

## 7. Misspecification bias (H2 fails): degree-1 fit with `gamma != 0` (`NUMERIC`)
KL-projection `theta*` and the population plug-in target `h*(mu_{theta*})`: `gamma = -1`: `h* = 66.58` (bias `-3.42`); `gamma = +1`: `h* = 73.23` (bias `+3.23`). Against the cut sd of 3.98 (n_e = 30, n_val = 300) this is `0.86 sd` and `0.81 sd`; against 2.12 (n_e = 250) it is about `1.6 sd`. The bias does not shrink with n, so coverage of `h0` tends to zero as `n_e` grows; the approximate coverage at a shift `delta` is `Phi(1.96 - delta) - Phi(-1.96 - delta)` (at 0.86 sd: about 0.86; at 1.6 sd: about 0.67, ignoring `rho`). Status: `NUMERIC`, plug-in population limit.
