# Phase 6, Task 1: Pompe-Kasprzak-Jacob proof audit (Theorems 1-5)

Date: 2026-12-19 (IST). Source: arXiv:2110.11149v4 (12 Mar 2026), full-text extract of the PDF attached to this session (`63206eb8-2110.11149v4.pdf`, 64 pages); line numbers refer to that extract. Read for this audit: Appendix A.1 (informal proof), A.2.1-A.2.2 (statement and proof architecture of Theorem 4), A.3-A.4 (assumptions A.1-A.7, verification, Remark 7), B.1.1 (assumptions B.8-B.16, headings), Theorem 5 statement and B.3.1-B.3.2 (decomposition), B.2.1-B.2.2 (assumptions B.17-B.23 and the reduction of Theorem 2 to Theorem 5), C.1-C.3 (PBMI assumptions C.24-C.28 and Steps 1-2 of the proof). **Not read line by line:** B.3.3-B.4 (the technical bounds on terms I_1..I_4 and Lemmas 3-4), B.5 (Proposition 1), A.5 (examples), the later steps of C.3, experiments. Statements about those parts below are inferred from the stated bounds and are marked `INFERRED`.
Labels: SATISFIED / VIOLATED / UNVERIFIED / WEAKENABLE (an assumption the paper itself shows is used only through a weaker property). "Our model" = module 1: logistic-Bernoulli validation likelihood for `theta`; module 2: event pseudo-likelihood for `h` given the plug-in host law built from the **realised catalogue `C`** (`phase4_inferential_framework_decision.md` section 2).

## 1. Common structure (what every theorem rests on)
Two modules, parameters `(theta1, theta2)` = (our `theta`, `h`); cut posterior `pi_cut = pi1(theta1|x1) pi2(theta2|theta1, x1, x2)` with feedback term `F(theta1) = log ∫ exp(L2) pi2 d theta2` (= `log Z(theta)` in our notation); two-step M-estimator (2SM) `theta_hat`; pseudo-true `theta*`; matrices `J1*, J2*, R_J*` (and `I1*, I2*, R_I*`). Independence/i.i.d. enters in three places only (Remark 7, extract lines 1594-1600): (i) additive forms `L1 = sum l1(x1j)`, `L2 = sum l2(x1j, x2j)`; (ii) the **uniform law of large numbers** for `d11 L1, d22 L2, d12 L2` near `theta*` (so `H_n -> H0`); (iii) probability bounds (`p1, p2, p`) that Theorem 2/5-type conditions hold. The paper says explicitly that (i)-(ii) "may be relaxed as long as the uniform law of large numbers still holds".

## 2. Theorem-by-theorem table

### Theorem 4 (deterministic BvM for cut posteriors; adaptation of Miller 2021, Thm 4). Statement approx. lines 1135-1215; proof approx. 1219-1466.
| Assumption | Purpose in the proof | Our model |
|---|---|---|
| (0) priors continuous and positive at `theta*` | pointwise limit `pi(theta_hat + x/sqrt n) -> pi(theta*)`; domination | SATISFIED for `h` (uniform on [50,90], `h*` interior) and for `theta` (Gaussian) |
| (1) local expansion `L/n = L(theta_hat)/n - V_n'(.)/n - 1/2 (.)'H_n(.) - r_n`, `||V_n||/sqrt n -> 0`, `H_n -> H0` positive definite, `|r_n(x)| <= c0 ||x||^3` | pointwise convergence `g_n -> g_0` (Gaussian kernel) and the dominating function `h_n` in the near region (via `A_n = H_n - rho I`) | UNVERIFIED. Requires `H_n` to converge along the sequence of **catalogues** `C_n`; the feedback Hessian `d11 F` must converge too. Plausible if the catalogue empirical measure converges, not shown |
| (2) `L2` increments linearly bounded: `|L2(theta) - L2(theta_hat)| <= c1 n ||theta - theta_hat||` | controls the feedback term `F` in the dominating function when `theta1` leaves its ball (region 2 of `h_n`, approx. lines 1262-1290) | UNVERIFIED and **at risk**: the Lipschitz constant scales with the largest inverse-probability weight `w/pi_theta`; with `theta` ranging over R^k, `pi_theta(z)` can be arbitrarily small, so a uniform `c1` fails globally and holds only on a compact neighbourhood (WEAKENABLE by truncating `theta`, at the cost of a tail argument) |
| (3) strong identifiability of module 1 (A.3) and of module 2 given `theta1` near `theta_hat1` (A.4) | exponential decay `e^{-n eps~}` of the integrand off the balls (regions 2-3 of `h_n`) | UNVERIFIED (module 1 plausible; module 2 identifiability of `h` plausible; not demonstrated) |
Proof architecture (VERIFIED from text): show `∫|g_n - g_0| -> 0` by dominated convergence: pointwise convergence + a dominating function built in three regions (near: quadratic; far in `theta1`: use (2) and (3); far in `theta2` given `theta1` near: (3)). **No i.i.d. or independence is used in Theorem 4**; it is a statement about a deterministic sequence of functions `L = L^{(n)}`. This is the most transferable result.
Conclusion transferable to us: if (1)-(3) hold along `L^{(n)}(theta, h | V, E, C_n)`, the cut posterior is asymptotically `N(theta_hat, H0^{-1}/n)` **around the 2SM estimator for the catalogue-specific problem**. Its target is the pseudo-true value `(theta*, h*(theta*, C_n))`, not `h0` (see section 4).

### Theorem 1 (cut BvM under verifiable conditions A.1-A.7). Statement 336-352; verification A.4 lines ~1590-1830.
| Assumption | Purpose | Our model |
|---|---|---|
| i.i.d. data pairs, additive forms (6) | apply ULLN to Hessians; define `J, R_J` as expectations under `p*` | VIOLATED literally (module 2 depends on the whole catalogue; events are i.i.d. only conditionally on `(U, C)`); WEAKENABLE per Remark 7 to "ULLN holds" |
| consistency of 2SM to interior `theta*` | centring and expansion point | UNVERIFIED for a `C_n`-indexed module 2 (a triangular array) |
| A.1 priors | assumption (0) | SATISFIED |
| A.2 uniform strong identifiability (in probability) | assumption (3) | UNVERIFIED |
| A.3 three times differentiable `L2`, `L`; Lipschitz-type bound `M1` bounded in probability | gives (1), remainder `r_n` via Lagrange form (lines 1608-1640) | UNVERIFIED; smoothness fine; boundedness constants scale with max weight |
| A.4 envelopes `M2, M3` independent of `theta`, integrable | ULLN / Hessian convergence | UNVERIFIED; **envelope independent of `theta` fails** for unbounded `theta` (inverse weights) unless `theta` compact |
| A.5 `J1, J2` positive definite near `theta*` | positive definite `H0` | UNVERIFIED (plausible) |
| A.6, A.7 bounds on `d1 L2, d11 L2, d12 L2` and their `pi2`-integrals | make `n^{-1} d11 F` converge, i.e. control the feedback Hessian (lines 1547-1592) | UNVERIFIED; for us `F = log Z(theta)`; with `h` on a compact interval the integrals are finite if `beta(h;theta)` is bounded below |
| information equalities `I = J` (not an assumption) | nominal coverage of the cut for `theta*` (lines 363-368) | **VIOLATED under misspecification** (selection family wrong; plug-in host law) and unverified otherwise |
| `R_I* = 0` (Sec 2.4, eq. (14)) | module 2 does not depend on module-1 *data* `x1` | SATISFIED for data (validation independent of events and catalogue given `U`); module 2 depends on `theta` and `C` only |

### Theorem 5 (non-asymptotic TV bound to `N(0, J-bar_n^{-1})`, rate `n^{-1/2}`). Statement 2605-2636; proof 3030-3540 (decomposition and term `I_1` read; terms `I_2..I_4`, Lemmas 3-4 not read in detail).
| Assumption | Purpose | Our model |
|---|---|---|
| B.8 unique 2SM; B.9 positive-definite `J-bar_n, J-hat_n`; `n > max{Tr(J-bar^{-1})/(delta1 ∧ delta2)^2, ...}` | sample-size threshold, ball radii | UNVERIFIED |
| B.10 `L` twice differentiable in a ball; `delta1^2 + delta2^2 M2 < 1`-type condition | local Gaussian approximation | UNVERIFIED |
| B.12 `sup_{||theta-theta_hat1||>delta1} (L1(theta)-L1(theta_hat1))/n <= -eps1` (and for `L2`) | exponentially small tail terms `C3 n^{d1/2} e^{-n eps1}`, `C4 n^{d2/2} e^{-n(eps2 - ...)}` | UNVERIFIED; holds with probability only (B.23) |
| B.15 bounds `M1`-type constants | constants `C1, C2` in the `n^{-1/2}` term | UNVERIFIED; **constants scale with `w_max/pi_min`** (INFERRED), so the bound is vacuous at the catalogue sizes of interest unless the sparse high-z region is controlled |
Proof architecture: Gaussian concentration (Lemma 5), decomposition of `D_g^M` into local and tail pieces, Taylor expansion around `theta_hat` with Hessian `L''(theta_hat)` and third-derivative bounds, tails controlled by B.12. All objects are deterministic functionals of the observed data; probability enters only through the assumed probabilities `p1, p2`. **No independence assumption is used except to supply those probabilities.** Conditional on a catalogue, the proof can run if constants are uniform over `C_n`.

### Theorem 2 (Laplace approximation with tractable `J_n(theta_hat)`; error `n^{-1/2}`). Assumptions B.17-B.23 (lines 2884-2960); proof 2962-3027 = Theorem 5 + Lemma 3 (control of `||L'(theta_hat)||`) + Lemma 4 (`J-bar_n` versus `J_n`) + Proposition 2.
| Point | Our model |
|---|---|
| B.17-B.18 uniqueness and eigenvalue lower bound `lambda` | UNVERIFIED |
| B.19 `K`-bounds on third derivatives and on `d1 L2/n`, `d2 L2/n` | UNVERIFIED, weight-sensitive |
| B.20-B.21 integrals `∫ sup ||d11 L2|| pi2`, `∫ ||d1 L2||^2 pi2` finite and `n^{-m}`-bounded off the `theta2` ball | UNVERIFIED; plausible with compact `h` support |
| B.22 prior bounds | SATISFIED |
| B.23 probabilities `p1(delta, n)`, `p2(delta, n)` of tail conditions | needs a concentration argument for the **realised-catalogue** `L2`; for i.i.d. Gaussian data the paper supplies it in Proposition 1 (sub-Gaussian); for us UNVERIFIED |
The probability `p~(n2)` in Theorem 2's statement uses `n2` (module-2 sample size) in the Sec 2.4 regime (Remark 3), which corresponds to `n_e`.

### Theorem 3 (PBMI, Algorithm 1: Dirichlet-weighted loss-likelihood bootstrap; `sqrt n(theta~ - theta_hat) | data -> N(0, Sigma)`, `Sigma` the 2SM sandwich). Statement 586-594; assumptions C.24-C.28 (lines 4932-5006); proof C.3 Steps 1-2 read.
| Assumption | Purpose | Our model |
|---|---|---|
| C.24 compact `Theta1, Theta2`; `l1, l2` bounded above, continuous; `(1+eps)` moments of `sup l` | a.s. ULLN of the weighted sums (Spencer-Miller 2024, Thm 2.2), consistency of weighted maximisers | `h` compact SATISFIED; `theta` **VIOLATED** (R^k) unless truncated; `l2` bounded above needs `beta` bounded below (UNVERIFIED) |
| C.25 unique interior pseudo-true values, separated maxima | consistency (van der Vaart Thm 5.7) | UNVERIFIED; under misspecification `theta*` is the KL projection, which exists |
| C.26 three-times differentiable with square-integrable first/second and integrable third envelopes `G1..G6` | Taylor expansion of weighted score equations; `O_P(sqrt n ||.||^2)` remainders (Steps 1-2) | UNVERIFIED; envelope moments exist if weights bounded |
| C.27 `I_i, J_i` positive definite | invert weighted Hessians | UNVERIFIED (plausible) |
| C.28 log priors bounded, smooth | handle `w0 log pi` terms | SATISFIED |
| Structure: bootstrap weights `w_j` attached to **each i.i.d. data pair** `(x1j, x2j)` (eqs. C.1-C.2) | each pair's contribution is reweighted independently; Dirichlet/exponential weights give the sandwich covariance | **Our catalogue `C` is not a set of weighted i.i.d. pairs.** `L2` depends on `C` through the normalised plug-in host law, a **global** functional. Algorithm 1 as written bootstraps `V` and `E` only |
**Key consequence (DEDUCED from the structure above):** Theorem 3 gives nominal coverage for the **catalogue-conditional** pseudo-true value `h*(theta*, C)` if its assumptions can be verified conditionally on `C`. It does **not** capture the catalogue-generation variance `D Sigma_c D'`, because that variance has no counterpart among the bootstrap weights. Closing the gap needs an additional resampling of the catalogue under its design (Bernoulli thinning with heterogeneous probabilities), which is outside Theorem 3 and has no theorem here.

## 3. Where each ingredient is used (dependency summary)
| Ingredient | Thm 4 | Thm 1 | Thm 5 | Thm 2 | Thm 3 |
|---|---|---|---|---|---|
| independent sampling between modules (`R_I* = 0`) | no | Sec 2.4 form only | no | Sec 2.4 form only (`n2`) | Sec 2.4 variant (Remark 5) |
| conditional independence / i.i.d. within module | no | via ULLN only (Remark 7) | only to supply probabilities | probabilities `p1, p2` | **yes**: weights per pair, Newton-Lyddon argument |
| likelihood factorisation `L = L1 + L2 - F` | yes (definition of `L`) | yes | yes | yes | yes (separate weighted losses) |
| posterior concentration | yes (conclusion (A.5)) | yes | yes (tails B.12) | yes | via consistency of weighted M-estimators |
| regularity (smoothness, PD information) | yes | yes | yes | yes | yes |

## 4. Can the theorems be adapted to our model **without changing the inferential target**?
* **To the catalogue-conditional target `h*(theta*, C_n)`:** CONDITIONAL. Theorem 4 needs no independence. Theorem 1's route needs ULLN for the Hessians of the catalogue-indexed `L2` along `C_n`, `H_n -> H0`, and weight-uniform envelopes on a compact `theta` set. These are checkable properties; none has been checked. Under correct specification of both modules (information equalities) the cut would have nominal coverage of the catalogue-specific pseudo-true value; under misspecification it may not (Pompe's own statement), and PBMI is the remedy.
* **To the target `h0`:** NOT ESTABLISHED, and not obtainable from these theorems alone. `h*(theta*, C_n) - h0 = D(phi_hat_C - phi_U) + o(n_c^{-1/2})` is a random, catalogue-dependent offset of the same order as the inferential error when `n_e ≍ n_c`. Passing from the pseudo-true to `h0` is exactly the third term of Proposition P, a separate step (delta method for a design-based estimator), not part of Pompe et al. **The target changes** (`h*(.,C)` to `h0`) unless that step is added.
* **Exact failing or unverified proof steps:** (a) ULLN along `C_n` for `d11 L1`, `d12 L2`, `d22 L2`, and convergence of `n^{-1} d11 F`; (b) the uniform-in-`theta` envelopes (A.4, C.26) with weights `w/pi_theta` (fail on non-compact `theta`); (c) uniform constants in Theorem 5/Theorem 2 over catalogues, which scale with the largest weight; (d) the probability bounds `p1, p2` (B.23) for the realised-catalogue loss; (e) Theorem 3's weighting scheme has no catalogue component.
* **Assumptions potentially replaceable by weaker ones:** i.i.d. pairs -> ULLN (Remark 7, stated by the authors); compact `theta` -> local compactness plus a tail bound on `p(theta|V)` (our module 1 posterior has Gaussian-type tails; this needs an argument); probabilistic envelopes -> conditional-on-`C` envelopes.
* **Status:** no theorem is claimed for our model. What is established is the map of what would have to be verified.

## 5. Corrections to earlier project statements
* docs/07-09's "BvM for the cut (Thm 1)" wording was already corrected (BMC-021): Theorems 1 (cut BvM) and 4 concern the cut posterior; Theorem 3 concerns the bootstrap.
* My earlier audit (phase3_proposition_and_theory_audit.md) said Pompe's framework is "outside the literal i.i.d.-pair setting"; the finer statement above (Remark 7, Theorem 4 deterministic) shows the obstacle is **verification of ULLN/uniform envelopes along catalogues**, not the framework itself.
