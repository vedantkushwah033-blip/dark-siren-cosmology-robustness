# Phase II: implementation and mathematical consistency report (read-only)

Branch audited: `origin/research/strict-inclusion-posterior-mode-20261120`, tip `4c512e03`. I extracted a copy with `git archive` into a temporary directory outside the repository and read it there. No code was modified, no simulation run, no branch or file changed, nothing committed.
Paths below are relative to the repository root; line numbers are from that commit.

## 0. What I could and could not do
- **Read in full:** `src/dark_siren_robustness/generative_selection.py`, `shared_inclusion_likelihood.py`, `five_arm_likelihood.py`, `five_arm_comparison.py`, `h0_posterior.py`, `inclusion_posterior.py` (lines 95-315); `scripts/run_quadratic_logit_inclusion_h0_smoke.py`, `scripts/run_quadratic_logit_h0_calibration_pilot.py`; `scripts/run_quadratic_five_arm_smoke.py` (lines 86-200).
- **Read in part:** `five_arm_kde_likelihood.py` (header and grep of key lines), `scripts/run_quadratic_five_arm_replicates.py` (grep only), `docs/inclusion_coefficient_posterior_modular_h0_design_2026-11-08.md` (about the first 120 lines), Pompe, Kasprzak and Jacob (arXiv 2110.11149v4: Sections 1.2 to 2.4 and the Theorem 1 statement; NOT the appendix assumptions A.1 to A.7, proofs, Laplace results or PBMI).
- **Not read:** about 215 other docs and about 130 scripts and audits, the test suite, `catalogue_density.py`, `finite_validation_density_recovery*.py`, `estimated_inclusion*.py`.
- **"Proposition P" is not defined anywhere I can see.** It is not in the repository (searched docs, source and scripts for "Proposition P" and "Pompe") and not in this conversation. I have not guessed its content, so Section 7 compares against Pompe et al. only and marks Proposition P as UNCOMPARED. Please paste it.

## 1. Findings (code evidence)

| # | Question | Finding | Evidence |
|---|---|---|---|
| 1 | Population generation | Parent redshifts are i.i.d. draws by inverse-CDF from density proportional to `latent_galaxy_intensity` on [0.01, 0.40] (baseline 1 plus two Gaussian bumps at 0.105 and 0.275). One finite parent of `n_parent` galaxies is drawn per call; `n_parent` is 12,000 by default and 1,200 in the pilots. | `generative_selection.py:12-17, 32-40, 62`; pilot `run_quadratic_logit_h0_calibration_pilot.py:25` |
| 2 | Inclusion probabilities | Two DGPs. (a) floor-logistic: `pi(z)=floor+(1-floor)/(1+exp((z-mid)/width))`, floor 0.10, mid 0.22, width 0.05. (b) quadratic-logit: `pi(z)=expit(alpha+beta*x+gamma*(x^2-c))`, x=(z-0.205)/0.195, beta=-3.9, intercept `alpha` calibrated by `brentq` so the parent-averaged rate equals the gamma=0 rate. Retention is Bernoulli(pi(z_j)) independently per parent galaxy. | `:19-30, 67`; `:265-315, 318-341, 375` |
| 3 | Logistic inclusion model | Fitted model: `R_i~Bernoulli(expit(X_i theta))`, X = (1, x[, x^2-c]), degree 1 or 2, fixed coordinates (centre 0.205, scale 0.195). Proper prior N(0,5^2) on intercept, N(0,2.5^2) on slopes. Assumptions: logistic link, polynomial in z of declared degree, independent Bernoulli given z. It is well specified for quadratic-logit at gamma=0 with degree 1 and at any gamma with degree 2. It is **misspecified** for the floor-logistic DGP (floor 0.10 is not logistic-linear) and for gamma != 0 with degree 1; the pilot uses degree 1 with gamma in {-1,0,1} (`--degree 1`, `--gammas -1,0,1`), so misspecification is deliberate there. | `inclusion_posterior.py:95-101, 104-268`; runner `run_quadratic_logit_inclusion_h0_smoke.py:216-226`; pilot `:22, 89` |
| 4 | Validation-sample generation | A separate frame of `n_validation_frame` redshifts is drawn from the same latent density with its own seed; retention is Bernoulli(pi(z)) on the frame; the validation sample is the first `n_validation` of one random permutation (SRS without replacement, nested across sizes). Observed table has only (id, z, retained). | `generative_selection.py:195-211, 385-399` |
| 5 | Event-host selection | Hosts are drawn **from the full parent** (not the catalogue), with replacement, with probability proportional to `1+1.5(z-zmin)/(zmax-zmin)`. Measured distance `d~N(c z/H0, sigma^2)`, sigma=140 Mpc; an event is kept iff `d>=250` Mpc. Candidates are drawn in batches until `n_detected` are kept (first kept in order). Host choice does not depend on retention, so events can have uncatalogued hosts. | `generative_selection.py:77-78, 88-106` |
| 6 | Dependence structure | Validation sample vs rest: independent. Seeds differ (`SeedSequence([master, rep, stream])`, streams 0 and 1) and the runner rejects equal seeds. Catalogue vs events: **dependent through the shared finite parent** (same `z_parent`; catalogue = retained subset; event hosts are parent members). Conditional on the parent, retention and event-host draws use different draws from the same stream. In quadratic mode the GW stream comes from `generate_synthetic_population` with a discarded floor-logistic catalogue; the runner asserts parent redshifts equal between the two generators. | pilot `:14-15, 55`; runner `:83, 117-141`; `quadratic_five_arm_smoke.py:88-108` |
| 7 | Finite population fixed or random | Fixed **within** a replicate (same parent for all gammas and validation sizes: pilot `:55-61`), **random across** replicates (a new parent seed each replicate). H0 truth (70) is fixed, the H0 prior (uniform on [50,90], [20,300] in the pilot) is not sampled from. | pilot `:27, 30-31, 55-61` |
| 8 | Exact estimand in code | A frequentist fixed-truth coverage target: is H0=70 inside the central credible interval, repeated over random parent, retention, validation and events. The posterior is a **pseudo-posterior** for H0, built from a Gaussian-mixture likelihood over catalogue hosts reweighted by base/pi, divided by the detection efficiency. H0 is a structural parameter, **not a finite-population functional**. The finite-population object is the host measure (arm B uses the realised parent). | `five_arm_likelihood.py:57-92`; pilot `:127-130` |
| 9 | Catalogue-generation uncertainty propagated? | **No, in any arm.** The catalogue is fixed data. Only uncertainty in theta (from validation) is integrated. Bernoulli retention noise (Horvitz-Thompson/Hajek error of the reweighted catalogue relative to the parent) is not propagated, even in arm C (known pi) and arm E. | `shared_inclusion_likelihood.py:81-95` (fixed `z`); `five_arm_comparison.py:198-200` |
| 10 | Do plug-in, cut and joint target the same estimand? | See Section 4. **No cut procedure is implemented, and no separate joint-posterior arm exists.** Arm E is mislabelled in the design docs as modular or cut: mathematically it is the H0-marginal of the full joint posterior (feedback allowed). | `inclusion_posterior.py:310-312`; `five_arm_kde_likelihood.py:192` |

## 2. The implemented procedures (arms)
- **A**: catalogue only, base weights. **B**: parent oracle (realised parent). **C**: base/pi_true on catalogue. **D**: base/pi(theta_MAP), theta_MAP = validation posterior mode (`five_arm_comparison.py:180-187, 199`). **E**: one weight vector per quadrature node; selected likelihood per node; then `logsumexp(node_loglik + log a_k)` (`five_arm_likelihood.py:146-158`; `five_arm_kde_likelihood.py:192`).
- Two likelihood pipelines exist: discrete weighted catalogue (`shared_inclusion_likelihood.py`, used by `run_quadratic_logit_inclusion_h0_smoke.py` and the pilot) and a reflected weighted KDE over a redshift grid (`five_arm_kde_likelihood.py`, used by the five-arm scripts). Their likelihoods differ by smoothing, so results from them are not interchangeable.
- Selection normalisation (one-sided): event factor `N(d; cz/H0, sigma^2)`, divided by `beta=sum_j w_j Phi((cz_j/H0-T)/sigma)`, with `n_events*log beta` subtracted jointly (`shared_inclusion_likelihood.py:134-145`). The same weights are used in numerator and `beta`. Conditioning on exactly `n_detected` accepted events is consistent with the generator's stopping rule.

## 3. Generative model reconstructed from the code
Let `f(z) ∝ 1 + 2.2 N(z;0.105,0.025) + 1.6 N(z;0.275,0.04)` on [z_min,z_max]. Per replicate r:
1. Parent: `Z_1..Z_N ~ iid f`, `N = n_parent`.
2. Retention: `R_j | Z_j ~ Bernoulli(pi(Z_j))`; catalogue `C = {Z_j : R_j=1}`.
3. Events: for each candidate, `J ~ P(J=j) ∝ w(Z_j)`, `w(z)=1+1.5(z-z_min)/(z_max-z_min)`, `D | J ~ N(c Z_J/H0*, sigma^2)`; keep the first `n_det` with `D>=T`. So `D_e | parent` are i.i.d. from the selected mixture `sum_j w_j Phi-tilted N / beta_parent(H0*)`, with the realised parent measure.
4. Validation: independent `Y_1..Y_M ~ iid f` (frame) with `R'_i | Y_i ~ Bernoulli(pi(Y_i))`; an SRS subset of size n_val.
5. Analyst: `p(theta|V) ∝ p(theta) prod expit(X_i theta)^{R'_i}(1-expit)^{1-R'_i}`; `L(H0;theta) = prod_e [ sum_{j in C} w~_j(theta) N(D_e; cZ_j/H0, sigma^2) ] / beta_C(H0,theta)^{n_det}`, `w~_j(theta) ∝ w(Z_j)/pi(Z_j;theta)`.
6. Output: `post(H0) ∝ 1{H0 in prior} ∫ p(theta|V) L(H0;theta) dtheta` (arm E); arm D replaces the integral by `L(H0; theta_MAP)`.

## 4. Do the procedures target the same estimand? (Key finding)
Pompe et al. define (their eqs. (2)-(5)): `pi(theta1,theta2|x1,x2) ∝ pi1 L1 pi2 L2` (full posterior), and `pi_cut ∝ pi(theta1|x1) pi(theta2|theta1,x1,x2)`, equivalently the full posterior divided by `pi(x2|theta1)`.
Mapping here: theta1 = inclusion coefficients (module 1 data = validation), theta2 = H0, module 2 = events (given catalogue and theta1).
- **Cut:** `pi_cut(H0) = ∫ p(theta|V) [ L(H0;theta) p(H0) / Z(theta) ] dtheta`, `Z(theta)=∫ L(H0;theta)p(H0)dH0`.
- **Implemented E:** `∝ p(H0) ∫ p(theta|V) L(H0;theta) dtheta` with **no division by Z(theta)** (`inclusion_posterior.py:310-312`). That is the H0-marginal of the full joint posterior in which `p(theta|V)` is the prior on theta and events feed back to theta.
- These coincide only if `Z(theta)` is constant in theta. `Z(theta)` is the node-wise evidence, which varies with the weights, so they generally differ. I did not compute how much.
- **Plug-in D:** `L(H0; theta_MAP)`. As the validation size grows, theta_MAP goes to the validation pseudo-true theta^dagger (Kleijn-van der Vaart sense, when the logistic model is misspecified), so D targets `H0*(theta^dagger)`.
- **Consequence:** D, cut and joint can have different pseudo-true values and different asymptotic variances in a misspecified module 2. Under a correctly specified module 2 and a consistent theta they all point at the truth. Note module 2 is misspecified at finite catalogue size even with known pi (finding 9), so correct specification should not be assumed.
- The design document calls the E quantity "the modular/cut marginal likelihood" (`docs/inclusion_coefficient_posterior_modular_h0_design_2026-11-08.md`, Section 5). By the definitions above that label is inaccurate. This is an observation from comparing formulas, not a theorem.

## 5. Other consistency observations
- Prior on H0 is uniform with grid trapezoid normalisation including boundaries (`h0_posterior.py:44-90`); fine.
- `shared_inclusion_likelihood.py:113-114` requires a common sigma across events; the generator uses one sigma. Consistent.
- The quadratic-logit pilot uses `--degree 1` for all gamma, i.e. deliberate misspecification at gamma != 0. Any coverage result there reflects module-1 misspecification and must not be read as general.
- The five-arm KDE pipeline adds smoothing the design doc says to avoid (`five_arm_kde_likelihood.py:153` comment on pre- vs post-KDE weighting). Whether this affects coverage is untested here.
- Events and catalogue share the parent. A theory that treats module-2 data as independent of module-1 data given theta1 (Pompe Section 2.4: `x1`, `x2` independent) does not hold unconditionally here; it holds conditional on the parent, which is not data the analyst observes.
- Event count is small (4 in the pilot, up to 30 elsewhere) against n_validation 100-500: an asymptotic regime with `n1/n2 -> alpha` fixed (Pompe Section 2.4) is far from this design.

## 6. What I have NOT verified
- Whether the 148-style number checks and earlier results on this branch are correct; I audited structure, not outputs.
- Whether the quadrature posterior is accurate (not re-run).
- The Pompe appendix assumptions; any claim of "satisfies" or "violates" Pompe's A.1-A.7 would be unsupported at this point.
- Whether other branches or docs define the Proposition P or treat Z(theta).

## 7. Comparison with Proposition P and Pompe et al.
- **Proposition P:** not available; UNCOMPARED.
- **Pompe et al. Theorem 1 / Section 2.4:** deals with i.i.d. data, parametric modules, 2-step M-estimator pseudo-true `theta*`, BvM for the cut posterior with covariance `H^{-1}` including cross term; Section 2.4 treats independent datasets with `n1/n2 -> alpha` when module 2 does not depend on `x1`.
- **Gaps against this implementation (from the text I read):** (i) module 2 here depends on a fixed finite catalogue and finite parent, not i.i.d. units from a fixed `p*`; (ii) the implemented E is not the cut; (iii) the module-2 likelihood is a pseudo-likelihood built with weights that themselves depend on theta; (iv) sample sizes are far from the asymptotic regime. Whether Pompe's results still apply under (i)-(iii) depends on assumptions I have not read; I do not claim they do or do not.
- **Is there a research gap?** Not established. Pompe et al. may cover more than I read, and Proposition P (unknown to me) may cover the rest.

## 8. Recommendation
Continue, but only a narrowed, conditional direction. Reasons: the code-level distinction (E is joint, not cut; D is a different pseudo-true) is concrete and checkable, and the catalogue-generation uncertainty is not propagated. The direction should not continue on the premise of a gap until the items below are settled.
1. You supply Proposition P so it can be compared line by line.
2. I read Pompe's Appendix A.3 assumptions and check each against this model, stating which are verifiable and which are not.
3. You decide the target label: cut, joint or plug-in, and whether the estimand is H0 or a finite-population functional (the title says the latter; the code estimates H0).
4. Only then decide whether any experiment is justified. No experiment is proposed here.
