# Phase 5: evidence-based report, literature assessment, and GO/NO-GO

Date: 2026-12-19 (IST). Conditional reopening, second stage. No simulation, no Monte Carlo, no repo code modified, no new experimental arm, no manuscript. Gate A NO-GO (2026-12-14, `docs/12`) is preserved exactly as recorded and not edited. Branch: `research/isba-cut-reopening-reconstruction-20261218`; audited branch `4c512e03` and all earlier branches untouched.
Labels: **VERIFIED** (checked against code/text/independent computation), **DEDUCED** (my derivation, not independently proved), **ASSUMED**, **UNRESOLVED**.

## 1. Task status
| Task | Status |
|---|---|
| 1. delta-method rho | Done; full derivation and tables in `docs/phase5_rho_delta_method.md`. Script `research/isba_reopening/rho_delta_method.py` is new, standalone, deterministic (no random numbers). |
| 2. targeted literature search | **Partial.** About 12 searches/fetches; stopped by a usage limit before several planned checks (section 4 lists what remains). Summary-level reads only. |
| 3. Pompe PDF, proofs, Appendices B-C, version discrepancy | **Discrepancy resolved; proofs only partly read** (section 5). The PDF already attached to this session (`63206eb8-2110.11149v4.pdf`) was used; no new upload has arrived. |

## 2. Is Proposition P valid under the actual model assumptions?
* **Algebra and structure: VERIFIED/DEDUCED.** The decomposition and coverage formula are correct. The delta-method ingredients (host-measure sensitivity `psi`, design variance `Var_C`, validation sensitivity `g`) are now explicit for the real DGP and agree with finite-difference re-solves to 0.1-0.2% (`phase5_rho_delta_method.md` section 4).
* **Valid only for the correctly specified cases (`gamma = 0` with degree 1; `gamma = +-1` with degree 2), conditional on `U`, with information equalities.** The earlier statement-level issues (phi0/frame, H1 hides I = J, H2) stand.
* **Fails as a description of the misspecified experiments.** With a degree-1 fit and `gamma = +-1`, the plug-in target is biased by `-3.42` / `+3.23` (about 0.8 sd at n_e = 30, 1.6 sd at n_e = 250); coverage of `h0` then falls with sample size, which P excludes.
* **Not valid as a statement about the code's cut**, because no cut arm exists; P applies to a constructed object. After this audit I judge P a **correct but conditional corollary**, not a theorem about the repo's implemented method.
* UNRESOLVED: uniformity of H1 over catalogues; Hadamard differentiability and CLT for the infinite-dimensional host-law functional; finite-N heavy-tailed weights.

## 3. Can a non-negligible catalogue-noise share rho occur in the intended asymptotic regime?
* **In P's stated regime: no (DEDUCED + NUMERIC).** With `n_e/N -> 0` and mean retention `pibar = 0.51` fixed, `b = n_e/n_c = (n_e/N)/pibar -> 0`. The factorised form `rho = (n_e/n_c) * kappa1 / (1 + a*kappa2)` with `kappa1 = 12.69` goes to 0 (table: `rho = 0.018` at N = 120,000, n_e = 250).
* **It is non-negligible when `n_e` is comparable to `n_c`**, which P excludes unless one conditions on `U`. `rho = 0.1` needs roughly `n_e/n_c ≈ 0.01` (at `a = 0.1`), i.e. `n_e` about 1% of the catalogue size.
* **In the repo's finite-sample designs** (`n_e/n_c` from 0.004 to 0.41) the model-based prediction is `rho` from 0.008 to 3.3, with predicted 95%-interval coverage from 0.95 down to 0.66 (e.g. N = 1,200, n_e = 30, n_val = 300: rho 0.51, coverage 0.89; N = 12,000, n_e = 250, n_val = 300: rho 0.18, coverage 0.93). These are **predictions, not verified coverage.**
* **Reliability caveat (NUMERIC):** 99% of `Var_C` comes from `z > 0.3` where only about 17 catalogue galaxies are expected at N = 1,200 (ESS of the Hajek weights 0.21 n_c). The linearisation is least reliable exactly where `rho` is largest. Checking this needs simulation (not authorised) or an exact finite-frame variance computation (possible without simulation, not done).
* Therefore: a non-negligible `rho` is a **finite-sample phenomenon of this DGP's heavy inverse-probability weights**, not a feature of P's asymptotic regime. That is a different, weaker research claim.

## 4. Literature assessment (summary-level; titles/abstracts via search and fetch; none read in full unless stated)
| Work | What it does | Relevance to our question | Level read |
|---|---|---|---|
| Pompe, Kasprzak, Jacob, arXiv 2110.11149v4 | cut asymptotics (BvM, Laplace), PBMI posterior bootstrap with nominal coverage, i.i.d. pairs, independent-sample regime (Sec 2.4) | **Closest theory.** Gives cut spread; says cut coverage may be too small or large; PBMI is its calibrated remedy; names more modules, semi/nonparametric, relative-size regimes as future avenues | statements read in full text; proofs partly |
| Plummer (2015), Stat Comput 25 | defines cuts, computation | definition of cut | page-level earlier (docs/15) |
| Jacob, Murray, Holmes, Robert, "Better together?" 1708.08719 | modular vs full under misspecification, predictive | cut vs joint rationale | page 1 earlier |
| Lipman & Rodriguez, 2402.04461 | two-step vs full vs cut in a pipeline; cut shares variance with full in one example; **no frequentist coverage theorem**; says tools to quantify cut effect are needed | confirms coverage theory for cut vs plug-in is thin | fetch summary |
| Liao & Zigler, 1809.05038 | two-stage Bayesian propensity, uncertainty propagated, Rubin-type combination | **Bayesian analogue of propagating a selection-model stage** | earlier extract |
| Heng, Shen, Guo, 2601.13150 | propensity score propagation for design-based inference; plug-in undercovers, regeneration-and-union restores coverage | **Closest on the propagation idea**, frequentist design-based, not cut/Bayesian | fetch summary of first 100k characters |
| Rafei, Elliott, Flannagan, 2203.14355 | joint Bayesian modelling with estimated pseudo-weights for non-probability samples; acknowledges feedback is controversial; coverage empirical | joint-with-feedback in a selection-weights setting | fetch summary |
| Tan, Nott, Frazier, 2509.18708 | optimisation-centric cut with semiparametric parts, Renyi divergence; concentration results, empirical coverage only | cut with nonparametric component; no BvM/coverage seen | fetch summary (partial) |
| Morikawa et al. 2609.16225; Chen-Li-Wu 1805.06432; Williams-Savitsky 1807.11796 | informative sampling, estimated propensity with design variance, pseudo-posterior | nuisance/design variance, frequentist or pseudo-posterior | page-level partly (docs/15) |
| Dark-siren catalogue papers: 2502.14164 (completeness test), 2503.18887 (systematic bias), 2511.04786 ("How Low Can You Go"), 2509.18243 | catalogue incompleteness studied/corrected in the astrophysics literature | **How the application handles incompleteness**; 2511.04786 explicitly applies no completeness correction and does not propagate completeness uncertainty through a validation sample or modular posterior | 2511.04786 summary only; others titles/listings only |
Not yet searched or read: Frazier & Nott semi-modular/cutting-feedback theory, Carmona & Nicholls, Liu-Bayarri-Berger, Bayesian-bootstrap propensity propagation, Wang-Kim-Yang, Chen-Li-Wu appendix, Gray et al./Finke et al. dark-siren incompleteness treatments in full, Rivest-Yauck.

**Has our question been answered?** In what I could see: **not as stated.** I found no paper that gives a coverage analysis of a cut posterior with a plug-in selection stage estimated from an independent validation sample **plus** unmodelled catalogue-generation noise, nor one that applies this in dark-siren inference. But the pieces are all present: cut asymptotics and calibrated PBMI (Pompe), Bayesian two-stage propagation (Liao-Zigler), plug-in undercoverage with a propagation remedy (Heng-Shen-Guo), estimated-weight variance terms (Chen-Li-Wu). The search was limited (standard mode, partial fetches, interrupted), so **absence of a hit is not evidence of novelty.**

## 5. Pompe et al.: discrepancy and proof reading
* **Discrepancy resolved (VERIFIED):** arXiv lists arXiv:2110.11149 as "Asymptotics of cut distributions and robust modular inference using Posterior Bootstrap", authors Pompe, Kasprzak, Jacob, submitted 21 Oct 2021, current version v4 of 12 Mar 2026. The attached PDF (`pdfinfo`) has that same title, authors and 64 pages. docs/15 called the file "Bernstein-von Mises for cut posteriors" by "Pompe & Jacob", with v4, 12 Mar 2026 and 64 pages. Version, date and page count agree; the title and author list in docs/15 do not match the arXiv listing or the PDF, so they are a **labelling error in docs/15** (probably a descriptive name). The arXiv page does not say whether the title changed between versions (UNRESOLVED, unimportant). The record in docs/15 is left unedited; this note corrects it.
* **Read now (full text, not a summary):** Theorem 1, Section 2.4/eq. (14), Appendix A.3 (A.1-A.7), Remark 7, Theorem 3's statement and Appendix C.2 assumptions C.24-C.28 (compact parameter spaces, bounded-above log-likelihoods, uniqueness, smoothness with envelopes, positive-definite information matrices, bounded log priors), Theorem 5's statement (non-asymptotic Laplace bound rate `n^{-1/2}`) with assumptions B.8-B.16 headings, Theorem 2's assumptions B.17-B.23 headings.
* **Not read in detail:** the proofs of Theorems 4, 5, 2, 3 (Appendices A.2, A.4, B.3, B.4, C.3). I therefore cannot claim to have verified any step of them.
* **Consequence for our model (DEDUCED):** PBMI and Theorem 3 are stated for i.i.d. data pairs with per-observation weights (eq. C.1-C.2); module 2's `ell_2` depends on `x1_j` of the same pair. Our module 2 depends on the **whole catalogue** through the normalised host law, so neither the cut BvM nor PBMI applies literally. An extension needs an explicit conditional-on-`C` argument or a treatment of `C` as a third module. Compactness (C.24) and bounded envelopes (C.26) are plausible here (compact `h` prior, bounded `x`), but boundedness of `1/beta` and of the weights `w/pi` (pi down to 0.02) must be shown, not assumed.

## 6. Are cut-versus-joint differences theoretically meaningful and practically significant?
* **Theoretically meaningful: yes (VERIFIED algebra).** They are different objects: weights `w_k` versus `w_k Z_k`; they differ iff `Z(theta)` varies over the validation posterior. In Pompe's terms the joint posterior allows feedback and is the target when module 2 is correct; the cut is the robust choice when it is not.
* **Magnitude: UNRESOLVED.** The only number is one dataset (n_val 300, n_e 30): mean 73.27 vs 73.79 (0.11 sd), sd 4.63 vs 4.59, theta-weight TV 0.117. I did not derive the asymptotic cut-versus-joint variance difference for this DGP (it needs the event-profile sensitivity of `log Z(theta)` to `theta`; analytic, not done). Heuristically it is first order only for `a = n_e/n_val` not small. **Not shown to be practically significant.**
* In this DGP the plug-in/catalogue noise (`rho` up to 0.5 at the repo's smallest design) and selection-model misspecification bias (0.8-1.6 sd) are each larger candidate effects than the one-dataset cut-joint gap. DEDUCED from the numbers; no cut-joint coverage evidence exists.

## 7. Does a genuine methodological gap remain?
**A narrow one, not demonstrated.** The strongest candidate remains: calibrated modular inference for `H0` when module 2 depends on a plug-in catalogue host law carrying design noise with heavy inverse-probability weights, including a PBMI-type third-stage correction, with theory beyond i.i.d. pairs. Against it: P is a corollary; the regime where `rho` matters conflicts with P's asymptotics and rests on finite-sample heavy-tail behaviour; PBMI, Liao-Zigler and Heng-Shen-Guo cover the building blocks; and misspecification, not catalogue noise, may be the larger issue. For: no direct hit found, a non-i.i.d. extension of Pompe's framework is a real (if technical) step, and Pompe name this direction as future work.

## 8. Recommendation: methods paper, benchmark/negative-result paper, or stop?
* **Methods paper: NO-GO now.** No theorem of independent depth, P is a corollary, the effect-size evidence is model-based and heavy-tail-fragile, and novelty is unchecked against unread literature.
* **Benchmark/negative-result paper: CONDITIONAL GO to a scoping step only**, not to execution. What it could honestly contain: the cut-versus-joint labelling finding, the explicit delta-method `rho` and its regime analysis, the misspecification-bias magnitudes, and the unmet conditions of Pompe-type theory for catalogue-indexed modules. Its value is as an expository/diagnostic contribution; a venue match is not assessed.
* **Stop** if the minimum evidence below is not obtained.
* This is a recommendation; the decision is yours. Gate A stays NO-GO in the record; this phase did not reverse it.

## 9. Minimum evidence required before the next phase (ordered, none involves manuscript drafting)
1. **Finish Pompe proofs** (Theorem 4/5 and C.3 outline) from the PDF and state precisely which steps break for catalogue-indexed module 2. No code.
2. **Complete the literature check** listed as not yet searched (Frazier-Nott, Carmona-Nicholls, Wang-Kim-Yang, Chen-Li-Wu appendix, full dark-siren incompleteness treatments). Decision rule: if any found work gives cut/PBMI coverage with plug-in selection weights from a reference sample, drop the methods-paper option.
3. **Analytic cut-versus-joint variance difference** for this DGP (no simulation), to decide whether the comparison matters at all.
4. **Exact finite-frame variance of the Hajek plug-in given `U`** (computable without simulation) to test whether the linearised `rho` at N = 1,200-12,000 is trustworthy given 17-170 galaxies at `z > 0.3`.
5. Only then, with explicit approval and a cost estimate: a pre-specified, small, replicated-catalogue pilot with a separate cut arm. Not requested now.

## 10. Verified, deduced, assumed, unresolved (summary)
* **Verified:** git facts; code facts (no cut arm); Pompe title/version/pages; assumption statements A.1-A.7, C.24-C.28 as quoted; finite-difference agreement of the delta-method derivatives (0.1-0.2%); information equality check.
* **Deduced:** `rho` formula and its regime scaling; fixed-catalogue offset; misspecification bias magnitudes (population limit).
* **Assumed:** correct specification, large-N linearisation, independence of catalogue and validation given `U`.
* **Unresolved:** proofs of Pompe results; uniformity over catalogues; heavy-tail validity of `rho`; cut-joint magnitude; completeness of the literature search; whether a later PDF supply from you differs from the file used.
