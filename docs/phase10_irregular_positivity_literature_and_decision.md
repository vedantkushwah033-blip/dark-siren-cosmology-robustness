# Phase 10 — reading-only investigation of the irregular-positivity regime; final recommendation (2026-12-19)

New file only. No simulation, no code, no manuscript, no novelty claim. Gate A NO-GO preserved. Labels: VERIFIED (extracted from the source text as returned by the tools), DERIVED (my calculation), SUPPORTED BY LITERATURE, CONJECTURAL, UNRESOLVED, NOT ESTABLISHED.

## 0. Reading status — what "read" means here

Your PDFs for these sources were not supplied; I reached them through web fetch tools that return **model-written extractions of the page text, not verbatim PDFs and without page numbers**. Statements below marked VERIFIED are extractions I rely on but could not check against the PDF; theorem and section numbers are as the extractions give them. Exact status:

| Source | Reached | Not reached |
|---|---|---|
| Ma & Wang, "Robust inference using inverse probability weighting", JASA 115(532):1851–1860 (2020); arXiv:1810.11397 (first names not confirmed) | main text extraction (Sec. 2–3, Thms 1–4, Lemma 2, Assumptions 1–4) | Supplementary Material (ATT, general estimating equations, simulations) and proofs |
| Khan & Tamer, "Irregular Identification, Support Conditions, and Inverse Weight Estimation", Econometrica 78(6):2021–2042 (Nov 2010), doi 10.3982/ECTA7372 | **abstract-level only** (garbled; exponent of the slow rate missing) | **all theorems, assumptions, proofs; whether trimming is treated** |
| Crump, Hotz, Imbens, Mitnik, "Dealing with limited overlap in estimation of average treatment effects", Biometrika 96(1):187–199 (2009) | extraction of a **working-paper version** (IZA 2006 conference file) | the published version; the appendix after Lemma B.7 |
| Ray & van der Vaart, "Semiparametric Bayesian causal inference", Ann. Statist. 48(5) (2020), doi 10.1214/19-AOS1919, arXiv:1808.04246 | first ≈100k of 154.8k chars: Sec. 1–3, Thms 1–3, Cors 1–2 | proofs/appendices beyond that |
| Ritov, Bickel, Gamst, Kleijn, "The Bayesian Analysis of Complex, High-Dimensional Models: Can It Be CODA?", Statist. Sci. 29(4) (2014), doi 10.1214/14-STS483, arXiv:1203.5471 | ≈100k of 102k chars (essentially all) | n/a |
| Moss & Rousseau, EJS 18(1):1815–1886 (2024), doi 10.1214/23-EJS2201, arXiv:2203.06081 | main text (earlier, first ≈100k), Supplement S2 chars ≈100k–200k (Thm S2.7, end of Thm 6 argument), landing page | last ≈28k chars of the fetched copy (page length reported inconsistently, 228k vs 267k); proof of Thm 5 not seen |
| Das, Kennedy, Jewell, arXiv:2104.14091 | chars 0–100k earlier, 100k–129k now (Thm 4 proof sketch, appendices) | the formal statement of Thm 4 (cut off in the fragment); proofs of Thms 2–3 in detail |

## 1. Covariate availability (your clarification; repository evidence)

| Category | Repository status |
|---|---|
| (1) Covariates observed for **sampled/validated** units | **Established** in the coded pipeline: catalogue redshifts z_i for i∈C, and validation pairs (z,R) for every validated unit including R=0 units (docs/11 §1 "Observed"). Gate 8: validation stratum counts n_k, a_k, c_k observed (docs/17 §1). The validated R=0 units are the only "unseen" units whose covariates are seen, and they are a *sample*. |
| (2) Covariates observed for **all frame units** | **Not established.** The coded frame is latent; Gate 7 treated known stratum sizes only as a degenerate baseline (BMC-031); Gate 8 has unknown stratum sizes. I do not assume it. |
| (3) Covariates **unavailable for unseen units** | **Established for the coded pipeline and Gate 8**; for any intended application it remains an assumption you must confirm. |

Consequence (DERIVED): in setting (3) the unseen total can only be estimated through weights (1−π)/π, which is non-orthogonal in π, so propagating selection-model uncertainty is first order and the S–S/BLY orthogonality route does not remove it. My Phase 9 "orthogonality dichotomy" is therefore a conditional remark about setting (2), which the repository does not establish; it does not change the analysis for (3). The validation sample also supplies information on the covariate law f (V-b), which is what the integral in V_c is taken against.

## 2. Source-by-source: assumptions, estimand, positivity, rates

**Ma & Wang (2020) — the key source (frequentist, i.i.d.).**
* Estimand: θ0 = E[DY/e(X)] = E[μ1(e(X))], the population mean of Y when Y is observed only if D=1 (missing data / one potential-outcome mean); extensions (ATT, estimating equations) only in the unseen supplement.
* Positivity: **not bounded away from zero.** Assumption 1: P[e(X)≤tx]/P[e(X)≤t]→x^{γ0−1} as t↓0, γ0>1 (regular variation); Assumption 2: moment bounds on Y given e(X)=x near 0 and convergence of the law of Y as x↓0.
* Thm 1: γ0≥2 ⇒ √n-Gaussian; γ0<2, no or light trimming (b_n a_n→t<∞) ⇒ non-Gaussian infinitely divisible (Lévy-stable untrimmed), asymmetric, rate n/a_n with a_n≈n^{1/γ0} under a polynomial tail; heavy trimming (b_n a_n→∞) ⇒ Gaussian.
* Lemma 2 (γ0<2): bias ≈ −μ1(0)P[e≤b_n]; variance ≈ μ2(0)n⁻¹E[e⁻¹1{e≥b_n}]. Sec. 3.1: MSE-optimal b_n† solves b P[e≤b]=μ2(0)/(2nμ1(0)²). Thm 2: data-driven threshold keeps Thm 1.
* Sec. 3.2/Thm 3: bias correction by local-polynomial **extrapolation** of E[Y|e(X)] to e→0 (needs μ1 smooth, n h^{2p+3}P[e≤h]≍1); "may be infeasible when Assumption 1 fails, since it requires extrapolation".
* Sec. 3.3/Thm 4: subsampling (m→∞, m/n→0) interval for the **untrimmed** θ0, **first-order validity only**, no finite-sample bound; m=n/log n from simulations.
* Estimated propensity (Sec. 2.3): **parametric**, √n-linear π̂ (Assumption 3); Prop. 1: estimation changes the asymptotic variance only if V[DY/e]<∞, otherwise negligible; Assumption 4: c_n b_n P[e≤b_n]→0 (logit/probit: c_n=log²n). "Nonparametric first-step estimation is not covered."
* No Bayesian content; no finite-population target; propensity estimated from the same n, not from an independent sample of different size.

**Khan & Tamer (2010).** Abstract-level (VERIFIED): when weights must be arbitrarily large for point identification, the parameter is point-identified but not estimable at √n; the rate depends on relative tail conditions; identification needs variables with arbitrarily small-probability support. Nothing about trimming, estimands or theorems could be extracted. **NOT READ in substance.**

**Crump–Hotz–Imbens–Mitnik (2009, working-paper text).** Assumption 3.2 overlap c≤e(x)≤1−c. Variance depends on e through 1/(e(1−e)) (σ²E[1/(e(1−e))]); Cor. 5.1: α=0 if sup 1/(e(1−e))≤2E[1/(e(1−e))], else α solves 1/(α(1−α))=2E[1/(e(1−e)) | 1/(e(1−e))≤1/(α(1−α))]; [0.1,0.9] is a numerical finding, not a theorem. **Inference is for the trimmed estimand** (OSATE τ_{S,A*}, Thm 6.1) — "no theorem giving inference for the untrimmed sample ATE". It changes the estimand rather than quantifying coverage for the original one.

**Ray & van der Vaart (2020, Bayesian).** Estimand: E Y with Y observed only if R=1, MAR given Z; parameterised by (a=1/P(R=1|Z), b, F). **Assumption: 1/a0, b0 bounded away from 0 and 1, f0 bounded away from 0, ∞**; ‖â_n‖_∞=O_P(1); truncation of 1/â_n recommended in practice. Propensity-dependent prior b=Ψ(W+λâ_n(z)) with **â_n a point estimate from independent data** (a degenerate prior on a). Thm 2: ‖â_n−a0‖₂=O_P(ρ_n), sup‖b−b0‖≤ε_n^b, nσ_n²→∞, √nρ_nε_n^b→0 ⇒ BvM/credible sets are asymptotic confidence regions. Cor. 2 (GP): β∧β̄>d/2 and rate conditions. Authors: "single robustness", double robustness unclear. **No cut or feedback posterior, no posterior for the propensity, no weak overlap.** (Remark 2: plugging in F_n without randomising F underestimates variance — concerns F.)

**Ritov–Bickel–Gamst–Kleijn (2014).** Missing-data example (Sec. 2): X uniform on [0,1]^d, selection g(X)=E(R|X) **known** and >0 a.e., target E(Y). HT is √n-normal if g is bounded below. With g unknown and a type I prior (not depending on g), the posterior uses only R=1 data and θ has no consistent estimator without smoothness of β or g; a rough-g counterexample (5/8 vs 1/2). Type II prior tailored to g reproduces HT up to O_P(n^{-1/2}) but fails for other functionals (E(Y|g(X)>a), E(β′β)). Thm 4.3: every Bayes estimator fails √n-consistency for some linear functional on some (g,β); Thm 4.4 for "honestly nonparametric" priors with 1/2<α<3/4; Thm 7.1 Doob-type. Message: a posterior with a fixed prior can be badly miscalibrated for some functionals in nonparametric missing-data problems; failure is from smoothness, not positivity alone.

**Moss–Rousseau (2024).** Thm S2.7: general cut contraction with Π₂(·|ϑ) allowed to depend on the first-stage parameter; conditions S2.35 (prior mass/KL), S2.36 (sieve, tests); conclusion Π_cut(B^c(K_nε_n))=o_P(1) with nε_n²→∞. BvM only for the first-stage Q (Thms 3, 5, total variation). Second-stage: contraction (Thm 6, needs nε_n³→0), **no BvM or coverage for second-stage functionals**. Positivity q̄=min Q*_ij>0 enters constants 4/q̄², 16/q̄² and the forgetting rate ρ=(1−2q̄)/(1−q̄); no q̄→0 theory.

**Das–Kennedy–Jewell.** Coverage error n^{(1−4β)/2}+n^{-1/2} for the CI n̂±zτ̂√n̂ of the fixed total n (conditioning on the training sample; Berry–Esseen), requires ψ≥ε>0 and E|R̂₂|≲n^{-2β}; constants involve 1/(nψ) and ψ^{-3/2}; no ε→0 treatment; no Bayesian content; finite/super-population framing not made explicit.

## 3. Does an existing result already give trimming rate and coverage for weighted totals?

**Frequentist iid superpopulation: yes, essentially (Ma–Wang).** My Phase 9 heuristic coincides with it (DERIVED check): if π(x)≍|x−x0|^a with f>0, then P[π≤t]≍t^{d/a}, i.e. γ0=1+d/a; γ0≥2 ⇔ a≤d (my finite-variance threshold). Ma–Wang's MSE-optimal b†≍n^{−1/γ0}=n^{−a/(a+d)}, and their bias ≍P[e≤b†]≍n^{−d/(a+d)}: identical to my t≍v^{−a/(a+d)} and width ≍N v^{−d/(a+d)} with n↔v. They also supply a bias correction (extrapolation) and a subsampling interval for the *untrimmed* parameter. **So the trimming rate and first-order coverage are not new in the frequentist iid case.** My earlier 'worst-case bias bound' is more pessimistic than their extrapolation assumption; this is the same dichotomy (assume smooth extrapolation vs partial identification).
**Finite-population vs superpopulation target (DERIVED):** Var(Ȳ_N)=Var(Y)/n, negligible compared with the irregular-rate error (a_n/n)² when γ0<2, so the distinction between ΣY_i and nE[Y] does not change the irregular-regime limit; it matters only for γ0≥2.

**Not established by any source read:**
(a) Bayesian cut-posterior credible-set calibration in this regime (no Bayesian source treats γ0<2; Ray–vdV/BLY assume bounded overlap; Moss–Rousseau second-stage coverage is absent).
(b) **Two-sample structure** with the selection function learned from an independent validation sample of size v≠N (Ma–Wang: propensity from the same n, parametric; Ray–vdV: point estimate from independent data but bounded overlap). DERIVED: the validation-noise variance (N²/v)∫_{π>t}(1−π)/π f exceeds the design noise N∫_{π>t}(1−π)/π f by the factor N/v, so when v≪N the validation term **dominates** — unlike Ma–Wang Prop. 1 where estimation is negligible when V[DY/e]=∞. The trimming level must then be set by v, not N. This is the one structural difference I can point to; it is a modification of known theory, not a new mechanism.
(c) Non-parametric π (explicitly excluded by Ma–Wang; Ritov et al. show type I nonparametric priors can fail).
(d) Finite-population unseen total with Bernoulli retention and a catalogue-count design (no source).
(e) Cut vs joint behaviour (scale-invariant priors: identical by Prop. 7; proper priors: O(s/v)).

## 4. Where a Bayesian statement could actually be new, and why that is doubtful
* **Parametric selection model (e.g. logistic):** the tail of π is fixed by the model, so the posterior extrapolates automatically; the problem is *regular* but model-dependent (weights e^{−x′β} heavy-tailed; Ma–Wang Remark 2: c_n=log²n). Calibration holds iff the model is right (phase7 M5). No new Bayesian theory needed beyond Pompe/Chen–Li–Wu-type results plus heavy-tailed weights.
* **Non-parametric prior (GP/BART) on π:** the interesting case, and exactly where Ritov et al. warn that fixed priors can fail for some functionals. A calibration theorem would require posterior contraction in the weighted norm ‖·‖_{L²((1−π)f)} in the low-π region (phase8 T4) plus a non-Gaussian limit law; a negative/impossibility statement is at least as plausible as a positive one. CONJECTURAL, UNRESOLVED; no source I read treats it; technically very heavy; feasibility for an undergraduate-led project very low.

## 5. Definitive recommendation

**Recommendation: A — stop the theorem project** (as an original-theory paper). 

Evidence:
1. The trimming-rate, bias-variance trade-off, non-Gaussian limit and a first-order-valid interval for the weighted mean under regularly varying propensity tails already exist (Ma–Wang Thm 1, Lemma 2, Sec. 3.1–3.3, Thm 4), with the same exponents I derived independently (γ0=1+d/a, b†≍n^{-1/γ0}). Khan–Tamer (abstract-level) establish the non-√n phenomenon earlier. Crump et al. address the same problem by changing the estimand.
2. The strong-positivity regime is a combination of Pompe-type cut asymptotics, Ray–vdV/BLY-type BvM machinery and Chen–Li–Wu variances; none of the sources contradicts that it is incremental.
3. The surviving gap is the intersection {Bayesian cut posterior} × {selection function from an independent validation sample of size v≪N} × {non-parametric or heavy-tail π} × {finite-population unseen total}. Each factor alone has a template (above); the only structural novelty I can identify is the N/v domination of the validation term, which is a rescaling of known results. For the non-parametric Bayesian case, Ritov et al. indicate that an impossibility-type outcome is likely, which would not be a constructive methods theorem and is far beyond a scoped undergraduate project.
4. The repository does not define or implement the proposal's outcome estimand (Ȳ_N, T_N, R_N), and covariate availability for all frame units is not established; building a theorem on an undefined estimand would be premature.
5. Remaining unread: Khan–Tamer in substance and the published Crump et al.; these could only strengthen the conclusion that the frequentist side is settled, not open a Bayesian gap.

**Why not B or C.** B (incremental methodological contribution) is *possible* — e.g. a two-sample extension of Ma–Wang's trimming/extrapolation inference with a posterior-predictive implementation — but your stated priority is genuine originality, and that would be an extension, not a contribution to Bayesian theory. C (continue investigating a potentially original Bayesian irregular-positivity result) is not supported by any evidence that an open, tractable, positive result exists; it would require supervised expertise in nonparametric Bayes asymptotics and the Khan–Tamer/Ma–Wang/Ritov machinery.

**What would change this decision (reopening criterion for C):** a precisely stated Bayesian target — e.g. "uniform calibration of GP-prior cut credible sets for Σ_C(1−π)/π·m under π(x)≍|x−x0|^a, a>d, v≪N" — together with (i) the Khan–Tamer full text showing no Bayesian/impossibility statement, (ii) a supervisor with Bayesian-asymptotics expertise, and (iii) your decision on the estimand and setting (3).

**What remains valuable (not a theorem project):** the expository benchmark note — exact Track A results, Prop. 7, the variance decomposition, the V_c consistency check, the heavy-tail table, the Neyman allocation, and the explanation (Sabbagh–Stephens, Ma–Wang Prop. 1, Ritov et al.) of when plug-in/cut/propagation matter. No novelty claim.

## New file
`docs/phase10_irregular_positivity_literature_and_decision.md` (nothing existing modified).
