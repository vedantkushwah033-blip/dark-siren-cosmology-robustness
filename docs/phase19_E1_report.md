# Phase 19 — E1: exact deterministic regret study (matched marginals), robustness, novelty, decision

Branch `research/isba-discovery-q1-20261221`, continues `c9956492`. No Monte Carlo; no random numbers anywhere (Gauss–Legendre quadrature on π, exact sums over r and c). Files in `research/isba_discovery_q1/`: `E1_regret_surface.py` (+ `_output.txt`, `_results.json`), `E1_independent_check.py` (+ output), `E1_general_ordering_search.py` (+ output), `E1_summary_table.txt`. No human review; one AI review of Phase-17/18 claims only (not of E1).

## 1. Fix of the data-law mismatch (priority 1)
Phase 18 compared Q (joint model) with a neutral truth P\* whose c-marginal differed from Q's. In E1, **P\* has exactly the same marginals of π, r and c as Q**: c ~ m(c)=E_{π∼prior}Z_c(π) independent of (π,r). Since m is a π-mixture of negative binomials it is mixed Poisson, so Prop N makes P\* realisable with proper priors: N|π ~ Poisson(Λ/π), Λ ∼ mixture of Gamma(s,ρ/π). Q and P\* then differ **only in the coupling between c and (π,r)**. (Q(r,c)=P(r)E_fZ_c, P\*(r,c)=P(r)m(c).)

## 2. Exact results (48 configurations)
Grid: π∼Beta(a,b), (a,b)∈{(2,2),(1,1),(5,2)}; (s,ρ)∈{(1,.02),(2,.05),(5,.1),(20,.4)}; v∈{5,10,20,40}; truncation mass of both laws ≥0.999999 in every row. I = cutting regret under Q = I(π;C|R); J = regret of feeding back under P\* = E_P\*KL(f‖q).
- **J>I in all 48 rows; J/I ranges 1.66–33.8.** By prior: Beta(5,2) 1.66–3.60; Beta(2,2) 3.89–10.69; Beta(1,1) 10.0–33.8. J/I increases with v and with s in every prior group.
- Absolute size: I 0.005–0.47 nats, J 0.011–5.73 nats.
- **Robustness of tempering.** Minimax-η (over the two truths, η on a 0.05 grid): Beta(2,2) 0.15–0.25; Beta(1,1) 0.05–0.10; Beta(5,2) 0.30–0.40. **No universal optimal η**: it depends on the prior of π and on v, s. Fixed η=0.25 gives max regret 0.326 (vs 0.405 at η=0, 2.28 at η=1) for Beta(2,2) and 0.090 (0.181, 0.430) for Beta(5,2), but **0.994 for Beta(1,1), worse than η=0 (0.470)**. For an equal-weight mixture of truths (w=0.5) the optimal η is 0 (pure cut) in 16/48 rows (all Beta(1,1)); for w=0.9 it is positive in all rows.
- **Second-order criterion** η̂(w)=wV_Q/(wV_Q+(1−w)V_P), V_T=E_T Var_f(log Z): median relative error vs exact optimum 20%, 90th percentile 110% (155 interior cases). Not reliable at small v or flat priors; useful only as a rough guide when v is large and the prior informative.
- Regret under mixture truth uses a "regime-known" loss wA_Q(η)+(1−w)A_P(η); this is a modelling choice, not the regret against the Bayes-mixture oracle (limitation).

## 3. Mathematical findings
1. (Textbook) tempered regrets are Bregman divergences of Λ(η)=log E_f Z^η; both averaged regrets A_Q(η), A_P(η) are convex in η, so the w-weighted regret has a unique minimiser η*(w); by implicit differentiation η* is nondecreasing in w (elementary; follows from convexity, needs A_Q increasing/A_P increasing derivatives). No bound on η*.
2. **No universal ordering J≥I:** exhaustive deterministic grid of 3000 two-point-π configurations with Poisson feedback (E1_general_ordering_search) has 52 violations (largest I−J=0.0033 at p=(0.3,0.9), u=0.9, v=1, λ=(0.2,1)). So the J>I pattern is a property of the thinning/NB family, not a theorem. I found no proof even there; it is a numerical regularity in 48 rows.
3. Pointwise two-way unboundedness of KL(q‖f)/KL(f‖q) (Phase 18) stands.
4. No general bound or decision criterion beyond: choose η by minimising the (computable) weighted regret; this requires the same exact feedback sums.

## 4. Verification
Independent re-implementation (different quadrature — midpoint, 24 000 nodes; scipy.stats pmfs; mutual-information/Jensen formulas) on 5 configurations: I agrees to ≤1e-6; J agrees to ≤1e-6 for four, **3.4e-4** for Beta(1,1) rows. Convergence study (Beta(1,1), s=1, ρ=.02, v=5): GL 400/800/1600/3200 nodes give J=1.128360/1.128433/1.128452/1.128456; midpoint 3000…24000 give 1.125576…1.128097 (O(1/n) endpoint error, because log Z is singular as π→0 for small s). So the reported E1 numbers have quadrature error ≲3×10⁻⁵ (J), and the independent code's residual difference is its own discretisation error. Not independently verified by a human; code independence is partial (same model definition).

## 5. Literature audit relevant to E1
- Carmona & Nicholls, arXiv:2003.06804 (read on page, full main paper + supplement): η chosen by estimated elpd (cross-validation/WAIC, §4.3–4.4); explicitly no formal optimality theorem for η; no regret, mutual-information or exponential-family-path interpretation; simulations: η* neither 0 nor 1 in 36% of datasets. So an *exact-regret rationale* for tempering is not in that paper.
- Frazier & Nott arXiv:2301.10911 (0–100k of 184,702 characters): asymptotic local-misspecification risk; no finite-sample regret theory or MI criterion seen.
- **Cohen & Fausti, arXiv:2309.02413 (read through Theorem 5.1 / Corollary 5.2.1, 0–100k of 122,465 characters): ½‖μ−ν‖_TV=sup_A|μ(A)−ν(A)| ≤ tanh(H(μ,ν)/4), stated sharp; H finite iff the measures are comparable.** For ν=fZ/E_fZ, H=log(sup Z/inf Z), so **Lemma TV of Phase 17 is exactly this corollary — not novel.**
- Tempered posterior as exponential family in η: textbook (Bregman/exponential-family KL; power-posterior/thermodynamic-integration literature).
- Not obtained: Kahn 1987; York & Madigan 1992; Berger–Bernardo–Sun 2012; Dawid–Stone–Zidek 1973 body; Link 2014 Reply; Mecke 1968; rest of Cohen–Fausti; proofs in Frazier–Nott; Liu–Goudie; Moss–Rousseau.

## 6. Novelty assessment
Nothing in E1 is a theorem. The **empirical regularity** (cutting is a cheap insurance when the second module's coupling is wrong; asymmetry J/I grows with validation size and with prior flatness; no robust η) is specific to one count-model family and one neutral-truth construction; it is not a general result, is not tied to real data, and cannot be called a discovery without a principled misspecification model. Known elements: Bregman structure, TV bound, elpd-based η selection. **No substantial original result.**

## 7. Limitations
Single model family (thinning with NB feedback), a single misspecification direction (loss of c–π coupling), mixture-truth loss is a convention, 3 priors × 4 feedback strengths × 4 v, quadrature not exact, AI-only review, no real data.

## 8. Decision and next step
**NO-GO — recommend closing the project as a research-paper effort.** Deliverable value that remains: the verification package and a short teaching-style note (cut vs joint depends on prior dependence; asymmetry of regrets). If you still want to continue, the only experiment with a chance of changing the verdict is **E1b (deterministic, no Monte Carlo)**: replace the "neutral truth" by a one-parameter family of *partially coupled* truths with matched marginals (e.g. Z^t-tilts renormalised through Prop N-type constructions) and test whether J/I and η* are governed by a single computable statistic of log Z. I estimate ≤1 session; success probability is low (<15%) and, even if a clean statistic is found, a human modular-inference expert is needed to judge novelty.

## 9. What is needed from you
Papers (in order): Kahn 1987; York & Madigan 1992; Berger–Bernardo–Sun 2012; Dawid–Stone–Zidek 1973; Link 2014 Reply; Mecke 1968 (Satz 4.2) and Kella & Löpker 2022 full; Cohen & Fausti (rest); Frazier & Nott proofs; Liu & Goudie; Moss & Rousseau. People: one Bayesian statistician active in cut/semi-modular inference to judge whether the regret asymmetry and the η-selection angle are new or known. Approvals: E1b only if you want it; no Monte Carlo is recommended now.
