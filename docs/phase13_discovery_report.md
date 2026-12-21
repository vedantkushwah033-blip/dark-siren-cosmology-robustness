# Phase 13: discovery attempt on feedback and calibration in modular Bayesian inference (21 Dec 2026)

Branch `research/isba-discovery-20261220`, created from `54255862` (isolated; `main` = `c0b2e83f` untouched). New files only: this report, `research/isba_discovery/verify_feedback_theory.py` and its output/JSON. No simulation, no Monte Carlo, no manuscript. Labels: PROVED (proof below, by the author team, **no independent human check**), VERIFIED-NUM (deterministic computation, double precision), HEURISTIC, CONJECTURE, KNOWN (found in a source I accessed), UNVERIFIED-NOVELTY. Access levels: FULL / PARTIAL / EXTRACT (WebFetch model-written extraction, text partly truncated) / LISTING / RECALLED.

**Verdict in one line: I found several exact, correct statements, all elementary; none is shown to be new, none is general or deep enough to carry an ISBA paper. I do not recommend drafting a manuscript.** Details and the reasoning follow.

## 1. Setting and the baseline identity (KNOWN)

Two modules, shared parameter φ, module-2 nuisance θ. Joint posterior π(φ,θ|y) ∝ π(φ)p(y1|φ)·π(θ|φ)p(y2|φ,θ). Let Z_{y2}(φ) = ∫p(y2|φ,θ)π(θ|φ)dθ (the feedback term). Joint φ-marginal ∝ π(φ|y1)Z_{y2}(φ); cut = joint / Z_{y2}(φ), so cut φ-marginal = π(φ|y1).
**KNOWN:** Pompe & Jacob arXiv:2110.11149v4 eqs. (2)–(5), Sec. 1.1 (PARTIAL: I read this section and the setup from the supplied PDF text this session; Lemmas 3–4 and appendices remain unread): "π_cut ∝ π(θ1|x1)π(θ2|θ1,x1,x2) ∝ π(θ1,θ2|x1,x2)/π(x2|θ1)". Hence **cut = joint on the φ-marginal iff Z_{y2}(φ) is constant on supp π(φ|y1)**. This is the textbook characterisation (Plummer 2015; Jacob et al. 2017; Pompe & Jacob); it is not new and I claim nothing for it.

## 2. Candidate statements (hand-derived this session)

### T1 — the separable-feedback family (PROVED; VERIFIED-NUM; UNVERIFIED-NOVELTY)
Model (Track A thinning): N ~ p(N), c | N,π ~ Bin(N,π), unseen u = N−c. q_c(π) := Σ_{N≥c} p(N)C(N,c)π^c(1−π)^{N−c} (the feedback term of the catalogue count on π).
**Statement.** Let p ≥ 0 on N ≥ 1 with q_c finite on (0,1) and q_1, q_2 not identically 0. Then q_c(π) = h(π)m_c for c = 1 and 2 (separable in π and c) **iff** p(N) = B·Γ(N+κ)/N! for some κ > −1, B > 0 (N ≥ 1); and then for all c ≥ 1: q_c(π) = B·Γ(c+κ)/c! · π^{−κ}. (κ = 0 is p(N) = B/N, the scale-invariant prior; κ = 1 is the flat prior; Γ(N+κ)/N! ~ N^{κ−1}.) The degenerate point mass at N=1 (ρ=0 case below) is excluded by q_2 ≢ 0.
**Proof.** Put x = 1−π, P(x) = Σ_{N≥1}p(N)x^N, a power series with radius ≥ 1 (q_c finite on (0,1)). Then q_c = π^c P^{(c)}(x)/c!. Separability for c=1,2 gives (π P''(x)/2)/P'(x) = m_2/m_1, i.e. (1−x)P'' = ϱP' with ϱ = 2m_2/m_1, so P'(x) = B(1−x)^{−ϱ}. Expanding, Np(N) = B(ϱ)_{N−1}/(N−1)!, i.e. p(N) = B Γ(N−1+ϱ)/(Γ(ϱ)N!). Non-negativity for all N requires ϱ > 0 (ϱ = 0 gives P' ≡ B, a point mass at N=1, excluded; ϱ < 0 changes sign). Put κ = ϱ−1 > −1. Conversely, for p_κ: Σ_{N≥c}Γ(N+κ)/(c!(N−c)!) x^{N−c} = Γ(c+κ)/c! · Σ_m (c+κ)_m x^m/m! = Γ(c+κ)/c! (1−x)^{−c−κ}, so q_c = Γ(c+κ)/c! · π^{−κ}. □
**Check:** V1 (72 cases, κ ∈ {−½,0,½,1,2,7/2}, c ∈ {1,2,3,5}, 3 values of π): max relative error 6.0e−15; exact-Fraction identity C(c+m−1,m)/C(c+m,c) = c/(c+m) for c<30, m<60; exact partial-sum check of q_c = 1/π for the flat prior. V2: for Poisson(30) and proper NegBin(s=2,ρ=0.05) priors, q_2/q_1 = (3.0, 7.5, 12.0) and (1.2, 1.364, 1.412) at π = (0.2, 0.5, 0.8): not separable, as predicted.
**Relation to the repository.** docs/02 Thm 2 already gives p(π|c,r) ∝ Beta·π^c(ρ+π)^{−(s+c)} for N|λ~Poisson, λ~Gamma(s,ρ). At ρ = 0 this is π^{−s}: p_κ **is** the ρ→0 (power-prior λ^{κ−1}) member. T1's only addition is uniqueness over **all** priors on N and the extension to κ ∈ (−1,0]. Prop. 7 (`phase11` D1) is the κ=0 case. **Honest size: a lemma.**

### Corollary C-Bayes (PROVED; VERIFIED-NUM V3, V4)
For p = p_κ, any π-prior π0, validation r ~ Bin(v,π): for **every** observed c ≥ 1, the cut posterior of (π,u) under π0 equals the **ordinary joint posterior under the data-independent prior π0(π)π^{κ}** (u|c,π ~ NegBin(c+κ, π) in both). Reason: joint π-marginal ∝ π0·Bin(r)·π^{−κ}, so shifting the prior by π^{κ} cancels the feedback; the conditionals of u coincide. Interpretation: feedback = κ pseudo-successes (κ=1, flat N prior: "one fewer pseudo-success", docs/18 §4). V3 (K=1 Gate-8 model, flat N, 4 data sets, N-grid to 4·10^5): max |cut − joint(Beta(α+1,β))| = 5.8e−16 versus ≥ 2.4e−3 against the unshifted joint. V4 (Track A type, κ ∈ {−½,½,1,2}, 4 data sets, u-grid to 2·10^6): max difference 3.3e−16 versus ≥ 4.2e−3. Needs α+κ > 0 (and for κ<0 the shifted prior π0π^κ must remain integrable).

### T2 — Bayes-representability of a cut is essentially impossible when module 2 has a proper predictive (PROVED; elementary; UNVERIFIED-NOVELTY)
**Statement.** Suppose π(θ|φ) is proper and module 2's likelihood does not depend on y1, so Z_{y2}(φ) is a probability mass/density on the sample space 𝒴₂ for every φ. Then the following are equivalent: (a) there is a data-independent prior π̃(φ) such that, for all y2 ∈ 𝒴₂ (and a fixed y1), the cut posterior equals the joint posterior under π̃(φ)π(θ|φ); (b) Z_{y2}(φ) = h(φ)m(y2) (separable); (c) Z_{y2}(φ) is free of φ, i.e. cut = joint for all data.
**Proof.** (a)⇔(b): cut φ-marginal ∝ π(φ)p(y1|φ); joint under π̃ ∝ π̃(φ)p(y1|φ)Z_{y2}(φ); equality for all y2 forces π̃Z_{y2}/π independent of φ, i.e. Z_{y2}(φ) = h(φ)m(y2); the converse takes π̃ = π/h. (b)⇒(c): ∫Z_{y2}(φ)dy2 = 1 for every φ gives h(φ)∫m = 1, so ∫m ∈ (0,∞) and h is constant. □
**Consequence.** The "pseudo-success" equivalences of C-Bayes exist only because p_κ (κ≥0) is **improper** (the predictive of c is not normalisable) or, for κ<0, because the analyst conditions on c ≥ 1 (the event c=0 breaks separability: q_0 = P(1−π) is not separable). With any proper prior on N and c=0 possible, no fixed prior change reproduces the cut. This is the exact version of the folk statement "the cut is not a Bayes posterior"; I did not find that exact iff in the (partly truncated) extractions of Liu & Goudie arXiv:2211.03274 or arXiv:2301.10911 (see §3), but absence from truncated extractions is not evidence of absence.

### T3 — the log-score price of cutting equals a conditional mutual information (PROVED; elementary)
Under the model's prior predictive, E[log π(φ|y1,y2) − log π(φ|y1)] = E KL(joint φ-marginal ‖ cut φ-marginal) = **I(φ; Y2 | Y1)**, and it is 0 iff cut = joint a.s. This is the standard chain-rule identity for expected information gain. It says nothing about frequentist calibration.
**V5 (exact summation, proper model: π~Beta(2,2), N~Poisson(λ), λ~Gamma(s,ρ)):** I(π;c|r) in nats, v = 5/10/20/40: s=2, ρ=0.05: 0.1088/0.0767/0.0490/0.0289; s=5, ρ=0.1: 0.2124/0.1523/0.0989/0.0590. (Truncated at c<150; quadrature tolerance 1e−10; not a convergence study.)

### C2 — Gaussian-channel heuristic for the price of cutting (HEURISTIC; **not confirmed**)
Heuristic: I(φ;Y2|Y1) ≈ ½ log(1 + I_cat/I_val) with I_cat = s/(π(π+ρ)) (docs/phase7 D2) and I_val = v/(π(1−π)), evaluated at π = 0.5 only. Ratio exact/heuristic: s=2: 0.70, 0.92, 1.13, 1.30; s=5: 0.70, 0.87, 1.05, 1.19 for v = 5,10,20,40. The ratio **drifts upward with v**, so the heuristic is not supported asymptotically by these points (the decay of I is slower than the heuristic's; v·I increases from 0.54 to 1.15 and 1.06 to 2.36). Consequently the Phase 7 statement D2 "feedback relative size O(s/v)" is **not** confirmed by this exact computation in the range tested and should stay HEURISTIC. Not studied: larger v, prior-averaging of π, the role of the boundary region.

## 3. Prior-art audit for T1–T3

| Source | Access | What it establishes (as I could see) | Bearing |
|---|---|---|---|
| Pompe & Jacob arXiv:2110.11149v4, eqs. (2)–(5) | PARTIAL (full PDF text supplied; Sec. 1.1–2.1 read) | cut = joint/π(x2\|θ1); feedback term; cut and joint may concentrate on different regions | §1 baseline is KNOWN |
| Plummer, Stat. Comput. (2015), doi 10.1007/s11222-014-9503-z; Liu, Bayarri & Berger, Bayesian Anal. 4(1) (2009), doi 10.1214/09-BA404 | LISTING / earlier project reading | definition of cut; cited by Pompe for the same definition | baseline |
| Liu & Goudie, arXiv:2211.03274 (title and authors per Pompe's reference list) | EXTRACT, chars 0–100k of 138k | unordered modules ⇒ cut = standard posterior when Ψ_{A∩B}=∅ (sufficient condition, Sec. 2.3.3); KL justification of the cut (Thm 2); no general iff, no "not representable" statement seen | partial overlap with T2 only in spirit |
| arXiv:2301.10911, "Posterior risk of modular and semi-modular Bayesian inference" (authors not verified) | EXTRACT, chars 0–100k of 185k | cut posterior has (weakly) larger variability than full (Lemma 2); calls cut a generalised posterior; no equality characterisation, no mutual-information statement seen | T3 not found there |
| arXiv:1611.02403 "Examining posterior propriety in the Bayesian analysis of capture-recapture models" (authors not verified) | EXTRACT, full | priors ∝1 vs ∝1/N for N; Theorem 1 propriety iff conditions (uniform: n.−M_{K+1}+a>1; scale: >0); no claim that the 1/N prior makes the count ancillary/the π-posterior independent of c | T1's κ=0 case not stated there per the extract |
| Link (2013) Ecology + Comment + [Reply](https://pubs.usgs.gov/publication/70143163); Raftery (1988); Royle | LISTING / RECALLED | priors for binomial N (uniform vs scale) | **must be read**; T1 may be folklore there |
| Rivest & Yauck arXiv:2307.11705 | ABSTRACT (earlier) | Bayesian two-source Petersen, Waring prior | closest for K=1; unread |

Nothing I accessed states T1, T2 or the C-Bayes equivalence. The sources I could not read (Link, Raftery, Royle, Liu–Bayarri–Berger full text, the rest of 2211.03274 and 2301.10911, Pompe Lemmas 3–4) are exactly where these could sit. **A negative result from extractions is not a novelty finding.**

## 4. Adversarial review (trying to reject)

1. **Baseline is known** (Pompe eqs. 2–5). Agreed; nothing claimed.
2. **T1 is the ρ→0 Gamma–Poisson case already implied by docs/02 Thm 2.** Agreed; only uniqueness over arbitrary N-priors and κ∈(−1,0] is added. That is a lemma.
3. **T2's proof is one line** (a probability density integrates to 1). Agreed. Its content is conceptual, not technical.
4. **T3 is the chain rule for mutual information.** Agreed.
5. **Toy model.** T1/C-Bayes depend on binomial thinning of a single count; no covariates, outcomes, or non-conjugate modules. Generality is the main gap versus the mission ("general enough to matter beyond one toy model"). A general-module version of T1 (which module-2 likelihood families admit separable feedback?) is **not attempted**; it is the natural next question but needs exponential-family/ODE machinery and may be trivial or may fail.
6. **Improper priors.** C-Bayes uses improper N-priors (κ≥0); posterior propriety holds only when the data suffice (docs/21: flat prior needs a≥1 for the joint, but the cut is proper for all a). I did not re-derive propriety here.
7. **κ<0 subtlety.** Representability holds only on {c≥1}; stated.
8. **No calibration theorem.** None of T1–T3 says anything about frequentist coverage or about when cutting improves reliability (mission Phase 2 questions 1, 4, 5). C2's failure leaves the quantitative question open.
9. **Check strength.** V1–V4 are deterministic double-precision and exact-Fraction checks of identities that also follow from algebra; they do not test the novelty. V5 is one computation, truncated, not independently re-implemented.
10. **Independence.** Everything here is by the same author team; no independent human or separate-agent review was performed in this phase.

## 5. Where this leaves the mission

- **Established this phase:** T1, C-Bayes, T2, T3 (elementary, correct as far as my checks go; novelty UNVERIFIED; lemma-level). C2 is a heuristic that numerics do **not** confirm.
- **Not achieved:** a general, non-toy, non-elementary theorem; a calibration result; a novelty-cleared claim. Mission Phases 5–7 (manuscript, supplement, submission-readiness) are **not started on purpose**: the rule "do not force a theorem where only a proposition is justified" applies, and a manuscript built on T1–T3 would be a note, not an internationally significant paper.
- **Submission-readiness decision: NOT READY for an ISBA research venue; no original, rigorous, generalisable contribution has been established.**
- **Most promising continuation (research questions, not results):** (i) a general characterisation of which module-2 likelihood families admit separable feedback Z_{y2}(φ)=h(φ)m(y2) and the resulting "cut ≡ Bayes under a shifted prior" dictionary (generalising T1 beyond binomial thinning; also tests whether T2 is a genuine impossibility theorem in a non-toy class); (ii) the asymptotics of I(φ;Y2|Y1) as the price of modularity, where C2's failure indicates the correct constant/rate is not the naive one — a clean theorem there would connect to Clarke–Barron-type information expansions (RECALLED, unread) and to decision-relevant calibration; (iii) the overlapping-module (same-frame validation) cut asymptotics (gap G3). Each needs the unread literature and, for (i)/(ii), a supervisor.
- **Needed from the owner to continue:** PDFs of Link (2013) + Comment/Reply, Raftery (1988), Liu–Bayarri–Berger (2009), the remainder of 2211.03274 / 2301.10911, Clarke–Barron (1990) if (ii) is chosen; a decision on which of (i)–(iii); a qualified human reviewer; approval for any computation beyond deterministic exact checks.

## 6. Claims register (every mathematical claim, status)

| ID | Claim | Status | Check |
|---|---|---|---|
| K0 | cut = joint iff feedback term constant on supp | KNOWN | Pompe eqs. (2)–(5) read |
| T1 | separable-feedback ⇔ p(N) ∝ Γ(N+κ)/N!, κ>−1; q_c = Γ(c+κ)/c! π^{−κ} | PROVED; UNVERIFIED-NOVELTY | V1, V1x, V2 |
| C-Bayes | cut = Bayes under prior π0π^κ for all c≥1 | PROVED | V3, V4 |
| T2 | proper module-2 predictive ⇒ Bayes-representable cut iff cut=joint | PROVED (one line) | none needed; sanity via C-Bayes κ>0 improper, κ<0 restricted to c≥1 |
| T3 | expected log-score price = I(φ;Y2\|Y1) | PROVED (standard) | V5 values only |
| C2 | I ≈ ½log(1+I_cat/I_val) | HEURISTIC; **not supported** (ratio 0.70→1.30) | V5 |
| D2 (Phase 7) | feedback relative size O(s/v) | HEURISTIC; not confirmed by V5 | V5 |
| — | any frequentist calibration theorem | NOT ESTABLISHED | — |

Reproduce: `python3 research/isba_discovery/verify_feedback_theory.py out.json` (~2 min, deterministic). Hashes (first 16 hex): script f4c63a4330179eb9; output 31fe498c891e8df9; JSON 0dfee00cca3ed16b.
