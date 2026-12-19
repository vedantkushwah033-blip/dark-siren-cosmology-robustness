# Phase 8 — assessment of Conjecture C1, identified-set audit, model questions, GO/NO-GO (2026-12-19)

New file only. No code, simulation, Track B work or manuscript. Gate A NO-GO preserved. Labels as in phase7 (VERIFIED / DERIVED / SUPPORTED BY LITERATURE / CONJECTURAL / UNRESOLVED / NOT ESTABLISHED; *REC* = recalled, not accessed).

## 0. Access status (what I did and did not read)

**No new PDFs or original proposal had been uploaded when this was written** (attachments folder checked). I therefore used the fullest web text I could reach. This is NOT a full-text reading of all five papers.

| Paper | What I read | Not read |
|---|---|---|
| Das–Kennedy–Jewell arXiv:2104.14091 | first 100k of 129k chars via fetch summary: model, Assumption 1, Prop. 1, Thms 1–3, Thm 4 statement, Remarks 6/12/16 | end of Thm 3 proof, Thm 4 proof, appendices; summary not verbatim |
| Sabbagh–Stephens arXiv:2602.20371 | **abstract page only**; the full PDF/HTML did not come through | every theorem, the orthogonality definition and all assumptions |
| Moss–Rousseau arXiv:2203.06081 | first 100k of 267k chars: Prop. 2, Assumptions 1–6, Thms 3, 5, 6 | Supplement S2 (Thm S2.7, the general cut contraction theorem) |
| Rivest–Yauck arXiv:2307.11705 | model, prior, posterior, interval, Prop. 1, coverage claims (good coverage of the paper) | proofs/appendix |
| Breunig–Liu–Yu arXiv:2211.16298 | first 100k of 152k chars (earlier call); the second-half fetch failed on the usage limit | App. C onward, proof of Thm 3.1 |

Please upload the PDFs of Sabbagh–Stephens, the Moss–Rousseau supplement and Breunig–Liu–Yu first; the conclusions below that depend on them are marked.

## 1. Findings from the papers (summary level)

* **Das–Kennedy–Jewell (frequentist).** Population of fixed size n, iid (X,Y); observed data iid from the law given Y≠0; N~Bin(n,ψ) (hybrid fixed/iid framing). Identification: two lists conditionally independent given X (Assumption 1) and **positivity q12(x) ≥ ε>0** (needed for bounded efficient influence function; estimates truncated at 0.01 in the data analysis). Thm 1: efficiency bound σ²=E[γ⁻¹{((1−γ)/γ)((1−q12)/q12)+q0/q12}]+var(1/γ). Thm 2: finite-sample bound with remainder R̂₂ ≤ ε⁻¹‖q̂1−q1‖‖q̂2−q2‖+ε⁻³‖q̂12−q12‖‖γ̂−γ‖ (sample splitting). Thm 3: Berry–Esseen. Coverage needs nuisance rate β>1/4, i.e. Hölder s>d/2. CI n̂±zτ̂√n̂ for the fixed total n. **Bayesian methods are not developed; unseen outcome totals are not treated; vanishing capture probabilities are not covered by any theorem** (the bound blows up with γ⁻¹). SUPPORTED BY LITERATURE (summary level).
* **Moss–Rousseau.** Cut posterior Π_cut(dQ,df|Y)=Π₁(dQ|Y)Π₂(df|Q,Y). Theorem 5: total-variation BvM for the cut posterior of the *first-stage* parameter Q. Theorem 6 and Prop. 2: contraction (not BvM, not coverage) for second-stage quantities; Assumptions require positivity (Q*_ij>0, density ratios bounded). No coverage statement for a functional of the second stage. SUPPORTED BY LITERATURE (partial).
* **Sabbagh–Stephens.** Abstract only: claims two-step/cut valid under Neyman orthogonality; weaker posterior convergence without it; negligible effect of a plug-in propensity in their causal application. **I could not read its assumptions; whether it covers overlap failure or non-orthogonal targets is NOT ESTABLISHED.**
* **Rivest–Yauck.** Two-source model with hypergeometric likelihood for n11, Yule/Waring prior (ℓ=2 gives an infinite *prior* mean), closed-form GWD posterior for K=N−n••: mean (n01+1)(n10+1)/(n11−2+ℓ), variance finite for n11+ℓ>3. Only formal result is Prop. 1; **coverage is simulation-based** (N=20,50; ℓ=3 under-covers when p2=0.1); no covariates, no strata, no cut/joint discussion. This matches my Beta–NB tail finding (finite variance iff n11+ℓ>3). It is the K=1 benchmark; our K=1 exact-coverage tables are *more complete* but its model is not identical (conditional on sufficient statistics).

## 2. Is C1 new? Derivation of conditions

**Setting (phase7 M7).** g=logit π, unseen mean per catalogued unit = m(x)e^{−g(x)} (since (1−π)/π=e^{−g}). Linearise the functional Φ_C(g)=Σ_{i∈C} m(x_i)e^{−g(x_i)} at g*: Φ_C(g)−Φ_C(g*) ≈ −Σ_C m e^{−g*}(g−g*)(x_i). The catalogue has density ∝ πf, so the representer is h(x)=N m(x)(1−π(x))f(x). The validation Fisher information for g is vπ(1−π)f. The efficient (cut) variance is therefore
 V_c = ∫ h²/(vπ(1−π)f) dx = (N²/v)·E_f[ m²(1−π)/π ]. (DERIVED)
Check: constant π, μ gives N²μ²(1−π)/(πv), matching Track A's c²μ²(1−π)/(π³v) at c=Nπ. VERIFIED consistent.

**Regularity/moment conditions (DERIVED):**
* (T1) E_f[(1−π)/π] < ∞ and (T2) E_f[m²(1−π)/π] < ∞. These are the semiparametric regularity condition (finite efficient variance) and also control the count-noise term (b), which is N·E[(1−π)/π]-type.
* (T3) Lyapunov for the design noise: with X_i=R_i m e^{−g}, E|X|^{2+δ}=E_f[π^{−(1+δ)}|m|^{2+δ}(1−π)^{2+δ}] < ∞ for some δ>0.
* (T4) Remainder: the second-order term is ≈½N∫m(1−π)f (g−g*)². Pointwise, a smoothing estimator of g has variance ≈1/(vπ f h^d) at bandwidth h, so the remainder is ≈(N/(vh^d))E[m(1−π)/π]; relative to the leading sd it is O((√v h^d)^{−1}) — requires undersmoothing √v h^d→∞ while the bias h^s·(…) is o(1)-relative, giving s>d/2 (cf. Das et al. rate β>1/4, i.e. s>d/2, and Breunig et al. √(s_π s_m)>p/2). The key point: the remainder is measured in a norm weighted by 1/π heavier than the information norm, so contraction in *low-π regions* is the delicate step.
* Polynomial degeneracy: if π(x)≍|x−x0|^a near an interior/boundary point with f>0, (T1) holds iff a<d. For a≥d the functional is **irregular**: slower than √v rate, non-Gaussian limit expected. This is the inverse-weighting irregularity of Khan & Tamer (2010, Econometrica, *REC*): the frequentist phenomenon is known; the Bayesian cut-posterior version is not found in what I could read. CONJECTURAL.

**Conclusion on C1 (strong positivity, T1–T4):** a theorem is very plausibly provable by combining a smooth-functional BvM (Castillo–Rousseau 2015 type, *REC*) with conditional independence of design noise and validation (V-b); structurally it is an application of known machinery, in the same spirit as Breunig–Liu–Yu Cor. 3.1 and Das et al.'s frequentist interval. **NOT ESTABLISHED as new; likely incremental.**
**Weak positivity (a≥d):** the only possibly new part: the cut posterior and the sampling distribution both become non-Gaussian, and whether Bayes intervals retain asymptotic coverage is UNRESOLVED. It is technically heavy (stable-type limits, GP contraction in weighted norms) and not suited to an undergraduate-led project without senior supervision. Whether it is new needs Khan–Tamer, Sabbagh–Stephens and Bayesian irregular-identification literature I have not read.
**Existing theory comparison:** Pompe et al. (parametric, regular), Moss–Rousseau (first-stage BvM, second-stage contraction only), Breunig–Liu–Yu (ATE, overlap assumed), Das et al. (frequentist, ψ and q12 bounded below), Sabbagh–Stephens (abstract only). None, as far as I could see, treats a Bayesian cut posterior for an unseen finite-population total with a non-parametric selection module — but under T1–T4 this follows by standard arguments; under overlap failure it is open and hard.

## 3. Can a rigorous, nontrivial theorem be established?
* **Yes, plausibly, under T1–T4:** a calibration theorem for the non-parametric cut posterior of the unseen total with limiting variance (a)+(b)+(c)+(d), where (c)=V_c. I can state it precisely; a full proof needs smooth-functional BvM machinery and uniformity over the random catalogue (N1). This is rigorous and moderately technical but **not a substantial new idea**.
* **Not shown:** that it is *non-trivial and new in the irregular regime*. I have not proved anything beyond the DERIVED formulas above.
* I did not write a proof; none is claimed.

## 4. Audit of the identified-set width formula (phase7 M5)
Claim audited: "identified set for E[T] is [aE[u], bE[u]], width (b−a)E[u]; with bound Δ the width is 2ΔE[u]."
* Correct as a **worst-case (Manski) bound for the mean functional** E[T]=Σ_kE[u_k]μ_k^{(0)} when each μ_k^{(0)}∈[a,b] can vary freely and E[u_k] is point-identified.
* Corrections/qualifications (DERIVED): (i) with cell-specific bounds the width is Σ_k(b_k−a_k)E[u_k]; (ii) for the **realised** total T the set is Σ_k[a u_k, b u_k] and the width is (b−a)U with U random, so a predictive set must also carry count noise; (iii) the Δ-version must be clipped to [a,b] and requires μ^{(1)} (catalogued mean) known, so its width is ≤2ΔE[u]; (iv) sharpness needs that nothing else constrains P(y|x,R=0) (e.g. no cross-cell links, no additional monotonicity); (v) E[u_k] identified requires validation information plus c_k≥1 and positivity; (vi) if y is unbounded the set is unbounded; (vii) sampling error in estimating E[u_k] widens any finite-sample interval beyond the identified set; (viii) "uniform coverage over the class forces width ≥ identified-set width" holds asymptotically for the class of all compatible selection mechanisms, not for a fixed one. Status: PROVED (elementary), classical Manski bound, **not original**.

## 5. The four model-definition questions (repository evidence)

| # | Question | Established from repository | Needs your confirmation |
|---|---|---|---|
| 1 | Are covariates of unseen units observed? | **No** in the coded pipeline and Gate 8: observed are catalogue values, events, validation pairs (docs/11 §1 "Observed"); stratum sizes N_k unknown (docs/17 §1). Gate 7's baseline with known N_k is degenerate for the count target (BMC-031). | whether the intended *application* matches this (a frame with covariates for all units would remove the need for π under MAR, phase7 M5) |
| 2 | Same frame (V-a) or separate (V-b)? | **Mixed.** Track A (docs/02): validation independent, r~Bin(v,π). Track B code: separate seeded frame (V-b, enforced). Gate 6 spec: stated for V-a unless marked; Gates 7–8: validation SRS from the analysis frame (V-a, hypergeometric overlap, Corr=√f). | which one the *original* project means. My reading: V-b for the theorem, V-a only as a complication |
| 3 | Count or outcome total? | **Count** (Track A u=N−c; Gate 8 primary u_N=N−M and stratum-weighted τ_a). The repository has **no outcome model** (docs/07). Outcome total is my extension. | whether to extend to outcome totals |
| 4 | Real application? | **None found**: Track A/Gate 6–8 are synthetic/exact; Track B synthetic dark sirens. | any real dataset in mind |

## 6. GO / NO-GO
* **Original-contribution theorem paper: NO-GO**, and Gate A's NO-GO is unchanged. Reason: under overlap (T1–T4) the result is an application of established theory (Pompe; Breunig–Liu–Yu; Das et al.; functional BvM); under overlap failure it is possibly new but beyond a scoped, supervised undergraduate project and unverified against the literature I could not read.
* **GO (bounded, no computation) only if you choose it:** after the three priority PDFs arrive, I read Sabbagh–Stephens, the Moss–Rousseau supplement and Breunig–Liu–Yu, and then decide *one* thing: whether the Bayesian/cut treatment of the **irregular** regime (E_f[1/π]=∞) is open. Stop rule: if Sabbagh–Stephens or Khan–Tamer-type Bayesian results already cover it, STOP.
* **GO for an expository benchmark note** (exact Track A results, Prop. 7, variance decomposition (a)–(d), V_c formula and its consistency check, heavy-tail table, Neyman allocation, Manski audit) with no novelty claim.
* Decision on your priority ("a genuinely original contribution, not publication for its own sake"): on present evidence **I cannot tell you an original theorem exists.** The honest status is: probably not in the regular regime, undetermined in the irregular regime.
