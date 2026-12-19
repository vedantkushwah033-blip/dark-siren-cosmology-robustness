# Phase 12 — Independent audit of the whole ISBA / finite-validation project

Date: 20 Dec 2026. Branch `research/isba-full-audit-20261220` (from `baf3915b`; `main` untouched at `c0b2e83f`).
Scope: documents only. No code changed, no simulation run, no manuscript drafted.
Access levels used throughout: FULL (read end-to-end), PARTIAL, ABSTRACT, SECONDARY (cited by a repo note, not re-opened by me), RECALLED (memory only, unverified).

## 1. Principal finding about the project itself

Phases 1–11 audited Track A (unseen-count / cut vs joint), Gates 6–8, Track B and the irregular-positivity theorem question.
They did **not** audit the owner's finite-population-correction (FPC) manuscript, which is where Theorem 7, Lemma 4,
Proposition 5(a)–(c), β_F vs β*, the overlap/cross-term variance and the Hájek catalogue estimator live. The labels do not occur in any
text/markdown/LaTeX file on any branch I searched; they occur only in the owner's uploaded PDFs
("Fixed-Frame versus Regenerated-Frame Uncertainty for Validation-Fitted Galaxy-Catalogue Inclusion Models…", FULL read of §2–4, §6, §8–9, §12–13 and Appendix A proofs;
§5 results and Appendices B–F only skimmed). Consequently the Phase 11 inventory of ~40 items is **incomplete** relative to the project the owner describes.
The "all-labels-equal counterexample" and an explicit "overlap variance expression" were **not found** in the manuscript text I read; my statements about them below are my own derivations, flagged as such.

## 2. Results audit of the FPC manuscript (independent re-derivation by hand; no code run)

| Item | Statement | My verification | Status |
|---|---|---|---|
| Thm 1 | SRSWOR mean: Var=(1−n/M)S²/n; nested-prefix covariance | Re-derived from Var(y_I)=S²(M−1)/M, Cov=−S²/M; matches Appendix A | CORRECT, classical (Cochran) |
| Thm 2 | Regenerated frame: Var=σ²/n; total (1−n/M)σ²/n+σ²/M | Law of total variance with E S²=σ², Var ȳ_F=σ²/M; sums to σ²/n | CORRECT, classical |
| Prop 3 | Two-phase SRSWOR: S₂ is SRSWOR from parent; FPC (1−n/N) | Probability identity and algebra re-checked: (1−n/M)+(n/M)(1−M/N)=1−n/N | CORRECT, classical |
| Closed-form coverage 2Φ(1.96√(1−f))−1 etc. | | Values 0.937/0.899/0.834/0.717 re-computed mentally to ~3 d.p.; derivation is simply κ-scaling of a normal | CORRECT |
| B−A | E[(π0−π)(1−2π)φφ′] | Re-derived: E[(R−π)²|z]−π(1−π)=(π0−π)(1−2π) | CORRECT |
| Lemma 4 | Penalised logistic MAP: E‖δ‖^k≤Cn^{−k/2}, ‖Eδ‖≤C/n, ‖δ−A⁻¹s̄‖_{L2}≤C/n, Var=A⁻¹BA⁻¹/n+O(n^{−3/2}) | Followed the proof: Hessian-Lipschitz constant (|π(1−π)(1−2π)|≤1/(6√3)) correct; coercivity bound ‖β̂‖≤C√n from F_n(β̂)≥F_n(0) correct (needs P≻0); good-event argument and the integral-mean-value identity δ=A⁻¹s̄−A⁻¹Pβ*/n−A⁻¹Pδ/n−A⁻¹Δδ correct; Cauchy–Schwarz step for Cov(u,v) correct. No error found. | PLAUSIBLY CORRECT, standard M-estimation (cf. Cox–Snell/Firth-type O(1/n) bias expansions — RECALLED). Not novel. Applies to penalised MAP, **not** the unpenalised MLE used in the confirmatory study. i.i.d. only; SRSWOR extension not done. |
| Prop 5(a) | Exact Var(ℓ|F)=A_F⁻¹[(1−n/M)S_u²/n]A_F⁻¹ | Direct from Thm 1 (vector form) | CORRECT (for the linearisation ℓ, not for β̂) |
| Prop 5(b) | Existence/uniqueness w.p. ≥1−Ce^{−cn}; ‖β̂−β_F−ℓ‖≤C(‖W‖+‖g‖)‖g‖ | Argument mirrors Lemma 4 with P=0 and Hoeffding without replacement; plausible. Constants depend on frame-level curvature λ_F, which must be bounded uniformly in F (an assumption, not stated as a derived fact). | PLAUSIBLE |
| Prop 5(c) | Var(β̂|F)→Var(ℓ|F) | Honestly marked unproved. **My finding:** as stated for the unpenalised MLE it is not even well defined — on a finite frame containing ≥n units of each label, Pr(all sampled labels equal)>0 (complete separation of the intercept), so the MLE does not exist and Var(β̂|F) is undefined/infinite. A true statement needs penalisation, truncation, or conditioning on existence. | NEEDS REFORMULATION; derived by me, not taken from the manuscript |
| β_F vs β* | Frame census vs superpopulation target | First-order bookkeeping check (Var(β_F−β*)≈A⁻¹BA⁻¹/M plus (1−n/M) piece = A⁻¹BA⁻¹/n) is correct at first order and honestly labelled "not a proof". E[β̂|F]≠β_F at O(1/n); fine. | CORRECT AS FIRST-ORDER STATEMENT |
| Thm 7 | Var H(β̂,R)=V_cat+E_R[g′Σ_n g]+2Cov_R(H0,g)′m_n+Rem, |Rem|≤C(s_R/n+n^{−3/2}) | Law of total variance and conditioning on R re-derived; independence of validation data and R used correctly; |r|≤L‖δ‖²/2 on good event and the Cauchy–Schwarz bounds hold. The displayed identity is **correct**. | CORRECT AS STATED (constants depend on N and weight ratios; asymptotics are in n with the catalogue fixed) |
| Thm 7, Remarks 1–2 | "Cross term does not vanish; claims that it is higher-order are incorrect" | **Overstated.** The cross term is O(s_R/n). The remainder it is displayed beside contains 2Cov_R(H0,ϱ), ϱ(R)=E[r|R]≈½tr(∇²H(R)Σ_n), which is also O(s_R/n) in general. A non-vanishing cross term cannot be isolated at its own order while an equal-order curvature-bias covariance sits in "Rem". Both are relative O(n^{−1/2}) to V_cat+V_coef (the manuscript's own AM–GM remark). Centring at Eβ̂ removes m_n but not ϱ. | THEOREM CORRECT; REMARK 1 MUST BE REWRITTEN |
| Variance-estimator consistency | none in the manuscript | Not addressed anywhere; Prop 5/Thm 7 are population variance expansions, not estimator results. | OPEN (and standard once linearisation holds) |
| Estimated vs known weights | Thm 7 includes coefficient variance Σ_n via g | This is the classical two-stage/plug-in variance decomposition (Newey–McFadden; Robins–Rotnitzky–Zhao; Henmi–Eguchi on estimated propensity — RECALLED, not re-opened). The finite-frame twist (FPC on Σ_n) is first-order and unproved. | NOT NOVEL as a principle |

## 3. Re-audit of the Phase 11 inventory (items A1–G)

I re-checked the Phase 11 classification against the Phase 7–10 derivations and sources recorded in earlier phases.
- Track A theorems (docs/02), Prop 7, additive variance decomposition and Prop C: correctly labelled VERIFIED/DERIVED; none is claimed new beyond a Bayesian restatement of survey-sampling/Chapman-type facts.
- Heavy-tail table, Manski identified-set width, Neyman-type allocation: derived/computed; routine.
- Conjecture C1 and the trimming-rate heuristic: correctly kept as conjecture; coincides with Ma–Wang (JASA 2020; PARTIAL read) in the frequentist case.
- **Gap:** none of A–G covers Thm 7, Lemma 4, Prop 5, β_F/β*. They should be added as a new block "H" (this report §2).
No Phase 11 item was found to be mis-labelled as proved when it was not. One item to add to the error ledger: the earlier "Phase 11 closure date" typo is fixed; no mathematical error found.

## 4. Was Phase 11's closure justified?

Yes for the question it addressed (is there an original irregular-positivity / Bayesian-cut theorem?). No for the project as a whole: it overlooked the FPC manuscript, the only fully written body of work. The expository-paper proposal is coherent but should be merged with the FPC manuscript rather than stand as a separate Track-A tutorial.
