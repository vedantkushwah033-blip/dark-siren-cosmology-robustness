# Phase 9 — literature comparison, mathematical gap assessment, GO/NO-GO (2026-12-19)

New file only. No code, simulation, Track B work or manuscript. Gate A NO-GO preserved. Labels: VERIFIED (read in the supplied text), DERIVED (my calculation, unchecked by others), SUPPORTED BY LITERATURE, CONJECTURAL, UNRESOLVED, NOT ESTABLISHED; *REC* = recalled, not accessed. References are to section/assumption/theorem numbers; the extracted text has no reliable page numbers.

## 0. What was actually read

| Document supplied | Content | Read |
|---|---|---|
| `0bc415f1-2602.20371v1.pdf` Sabbagh & Stephens, "Semi-parametric Bayesian inference under Neyman orthogonality", arXiv:2602.20371v1 (math.ST, 23 Feb 2026), 18 pp. | full paper incl. supplement | **Read in full text-level**: Sec. 1–3, Assumptions 1–6, Lemmas 1–3, Cor. 1, Thm 2, Sec. 4 example, Sec. 5.1–5.3, Thm 3, supplement S.2, S.4 (examples, positivity). Proofs of Lemmas 2–3 skimmed, not re-derived. |
| `474fda0c-…v6_1.pdf` and `de47225e-…v6.pdf` Breunig, Liu, Yu, "Double Robust Bayesian Inference on Average Treatment Effects", arXiv:2211.16298v6 (econ.EM, 25 Feb 2025), 66 pp. | **byte-identical copies** (checked) | Read: abstract, Assumptions 1–4, Thms 3.1–3.2, Cor. 3.1, Remarks 3.1–4.1, Prop. 4.1, simulation passage on near-violation of overlap, proof of the variance step (App. B/C pieces), bibliography. Appendix proofs of Lemmas B.1–C.9 only grepped/sampled, **not verified line by line**. |
| `6fffbf91-NIG.pdf` Moss & Rousseau | **a 3-page browser print of the Oxford ORA landing page: abstract and metadata only; no theorems, no supplement** | Confirms: *Electron. J. Statist.* 18(1):1815–1886, published 22 Apr 2024, doi 10.1214/23-ejs2201, open access (CC BY). The paper itself and Supplement S2 (Theorem S2.7) remain **unread beyond the 100k characters seen earlier**. |
| Original proposal | found in older attachments: `096656bc-attachment.txt` (12 Dec Phases 7–8 prompt) and `b53bac59-attachment.txt` / `c7a8649c-attachment.txt` (the master audit prompt) | read (see §3) |

Not supplied and still unread in full: Das–Kennedy–Jewell (only summary-level, first ≈100k of 129k chars), Rivest–Yauck (summary), Moss–Rousseau text.

## 1. The three papers against Conjecture C1

C1 (phase7 M7, phase8 §2): BvM/coverage for the **cut posterior** of an unseen finite-population total with a **non-parametric** selection module, variance V_c=(N²/v)E_f[m²(1−π)/π], possibly with vanishing positivity.

**Sabbagh–Stephens (S–S).**
* Setting (Sec. 3.1–3.3): moment condition E m(O;θ0,h0)=0, nuisance h (e.g. propensity) estimated by a **point estimate ĥ**; posterior for θ by Bayesian bootstrap (Dirichlet weights w_in) solving Σ w_in m(O_i,θ,ĥ)=0. "Cutting feedback" here means *plugging in ĥ once* — it is **not** a cut posterior that draws the nuisance from a posterior and propagates it (Sec. 3.1: "does not propagate uncertainty"). VERIFIED.
* Assumptions: ĥ consistent in shrinking neighbourhoods (A1); θ̂ consistent (A2); **Neyman orthogonality, Definition 1: f′(0)=0** (A3); Glivenko–Cantelli derivative class (A4); **Donsker** class and L2-continuity (A5); √n E m(O;θ0,ĥ)→0 (A6), sufficient via Lemma 1 (∫‖f″‖=o(n^{-1/2}), needs ‖ĥ−h0‖=o_P(n^{-1/4}) in general). Positivity enters only as the strict-overlap assumption ε<e(X)<1−ε in the AIPW/ATE examples (S.4.2).
* Result: Thm 2 / Cor. 1: under A1–A6, √n(θ̂−θ0) and the *conditional* law of √n(θ̂_BB−θ̂) both → N(0,Σ), Σ=M⁻¹E[mm′]M⁻ᵀ: **posterior variance with ĥ plugged in is the correct variance only when the score is orthogonal**.
* **Without orthogonality (Sec. 5.1):** √n(θ̂−θ0) acquires the extra term −M⁻¹√n E m(O;ĥ); the posterior (Thm 3) is still asymptotically N(0,E[m²]) — **the nuisance-estimation variance is not in the posterior** — and the paper says explicitly that the posterior "may have higher/inadequate variance and exhibits inadequate coverage"; coverage needs both bootstrap consistency and the frequentist estimator's properties. Thm 3 is a statement about the posterior *spread*, not coverage.
* **Relevance to C1 (VERIFIED, important):** the unseen total is non-orthogonal in the selection nuisance (phase7 M5, ∂ψ/∂π̃=−Ry/π̃²). S–S therefore *confirm* that a plug-in posterior under-covers here and that nuisance uncertainty must be propagated. They do **not** treat a cut posterior with a nuisance *posterior*, a non-orthogonal finite-population total, V_c, vanishing positivity, or counts. S–S does not cover C1. It also corrects my Phase 7 wording ("cut valid under orthogonality"): "cut" there means plug-in.

**Breunig–Liu–Yu (BLY).**
* Target: superpopulation ATE τ0. Assumption 1: unconfoundedness and **strict overlap, π̄<π0(x)<1−π̄ on the support**. Assumption 2: pilot estimators π̂,m̂ from an **independent auxiliary sample**, ‖π̂−π0‖₂=O_P(r_n), ‖m̂−m0‖₂=O_P(ε_n), **√n ε_n r_n→0** (product rate), ‖γ̂‖_∞=O_P(1). Assumption 3 (complexity), 4 (prior stability: GP prior with propensity-adjusted mean η^m=W^m+λγ̂).
* Thm 3.1 (infeasible: centred at b0,η), Thm 3.2 (feasible, debiased b̂_η), **Cor. 3.1: coverage P0(τ0∈C_n(α))→1−α**. Prop. 4.1 (GP priors): needs √(s_π s_m)>p/2 (Remark 4.1, "double robust Hölder smoothness"; non-Donsker regime allowed).
* The propensity enters through a **point estimate** γ̂; the AIPW-based EIF is orthogonal, which is *why* π̂'s uncertainty is negligible under the product-rate condition. No posterior for π is propagated.
* Weak overlap: **no theory**. The only treatment is empirical (simulations with trimming level t down to 0.01 "where the overlapping condition is closer to violation", Crump et al. 2009 trimming threshold 0.064; point estimates/CI lengths "become considerably larger"). VERIFIED.
* Relevance to C1: BLY give the strong-positivity template (rates, GP/Hölder conditions, BvM + coverage) for a **superpopulation orthogonal** functional with a **point-estimated** nuisance. They do not treat cut posteriors, non-orthogonal targets, finite-population totals or vanishing positivity.

**Moss–Rousseau.** Metadata page only (§0). From earlier partial reading (summary level): Thm 5 gives a TV-BvM for the cut posterior of the first-stage Q; Prop. 2/Thm 6 give contraction (not BvM, not coverage) for second-stage objects; positivity assumptions Q*_ij>0. Nothing I could read supports a BvM for a second-stage functional of a cut posterior. **UNVERIFIED beyond that; please upload the arXiv/EJS PDF with Supplement S2.**

## 2. C1's variance formula against the literature
* **Consistency checks:** (i) V_c=(N²/v)E[m²(1−π)/π] reduces to the Track A formula c²μ²(1−π)/(π³v) when π,m are constant (VERIFIED algebra, c=Nπ); (ii) it has the structure "(influence weight)²/(information)" as in the semiparametric bounds that BLY and Hahn (1998, *REC*) use; the ATE bound contains σ²/π terms, i.e. is finite only under overlap — the same type of moment condition as T1/T2 of phase8 §2.
* **Difference:** in V_c the nuisance enters the target *non-orthogonally*, so V_c is a first-order contribution; in S–S/BLY orthogonality makes the analogous contribution vanish. This is the substantive reason C1 is not a corollary of S–S or BLY. It *is*, however, the classical estimated-weights variance term of Chen–Li–Wu (b′Db) in a finite-population/Bayesian guise (FT, phase3).

## 3. The original proposal against the repository implementation

| Item | Proposal (`b53bac59` §2, §5.1–5.3; `096656bc`) | Repository (VERIFIED earlier, docs/02, 07, 11, 15–22) |
|---|---|---|
| Question | under what conditions does a modular Bayesian posterior give calibrated uncertainty for a finite-population functional when inclusion probabilities are learned from an independent validation sample | same wording used as title; no theorem ever stated |
| Targets | Ȳ_N, T_N=ΣY_i, ratio R_N; **explicit warning not to treat an H0 posterior as a finite-population functional posterior** | **no outcome Y_i anywhere**: Track A = unseen/census count; Gates 7–8 = counts and stratum-weighted counts; Track B = H0. **The proposal's central estimands are not implemented.** |
| N | N is a (known) population size in the formulas | Track A: N unknown (prior); Gate 7 baseline: N known ⇒ count target degenerate; Gate 8: N unknown |
| Inclusion model | π_i(θ)=P(R_i=1\|X_i,θ) | Track A: constant π; Gate 8: constant per stratum; Track B: logistic polynomial |
| Three methods | plug-in, cut p(θ\|V)p(ψ\|D,θ), joint — "proposed components, not proof they exist" | analytic in Track A (all three); Track B: plug-in and a **joint** pseudo-posterior mislabelled "modular" (BMC-024); **no cut implemented** |
| Validation | independent | Track A independent; Track B separate frame (V-b); Gates 6–8 SRS from the analysis frame (V-a) |
| Frequentist companion | branch `research/paper2-finite-validation-uncertainty-20261205` | the ASA/AIG handover (`1c98cfdd…`) shows the frequentist work studies **FPC (1−n/M) for logistic π̂ from a finite validation frame** with estimands E1 (frame census) vs E2 (pseudo-true); intended contribution "no new estimator, no new asymptotics"; this is the *only* place the proposal's "finite-population" noun is made precise: **the validation frame is finite**, and the target is the coefficient/weight, not a finite-population total |
| Competitors named | Morikawa–Kim–Chang, Pompe–Kasprzak–Jacob, Liao–Zigler, Ritov–Bickel–Gamst–Kleijn | first three read (FT); **Ritov et al. (CODA, 2014, *REC*) was never obtained** |

**Reading of the mismatch (DERIVED from the table):** the original project is best described as three loosely coupled objects: (a) a frequentist FPC study for π̂ from a finite validation frame; (b) a count-level exact Bayesian model (Track A, Gates 6–8); (c) a dark-siren H0 pipeline. The proposal's headline estimand — a Bayesian posterior for a finite-population mean/total/ratio of an *outcome* — was never built. I did not re-examine the other four branches named in the master prompt in this phase.

**Orthogonality dichotomy (DERIVED; this is the point that decides the regime):** if X_i is observed for **every** frame unit and N is known, T_N=ΣY_i can be estimated by AIPW/model-assisted estimators that are orthogonal in π, and the validation-learned π is second order (S–S/BLY-type theory then suffices; "calibration of modular posteriors" is not a first-order problem). If X_i is **not** observed for unseen units (the repository's coded setting), the only available estimator is HT-type and non-orthogonal, and propagation is first-order. The proposal does not say which; this is the single most important model-definition fact to confirm.

## 4. Reassessment by regime

**Strong positivity (π(x)≥π_min>0) — status: not new in substance.** Conditions T1–T4 (phase8 §2) hold; the cut-posterior statement is a combination of (i) a smooth-functional BvM for the first-stage posterior (Castillo–Rousseau 2015, *REC*), (ii) conditional independence of design noise and validation (V-b), (iii) the s>d/2 / product-rate type conditions seen in BLY (Rem. 4.1) and Das et al. (β>1/4). None of S–S, BLY or (partially read) Moss–Rousseau proves it, but nothing in them indicates a new technique is needed. **NOT ESTABLISHED as new; likely incremental.** A rigorous proof is feasible for someone fluent in nonparametric BvM theory; for this project it is the 'N1' step (uniformity over the random catalogue) plus bookkeeping.

**Vanishing positivity — status: not covered by the three papers (VERIFIED for S–S, BLY; UNVERIFIED for Moss–Rousseau), but strongly constrained by classical thinking.**
1. *Count/cell reduction (DERIVED).* In the simplest sparse limit (π_n→0, vπ_n→ρ) the data (c,r) are Poisson and, conditional on c+r, c is Binomial(c+r, N/(N+v)); with scale-invariant priors cut=joint (Prop. 7) and the problem is **exact small-count binomial/Poisson-ratio inference** — non-Gaussian but classical (Clopper–Pearson, Jeffreys/Beta intervals; Brown–Cai–DasGupta, *REC*). No new theory.
2. *Continuous x, π(x)≍|x−x0|^a, f>0 near x0 (DERIVED, heuristic orders).* Finite efficient variance iff a<d. For a>d, truncate the region {π<t}: variance of the retained part ≍ (N²/v)t^{d/a−1}; the unseen contribution from {π<t} is **not identified by the data** (no catalogued outcomes there) and is only bounded by (b−a_y)N·P(π<t)≍(b−a_y)N t^{d/a}. Balancing gives t≍v^{−a/(a+d)} and interval half-width ≍ N v^{−d/(a+d)}, slower than N v^{−1/2} iff a>d. Same trimming trade-off as Crump et al. (2009) (cited and used in BLY's application). CONJECTURAL as a minimax statement (lower bound not derived).
3. *Consequence:* under vanishing positivity the obstacle is **loss of identification in the low-π tail**, which cannot be repaired by a cleverer posterior; calibration requires either trimming plus an explicit bias bound (Manski/partial-identification, phase7 M5, phase8 §4) or a smoothness extrapolation assumption for m. The Bayesian cut version of the trimming rate is the only potentially unaddressed piece; I expect it to be an adaptation of Crump et al./Khan–Tamer (2010, *REC*)/Ma–Wang (2020, *REC*). **UNRESOLVED whether new; not shown to be deep.**

## 5. Genuinely unaddressed mathematical gaps (and their weight)

| Gap | Status | Weight |
|---|---|---|
| G1. Cut-posterior BvM/coverage for a non-orthogonal finite-population unseen total with nonparametric selection module, strong positivity | not in S–S, BLY, (apparently) Moss–Rousseau; routine given known tools | incremental |
| G2. Same under vanishing positivity (trimming rate, non-Gaussian limit, coverage vs identified set) | not in the supplied papers; frequentist analogues exist (REC) | possibly a publishable technical note; depth unknown |
| G3. Cut vs joint with proper N-priors: O(s/v) feedback (phase7 M1) | elementary | none |
| G4. second-order matching prior for NB⊗Beta sum | UNRESOLVED, untested in literature I could reach | modest |
| G5. Missing: any implementation/theory for the proposal's real estimands (Ȳ_N, T_N, R_N of an outcome) | repository gap, not a literature gap | needs model decision |

## 6. Can a rigorous, nontrivial theorem be established?
* **Yes, probably, for G1** (rigorous but incremental). I have **not** proved it.
* **Possibly, for G2**, in a restricted model (e.g. cell model with K_n cells, polynomially vanishing π_k): a theorem giving the posterior/sampling limit law and the trimming-rate width is plausible; it would require non-Gaussian limit theory and a coverage-versus-identified-set argument. Depth and novelty cannot be judged without Khan–Tamer, Crump et al., Ma–Wang, Ray–van der Vaart (2020, cited by BLY) and the Moss–Rousseau proofs.
* No theorem is claimed. No proof was written.

## 7. GO / NO-GO
* **Theorem paper aimed at an ISBA-level original contribution: NO-GO** on present evidence (Gate A unchanged). The strong-positivity result is incremental; the weak-positivity result is plausible but unverified as new, technically heavy, and its natural form (trimming + partial identification) is classical in spirit.
* **Before any further mathematics, resolve G5 and the orthogonality dichotomy (§3):** if covariates are observed for all frame units, the premise of first-order propagation disappears and the project should be reframed or stopped.
* **Conditional GO (reading only, no computation) for one more literature step**, because the weak-positivity regime is the only place a real gap might survive: obtain (1) Moss–Rousseau arXiv:2203.06081 full PDF incl. Supplement S2; (2) Khan & Tamer (2010) *Econometrica* 78(6), "Irregular identification, support conditions, and inverse weight estimation" (*REC*); (3) Crump, Hotz, Imbens, Mitnik (2009) *Biometrika* "Dealing with limited overlap in estimation of average treatment effects" (cited in BLY); (4) Ma & Wang (2020) *JASA* "Robust inference using inverse probability weighting" (*REC*); (5) Ray & van der Vaart (2020) "Semiparametric Bayesian causal inference", *Ann. Statist.* (cited in BLY; title *REC*); (6) the rest of Das–Kennedy–Jewell (arXiv:2104.14091, second half and appendix); (7) Ritov–Bickel–Gamst–Kleijn (2014) "The Bayesian analysis of complex, high-dimensional models: can it be CODA?" *Statist. Sci.* (*REC*). **Stop rule:** if (2)–(4) or a Bayesian counterpart already give the trimming-rate/coverage statement for weighted totals, stop and write only the expository benchmark note.
* **Expository/benchmark note** (exact Track A results, Prop. 7, variance decomposition (a)–(d), V_c consistency check, heavy-tail table, Neyman allocation, S–S-based explanation of why plug-in under-covers for non-orthogonal targets): remains available, with no novelty claim.

## New file
`docs/phase9_literature_comparison_gap_and_go_no_go.md` (nothing existing modified).
