# Phase 7 — Parts II, IV, V, VI: mathematical investigation of the five directions (2026-12-19)

New file. Pen-and-paper derivations only; no simulation, no script. One arithmetic check (binomial tail probabilities in M4) was run as a one-line interactive Python expression; no file was created. Every item carries a label. "DERIVED" means I derived it here and it has not been independently checked; nothing is called PROVED unless the argument is short and complete (marked).

## A. Inferential framework (fixed vs random)

Two versions are kept separate throughout.

**F-RANDOM (superpopulation / prior-averaged).** Units i=1,…,N. Covariate cell k(i)∈{1..K} (or x_i continuous). R_i | x_i ~ Bern(π(x_i)) independent. Catalogue C={i:R_i=1}, c_k = #C in cell k, unseen u_k = N_k − c_k. Outcome y_i observed iff i∈C. Validation sample D_val: v units drawn independently of the catalogue (V-b), (x,R) observed, r_k retained in cell k. Parameters: π=(π_k), outcome parameters (μ_k,σ_k²), N_k (unknown). Target T = Σ_{i∉C} y_i (unseen total); special case y≡1 gives u = Σ u_k.
**F-FIXED (design-based).** N_k, π_k, outcomes of all units are fixed constants; random: R (hence c), validation draw. T = N-population total − observed total.
Cut posterior: Π_cut(π,μ,T | D) = Π(π | D_val) · Π(μ | D_cat) · p(T | π, μ, c); i.e. π learned from the validation data only. Joint: Π(π,μ,N,T | D_val, D_cat) with every module feeding back. Plug-in: π fixed at an estimate π̂.
Assumption MAR-cell: y ⟂ R | cell (needed for Π(μ|D_cat) to describe unseen units). Without it T is not identified (M5).

## M1. Direction 3: when do cut, joint and plug-in coincide?

**Proposition 7 (PROVED; elementary generalisation of docs/02 Thm 2; not novel).** In F-RANDOM, let the prior on (N_k)_k be independent with p(N_k) ∝ 1/N_k, and let π have an arbitrary prior (any dependence across cells, any covariate model π_k=expit(x_k′β)). If every c_k ≥ 1 then the catalogue counts are ancillary for π: p(c | π) = ∏_k Σ_{N≥c_k} C(N,c_k)π_k^{c_k}(1−π_k)^{N−c_k}/N = ∏_k 1/c_k, because Σ_{N≥c} C(N−1,c−1)π^c(1−π)^{N−c}=1 (negative-binomial normalisation) and C(N,c)/N = C(N−1,c−1)/c. Hence Π(π | D_val, c) = Π(π | D_val): **cut = joint for π, for every dataset with all c_k ≥ 1.** If some c_k = 0 then Σ_N (1−π_k)^N/N = −log π_k depends on π and cut ≠ joint.
**Consequence (DERIVED):** in the scale-invariant model the Direction-3 comparison is only plug-in vs (cut=joint); cut–joint differences require informative proper priors on N.
**Proper Gamma(s,ρ) prior (DERIVED):** c | π ~ NB with mean sπ/ρ and Fisher information about π equal to s/(π(π+ρ)), which does not grow with c; validation information is v/(π(1−π)). The relative feedback of the catalogue on π is therefore s(1−π)/(v(π+ρ)) = O(s/v). **For fixed (s,ρ) the cut–joint difference is a prior-influence effect of order 1/v and vanishes asymptotically in v; it persists only if the prior information on N grows proportionally with v.** This is the Track A analogue of Pompe's cross-term R_J, which is first-order only when the module-2 data inform the module-1 parameter at the same scale as module-1 data.
**Plug-in vs cut (VERIFIED in docs/02 Thm 3):** plug-in omits the term c²Var(1/π); the cut/plug-in variance ratio tends to c/(π0 v) as stated in Thm 3, so plug-in under-covers whenever c/v is not negligible.
**Posterior bootstrap (Pompe et al., SUPPORTED BY LITERATURE):** same first-order limit as the cut; robust to module-2 misspecification; adapts only to catalogue-specific pseudo-true targets (docs/phase6_pompe_proof_audit.md).
**Verdict Direction 3:** no new theorem; the content is Prop. 7 + the O(s/v) statement + known cut theory. NOT ESTABLISHED as original.

## M2. Direction 2/Part IV-B: exact uncertainty decomposition (F-RANDOM, cut)

Under MAR-cell, posterior independence of π and μ (cut, independent priors) and independent validation:
T_k | u_k,μ_k,σ_k ~ mean u_kμ_k, variance u_kσ_k².
Var(T | D) = Σ_k { E[u_k] E[σ_k²]  (a) outcome noise of unseen units
 + E[μ_k²]·c_k E[(1−π_k)/π_k²]  (b) unseen-count (retention) noise
 + E[μ_k²]·c_k² Var(1/π_k)  (c) selection-model (validation) uncertainty
 + E[u_k]² Var(μ_k) }  (d) outcome-parameter uncertainty
(+ covariance of 1/π_k across cells in (c) if π is dependent across cells.) (DERIVED from Var(u_kμ_k)=Var(u_k)E[μ_k²]+E[u_k]²Var(μ_k), Var(u_k)=E Var(u_k|π_k)+Var E(u_k|π_k), E(u_k|π_k)=c_k(1−π_k)/π_k, Var(u_k|π_k)=c_k(1−π_k)/π_k²; E[μ_k²] = E[μ_k]²+Var μ_k.)
Large-v form of (c): c_k²μ_k²(1−π_k)/(π_k³ v_k) (delta method, Var(π̂)=π(1−π)/v, Var(1/π̂)≈Var(π̂)/π⁴).
**No double counting (DERIVED):** each source is fed by one data module: validation → (c); catalogued outcomes → (a),(d) via μ,σ; catalogue counts → conditioning in (b) (c_k is observed, not estimated). Valid iff (i) MAR-cell, (ii) cut/ancillary structure so that no module feeds back, (iii) validation independent of catalogue (V-b). Under V-a (same frame) the covariance between r_k and c_k breaks the sum with Corr=√f (docs/16).
**Misspecification (e)** is a bias term b, not a posterior variance; it cannot be inside the decomposition (M5).
**Henmi–Eguchi caution (SUPPORTED BY LITERATURE, summary-level):** in general estimated nuisance parameters can *reduce* asymptotic variance (cross-covariance with the main estimating function). Here (c) is additive and non-negative because the validation data are independent of the catalogue and of outcomes, so the paradox cannot occur in V-b. Under V-a it could, through the shared frame.

## M3. Direction 1/Part IV-C: calibration (K=1, count target)

**DGP:** fixed N, fixed π∈(0,1); c ~ Bin(N,π); validation r ~ Bin(v,π) independent; U = N − c. **Interval:** equal-tailed (1−α) cut-posterior interval for u (scale-invariant prior on N, Beta(α,β) prior on π).
**Proposition C (DERIVED; proof is a routine CLT/delta-method; not formally written with rates).**
Sampling: U − Û with Û=c(1/π̂−1): U−Û = N − c/π̂ = [N(π̂−π) − (c−Nπ)]/π̂. Var ≈ N²(1−π)/(π v) + N(1−π)/π =: s².
Posterior: u|c,π ~ NB(c,π), π|r ~ Beta; mean c(1/π̂−1), variance ≈ c(1−π)/π² + c²(1−π)/(π³ v). With c≈Nπ this equals s². Both laws are asymptotically N(0,s²) as Nπ→∞, v→∞ at any relative rates. Hence P(U ∈ C_{1−α}) → 1−α and the posterior probability of the interval is 1−α: **posterior probability and repeated-sampling coverage agree to first order; the statement is unconditional over (c,r) at fixed (N,π).**
**Random vs fixed N:** the same s² arises under F-RANDOM and F-FIXED (c=Nπ), so the first-order calibration statement does not distinguish them. Differences appear only at O(1) and in finite-population corrections (Prop. 5: ratio 1−π).
**Prior-averaged exact calibration (VERIFIED, docs/02 Prop. 6):** for data drawn from the prior predictive, the joint posterior interval has coverage exactly 1−α (tower property). This is Bayesian calibration, not frequentist.
**Status:** corollary-level for K=1; the K-stratum version follows by independence across strata and Lindeberg. NOT novel (it is Pompe/Chen–Li–Wu in miniature).

## M4. Direction 2: finite-sample behaviour

**Heavy tails and moment existence (VERIFIED formulas, docs/02 Thm 3; numbers DERIVED).** With posterior π|V ~ Beta(α′,β′), α′=α+r: tail p(u) ~ u^{−α′−1}; mean finite iff α′>1; variance finite iff α′>2. For Beta(1,1) or Jeffreys Beta(½,½): mean finite iff r≥1; variance finite iff r≥2. For r ~ Bin(v,π):

| v | π | P(r=0) (infinite mean) | P(r≤1) (infinite variance) |
|---|---|---|---|
| 50 | 0.05 | 0.077 | 0.279 |
| 100 | 0.05 | 0.006 | 0.037 |
| 200 | 0.05 | <0.0001 | 0.0004 |
| 100 | 0.10 | <0.0001 | 0.0003 |

Credible *intervals* always exist (quantiles of a proper posterior), but posterior standard deviations and the Gaussian approximation s² of M3 are meaningless in these samples, and upper limits are extremely erratic. This is the sparse-validation-stratum problem in its simplest form; with K strata of size v_k the probability that *some* stratum has r_k≤1 is ≈ Σ_k P(r_k≤1).
**Exact coverage for K=1 is already computed** (docs/21): cut 0.952–0.967, joint 0.944–0.972. So for K=1 there is no finite-sample *calibration* gap — the heavy tails cost width stability, not coverage.
**Higher-order (CONJECTURAL):** for the Beta-binomial piece, central equal-tailed credible intervals have coverage error O(v⁻¹) up to lattice oscillation and one-sided limits O(v^{-1/2}) unless the prior is probability-matching (Welch–Peers 1963; Datta–Mukerjee 2004; *recalled, not accessed*). Whether a prior on (π,N) exists that is second-order matching for the *sum* of a NB count and a Beta-mixed weight, uniformly in c/v, is **UNRESOLVED** by me and is the only well-posed finite-sample question I can state; I did not find it treated in the capture-recapture papers I could see (#14, #15), but my search was shallow.
**New finite-sample procedure?** Nothing derived. Candidate: report a Beta-NB-based interval with a minimum-stratum rule (collapse strata until r_k≥2) — an engineering rule, not a theorem.

## M5. Direction 4: misspecification and non-identification

**Non-identification (PROVED, elementary; classical Manski-type).** The data identify P(x), P(R|x) (validation) and P(y|x,R=1) (catalogue). P(y|x,R=0) enters T = Σ unseen and is unconstrained. If y∈[a,b], the identified set for E[T] is [E[u]·a, E[u]·b], width (b−a)E[u]; with a sensitivity bound |μ_k^{(0)}−μ_k^{(1)}|≤Δ the width is 2ΔE[u]. **Any interval with coverage ≥ 1−α uniformly over non-ignorable mechanisms must have asymptotic width ≥ that, so calibration without restrictions is impossible; MAR-cell is untestable from (x,R,y|R=1).** Credible sets for set-identified parameters are in general narrower than identified-set confidence sets; Giacomini–Kitagawa (Econometrica 2021, summary-level) give a robust credible region with correct frequentist coverage of the identified set in the convex case — SUPPORTED BY LITERATURE, not new here.
**Misspecified π model (DERIVED, standard):** the cut posterior concentrates at pseudo-true π*; the bias in Σ_C(1/π−1)μ is of order c while the standard deviation is of order √c·(…), so with bias b and posterior sd s the coverage is Φ(z−δ)−Φ(−z−δ), δ=b/s, which → 0 as c→∞. Docs/12 §3C has the same statement for H0. Calibration cannot be restored without either a correct selection model, an outcome model that removes the dependence on π, or widening for bias.
**Role of π (DERIVED, important):** if x is observed for *every* unit of the frame and MAR-cell holds, T = Σ_{unseen} m(x_i) needs no π at all (model-based, Royall-type). The estimated-inclusion problem exists only when unseen units' covariates are unknown. The repository never states which situation the original project targets; this is a clarifying question (final report §13.4).
**Non-orthogonality (DERIVED).** Moment for the unseen mean: ψ=R y (1−π)/π − τ. treating π̃ as the nuisance value, ∂ψ/∂π̃ = −R y/π̃², whose expectation at π̃=π is −E[y|R=1]/π ≠ 0 unless E[y|R=1]=0: the target is **not** Neyman-orthogonal in the selection nuisance, so (by the claim in the Sabbagh–Stephens abstract, summary-level) nuisance uncertainty does not wash out and the propagation term (c) is first-order. Doubly robust capture-recapture (Das–Kennedy–Jewell, summary-level) shows an orthogonal construction exists for population size when covariates are observed for captured units.
**Robust correction candidate (CONJECTURAL):** report the union over |δ|≤Δ of cut intervals (a sensitivity interval) — valid by construction for the stated Δ; adds nothing theoretically new.

## M6. Direction 5: optimal validation allocation

Minimise J(v)=Σ_k A_k/v_k, A_k = c_k²E[μ_k²](1−π_k)/π_k³ (from M2(c)), subject to Σ_k κ_k v_k ≤ B, v_k ≥ v_min, integer. Lagrange: **v_k ∝ c_k|μ_k|√((1−π_k)/(π_k³κ_k))** (Neyman-type; DERIVED). With π_k unknown: Bayesian preposterior expectation of A_k/v_k requires E[1/π_k²]<∞ under the prior predictive, i.e. α′>2 (M4), enforcing v_min ≳ 2/π_k. Adaptive/sequential allocation based on past validation counts and on c_k is ignorable for the cut posterior (likelihood principle, standard design ignorability; Rubin 1976 *recalled*). Robust allocation under misspecification is a minimax problem with no closed form found. **Prior art:** Neyman allocation for two-phase validation (Amorim et al. 2021, summary-level), Bayesian expected-posterior-variance allocation (Mendelson–Elliott 2026, summary-level, stratified SRS, no validation sample). **Not novel**, but a clean, feasible by-product.

## M7. Candidate theorem (Part IV-D) — CONJECTURE C1, NOT PROVED

**Setting.** F-RANDOM with continuous x∈[0,1]^d, N=N_n→∞, frame x_i iid density f, R|x~Bern(π*(x)), g*=logit π*, MAR, validation iid from the same superpopulation, independent of the frame (V-b), v→∞. Posterior for g: Gaussian-process or sieve prior Π_1 given D_val; for m: Π_2 given D_cat; cut: independent. Target T = Σ_{i∉C} y_i. Posterior draw: T | g,m has mean Σ_{i∈C}(1−π_g(x_i))/π_g(x_i)·m(x_i) and variance as in M2(a),(b).
**Assumptions (to be sharpened).** A1 g*, m ∈ Hölder(s_g), Hölder(s_m); A2 π* ≥ π_min>0 on [0,1]^d (strong positivity); A3 prior contraction of Π_1 at rate v^{−s_g/(2s_g+d)} (log factors) and of Π_2 similarly; A4 y has sub-exponential tails, σ² bounded; A5 smoothness balance s_g s_m large enough that the plug-in bias of the functional is o(v^{−1/2}) (cf. Breunig–Liu–Yu Prop. 4.1, √(s_π s_m)>p/2 — summary-level); A6 c ≍ Nπ̄ → ∞, v → ∞, no restriction on c/v.
**Claim.** With T̂=Σ_C(1/π̂−1)m̂ and ŝ² the M2 sum, sup_t |Π_cut(T ≤ T̂ + tŝ | D) − Φ(t)| → 0 in probability and P(T ∈ C_{1−α}(D)) → 1−α in the F-RANDOM and F-FIXED senses.
**Proof strategy.** (1) Condition on C; given C the functional g ↦ Σ_C(1/π_g−1)m is a smooth linear-type functional with data-dependent weights. (2) Apply a smooth-functional BvM to Π_1(·|D_val) (Castillo–Rousseau 2015 type, *recalled*) uniformly over C. (3) Add count noise (b) and outcome noise (a),(d) by conditional independence (V-b). (4) Frequentist side: Lindeberg CLT for the design noise and independent validation noise. 
**Relation to existing theorems.** Pompe Thm 1 is the parametric analogue; Breunig–Liu–Yu Thm 3.1/Cor. 3.1 the ATE analogue; Moss–Rousseau give contraction rates only. **New work needed:** (N1) uniformity of the functional BvM over the random catalogue C (the weights are random, C-dependent); (N2) removing A2 — positivity may degenerate (π*(x)→0 at the boundary), making 1/π unbounded: the Riesz representer is not in L² and the limit may be non-Gaussian; (N3) merging with count noise at rates where c/v ↛ 0; (N4) F-FIXED version. N2 is where the mathematics may genuinely be new; N1, N3, N4 look routine. **Status: CONJECTURAL; UNRESOLVED whether known; feasibility for an undergraduate-led project low.**

## Part V. Ranking

Scores 1–5 (5 best); weights Critical=3, Very high=2, High=1.5, Medium=1. Scores are my judgement and are uncertain by about ±1 on originality/gap.

| Direction | Orig. (3) | Gap (3) | Bayes (3) | Depth (2) | Practical (2) | General (2) | ISBA (2) | Feasib. (1.5) | Comput. (1) | Weighted /97.5 |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 calibration theory (restricted to C1) | 3 | 3 | 5 | 5 | 3 | 4 | 4 | 1 | 4 | 0.72 |
| D4 robustness / non-identification | 2 | 2 | 4 | 3 | 5 | 4 | 4 | 3 | 4 | 0.66 |
| D2 finite-sample / heavy tails | 2 | 2 | 5 | 3 | 4 | 3 | 3 | 4 | 4 | 0.65 |
| D3 modular comparison | 1 | 1 | 5 | 2 | 3 | 3 | 3 | 5 | 5 | 0.57 |
| D5 allocation | 1 | 1 | 3 | 2 | 4 | 3 | 2 | 5 | 5 | 0.51 |

Gate: originality and gap are "Critical"; only D1 reaches 3 on both, and only conditionally on C1 being open. D4 and D2 differ by less than scoring noise.

| Direction | Why it might be original | Why it might not | Math required | Papers to study | Eventual computation | What could make it fail |
|---|---|---|---|---|---|---|
| D1 | Nonparametric cut + unseen total + unbounded weights unaddressed in the sources I saw | Functional BvM may make it a lemma; Das–Kennedy–Jewell frequentist; Sabbagh–Stephens; Breunig–Liu–Yu | smooth-functional BvM, empirical processes, Gaussian-process contraction | #1, #10–#14 + Castillo–Rousseau 2015 + Castillo–Nickl | small exact/fast coverage checks only after a theorem | N2 turns out routine or false; first-stage rates insufficient |
| D2 | second-order matching prior for NB⊗Beta sum uncharted in my search | classical Welch–Peers machinery; K=1 coverage already fine | Edgeworth expansions with lattice terms | Datta–Mukerjee, Brown–Cai–DasGupta, #15 | exact enumeration (cheap) | matching prior does not exist uniformly in c/v; gain is cosmetic |
| D4 | honest-width cut intervals for set-identified totals | Manski; Giacomini–Kitagawa; pattern-mixture sensitivity analysis | partial identification, robust Bayes | #22, Daniels–Hogan (*recalled*) | none beyond sensitivity grids | reduces to known sensitivity analysis |
| D3 | none beyond Prop. 7 | feedback-term principle, Pompe | – | #1, #7 | none | — |
| D5 | none | Neyman 1934; Amorim; Mendelson–Elliott | convex optimisation | #20, #21 | none | — |

**Selected (at most two): primary D1 restricted to C1 (CONJECTURAL); secondary D2** — chosen over D4 because D2 shares the vanishing-positivity/heavy-tail mathematics with C1's open step N2 and has clearer, cheaper tests, whereas D4's theorems are essentially in the literature. D3, D5 are retained only as short sections of an expository note.

## Part VI. Transfer between the two programmes

Original project → dark-siren: the uncertainty decomposition (M2) and the allocation formula (M6) transfer formally if the event likelihood replaces the outcome model; the conditional-vs-unconditional distinction (docs/phase5, F3) transfers. Prop. 7 does not. Dark-siren → original: the ρ regime analysis maps to c/v; the finding that arm E is joint not cut is repository-specific. No unification; titles, targets and claims remain separate.
