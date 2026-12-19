# Phase 11 — inventory of mathematical results (Phases 1–10)

Branch `research/isba-closure-20261219` (from `4e8b0cd8`). New file; nothing existing modified. No originality is claimed for any item.

**Columns.** *Status*: PROVED (short complete argument written in the repository), DERIVED (my calculation, not independently checked), VERIFIED-NUM (a number reproduced by a stated computation), CONDITIONAL, CONJECTURAL, UNRESOLVED. *Lit.*: **R** = reproduces or is a direct consequence of published/standard theory (as far as I could check), **S** = standard/elementary with no specific citation found, **?** = literature status not established. *Check level*: **A** = argument reread this phase against the cited file text only; **B** = also checked by a numerical or symbolic calculation recorded in the repository; **C** = not independently re-derived in Phase 11 (relies on the earlier phase). No item has been checked by a person other than the author team.

## A. Track A model (docs/02; original single-stratum model)

| ID | Result | Status | Lit. | Check | Notes |
|---|---|---|---|---|---|
| A1 | Prop. 1: u\|c,π ~ NegBin(s+c, (ρ+π)/(1+ρ)) | PROVED | S | A | Poisson thinning |
| A2 | Thm 1: closed-form joint posterior | PROVED | S | A | conjugacy |
| A3 | Thm 2: s=ρ=0, c≥1 ⇒ c ancillary for π, cut = joint; s,ρ>0 ⇒ differ for every dataset | PROVED | S (ancillarity) | A | second part via moment argument |
| A4 | Thm 3: p_cut(u) beta-negative-binomial; E[u]=cβ/(α−1) iff α>1; Var finite iff α>2; cut variance > plug-in; ratio → c/(π0 v) | PROVED | S/R | A | Beta–NB moment facts |
| A5 | Beta(1,1), r=0 ⇒ infinite posterior mean of u | PROVED | S | A | corollary of A4 |
| A6 | Thm 4: finite validation frame FPC (1−n/M)(1+(a+b)/M) | PROVED | R? (standard finite-population Bayes) | A | |
| A7 | Prop. 5: FPC inside the count model, ratio (1−π) | PROVED | S | A | |
| A8 | Prop. 6: joint posterior exactly Bayes-calibrated in the prior-averaged sense | PROVED | R (tower property) | A | not frequentist coverage |

## B. Gates 6–8 (finite-population extensions; docs/15–22)

| ID | Result | Status | Lit. | Check |
|---|---|---|---|---|
| B1 | same-frame (V-a) validation/catalogue dependence: Corr = √f, not f, for constant p | DERIVED | S | C |
| B2 | if N and M known, M/N observed and validation adds no linear information on p̄_N (BMC-031) | DERIVED | S | C |
| B3 | P1: uniform θ ⇒ P(M\|N)=1/(N+1); P2: hypergeometric overlap factorisation independent of θ; P3: validation not ancillary | PROVED (as written in docs/17–18) | S | C |
| B4 | Chapman-type bias formulas E1–E3 | PROVED (docs/20) | R (Chapman 1951, unverified) | C |
| B5 | module-allocation relations R-A1–R-A4 | PROVED (docs/21) | S | C |
| B6 | exact data-space coverage K=1: cut 0.952–0.967, joint 0.944–0.972, plug-in under-covers; heterogeneity effect <0.0025 | VERIFIED-NUM (exact enumeration, docs/21) | ? | C — not re-run in Phase 11 |
| B7 | Gate 8 verdict: NO-GO for confirmatory Monte Carlo, conditional GO exact enumeration | decision | – | – |

## C. Track B and Proposition P (dark-siren; separate programme)

| ID | Result | Status | Lit. | Check |
|---|---|---|---|---|
| C1 | Prop. P (docs/10 §4): √n_e(ĥ−h0)→N(0,V_E+aV_θ+bDΣ_cD′), coverage 2Φ(1.96/√(1+ρ))−1 | CONDITIONAL on H1–H3; judged a corollary | R (Pompe §2.4 eq. 14 + delta method + Chen–Li–Wu variance) | A |
| C2 | audit issues of P: φ0 must be a frame functional; b>0 conflicts with n_e/N→0; H1 hides information equalities; H2 fails for floor DGP/degree-1 with γ≠0; conditional-on-catalogue coverage has an O(n_c^{-1/2}) offset | DERIVED | S | A (phase3) |
| C3 | implemented arm E is the h-marginal of the joint pseudo-posterior, not a cut (BMC-024) | VERIFIED from code reading | – | A |
| C4 | cut and joint share q(h\|θ); θ-marginals p_V vs p_V·Z/Z̄ | DERIVED | R (Plummer, Jacob et al.) | A |
| C5 | Gaussian-regime Var_cut vs Var_J gap ≥0, relative gap ≈a²c² | DERIVED | R-type | A |
| C6 | ρ values (e.g. 0.506 → predicted coverage 0.890 at N=1200,n_e=30,n_val=300) | VERIFIED-NUM by `rho_delta_method.py` (deterministic quadrature; owner has not yet decided to keep it) | – | B |
| C7 | exact catalogue-design variance numerator Σ((1−π_i)/π_i)w_i²(ψ_i−μ_U)² under Bernoulli retention | DERIVED | R (Horvitz–Thompson type) | A |
| C8 | Pompe Thm 4 is deterministic; adaptation only to catalogue-specific pseudo-true target; PBMI lacks catalogue-weight noise | DERIVED from partial reading | – | C; Lemmas 3–4, B.3.3–B.5 unread |

## D. Phase 7 derivations (original-project directions)

| ID | Result | Status | Lit. | Check |
|---|---|---|---|---|
| D1 | Prop. 7: independent 1/N priors, any π-prior, K strata, all c_k≥1 ⇒ cut = joint; fails if some c_k=0 | PROVED (3 lines: Σ_N C(N,c)π^c(1−π)^{N−c}/N=1/c) | S (generalises A3) | A |
| D2 | proper Gamma(s,ρ) prior: catalogue Fisher information on π is s/(π(π+ρ)), feedback relative size s(1−π)/(v(π+ρ))=O(s/v) | DERIVED | S | A |
| D3 | additive posterior-variance decomposition (a) outcome noise, (b) count noise, (c) validation, (d) outcome parameter, under MAR-cell + cut + V-b | DERIVED | S (total-variance decomposition) | A |
| D4 | Prop. C: K=1 cut interval coverage → 1−α as Nπ→∞, v→∞; common variance N²(1−π)/(πv)+N(1−π)/π | DERIVED (CLT-level sketch, no rates) | R-type | A |
| D5 | P(r=0), P(r≤1) table for infinite mean/variance (v=50,π=0.05: 0.077/0.279; v=100: 0.006/0.037) | VERIFIED-NUM (one-line binomial calculation, not stored as a file) | S | B (not reproducible from a repository file) |
| D6 | non-identification of the unseen total without MAR; Manski-type bounds | PROVED (elementary) | R (Manski) | A |
| D7 | bias-induced coverage Φ(z−δ)−Φ(−z−δ), δ=bias/sd | DERIVED | S | A |
| D8 | Neyman-type allocation v_k ∝ c_k\|μ_k\|√((1−π_k)/(π_k³κ_k)) | DERIVED | R (Neyman; Amorim et al. 2021 summary-level; Mendelson–Elliott 2026 summary-level) | A |
| D9 | unseen total is non-orthogonal in π (∂ψ/∂π̃=−Ry/π̃², expectation −E[y\|R=1]/π) | DERIVED | consistent with Sabbagh–Stephens Sec. 5 (read) | A |
| D10 | Conjecture C1: BvM/coverage for the non-parametric cut posterior of an unseen total | CONJECTURAL | ? | – |

## E. Phases 8–10

| ID | Result | Status | Lit. | Check |
|---|---|---|---|---|
| E1 | efficient cut variance V_c=(N²/v)E_f[m²(1−π)/π]; reduces to Track A formula for constant π,m | DERIVED (heuristic linearisation, no remainder control) | R-type | A |
| E2 | conditions T1–T4 (finite E[(1−π)/π], E[m²(1−π)/π], Lyapunov E[π^{-(1+δ)}], remainder/undersmoothing s>d/2) | DERIVED/CONDITIONAL, not a theorem | consistent with Das et al., Breunig–Liu–Yu, Ray–van der Vaart | A |
| E3 | for π(x)≍\|x−x0\|^a: finite efficient variance iff a<d; γ0=1+d/a | DERIVED | R (Ma–Wang Assumption 1/Thm 1) | A |
| E4 | trimming threshold t≍v^{−a/(a+d)} and width ≍N v^{−d/(a+d)} | DERIVED heuristic; **coincides with Ma–Wang b†≍n^{−1/γ0} and bias P[e≤b†]** | R | A |
| E5 | validation-noise term dominates design noise by factor N/v when v≪N (weak positivity) | DERIVED heuristic | ? (only structural difference from Ma–Wang) | A |
| E6 | identified-set audit: width Σ_k(b_k−a_k)E[u_k] for the mean functional; realised total (b−a)U; clipping; sharpness conditions | PROVED (elementary) | R (Manski) | A |
| E7 | Sabbagh–Stephens: "cutting feedback" = plug-in of ĥ; non-orthogonal ⇒ posterior omits nuisance variance, coverage inadequate | VERIFIED (extraction of full text, Sec. 3.1, 5.1, Thm 3) | – | – |
| E8 | covariate-availability dichotomy: orthogonal estimator exists only if covariates observed for all frame units (setting 2, not established) | CONDITIONAL | – | – |

## F. Unresolved items
1. Whether the Bayesian cut posterior with a non-parametric selection prior is calibrated under vanishing positivity (C1 weak-positivity part): no source found treats it; Ritov et al. suggest failure for some functionals; UNRESOLVED.
2. Second-order probability-matching prior for the NB⊗Beta sum, uniformly in c/v: UNRESOLVED; classical machinery (Welch–Peers, Datta–Mukerjee, recalled) not read.
3. Rates in D4/E1: no formal proof of CLT, no remainder bounds.
4. Proposition P: unconditional vs conditional coverage; H1–H3 unverified.
5. Khan–Tamer (2010) content beyond the abstract; Moss–Rousseau unread parts (see closure report §4).
6. F-FIXED (design-based) version of C1.
7. Whether the proposal's outcome estimands (Ȳ_N, T_N, R_N) can be given a concrete model — not defined or implemented anywhere in the repository.

## G. Error ledger (corrections made during the project)
| Item | Correction |
|---|---|
| "Proposition P is missing" | wrong; it is in docs/10 §4 on the phaseI-pagelevel branch |
| docs/15 title "Bernstein–von Mises for cut posteriors / Pompe & Jacob" | labelling error; actual paper is Pompe–Kasprzak–Jacob, arXiv:2110.11149 (left unedited) |
| design doc §5 "modular arm" | mislabelled; implemented arm E is joint (BMC-024) |
| Phase 7 wording "Sabbagh–Stephens: cut valid under orthogonality" | corrected: their "cut" is plug-in of a point estimate (Phase 9) |
| Phase 7 table entry titles/authors (Heng–Shen–Guo full title, Wang–Kim–Yang title, Plummer, Carmona–Nicholls) | replaced by "not verified" markers |
| Pompe line ranges in phase6 audit | marked approximate |
| finite-difference check of host-measure derivative | baseline offset fixed (phase5) |
| "Phase 8: orthogonality dichotomy" | restated in Phase 10 as conditional on setting (2), which is not established |
