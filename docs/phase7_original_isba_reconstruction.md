# Phase 7 — Part I: reconstruction of the ORIGINAL ISBA project (2026-12-19)

Branch `research/isba-cut-reopening-reconstruction-20261218`. New file; no existing file, code or result modified. Gate A's NO-GO (docs/12, 2026-12-14) is preserved unchanged.
Labels: VERIFIED (I read it in the repository this session), DERIVED (my own calculation, not independently checked), SUPPORTED BY LITERATURE, CONDITIONAL, CONJECTURAL, UNRESOLVED, NOT ESTABLISHED.

Documents actually read for this part (full or targeted): `research/bayesian_modular_calibration/docs/02`, 05, 06 (headings and decision table), 07 (sections 3–8), 08 (sections 0–6), 09 (sections 1–7), 12 (sections 1–5), 16–22 (headings, results, verdicts), plus docs/10 §4 (Proposition P) on the `phaseI-pagelevel` branch earlier in this project. Docs 03, 04, 11, 13, 14, 15 (page-level audit), 23 were consulted only by heading or earlier-session reading. See the final report §13 for what remains unread.

## 1. Original question, working title, intended contribution

| Item | Content | Source / level |
|---|---|---|
| Working title (owner's, verbatim) | "Calibration of Modular Bayesian Posteriors for Finite-Population Functionals with Selection Probabilities Learned from an Independent Validation Sample." | Owner's message; VERIFIED as the owner's wording. **No original proposal document with this title exists in the repository** (searched all branches I can see); the earliest repository statements are docs/02 (Track A) and docs/09 (Track B). |
| Question | When inclusion (retention/catalogue) probabilities are learned from an independent validation sample, does a modular (cut) Bayesian posterior for a finite-population functional have calibrated uncertainty, and how do plug-in, cut and joint posteriors differ? | docs/02, 09, 10 |
| Intended contribution | A calibration statement for the modular posterior of finite-population totals / unseen quantities, plus exact benchmark computations. | docs/09 §2–3 (PROPOSAL/CONJECTURE), never proved |
| Targets | Track A: unseen count u = N−c (census total g(c+u)). Gate 6/7/8: finite-population total or unseen total with covariates/strata. Track B: dark-siren H0 (a **separate** programme; see §6). | docs/02, 15–17 |

## 2. Track A (the original finite-population model) — VERIFIED

Single stratum, unknown N, each unit catalogued independently with probability π; c catalogued, u = N−c unseen. Independent validation sample r | π ~ Bin(v, π). Priors π ~ Beta(a,b), N | λ ~ Poisson(λ), λ ~ Gamma(s,ρ) (s=ρ=0: scale-invariant improper). Results in docs/02:

| Result | Statement (as in docs/02) | Status |
|---|---|---|
| Prop. 1 | u \| c,π ~ NegBin(size s+c, prob (ρ+π)/(1+ρ)) | exact, elementary |
| Thm 1 | closed-form joint posterior | exact |
| Thm 2 | s=ρ=0, c≥1: c is ancillary for π (L_c(π)=1/c), so **cut = joint exactly**; for s,ρ>0 they differ for every dataset | exact (Hausdorff-moment argument for the second part) |
| Thm 3 | π\|V ~ Beta(α,β): p_cut(u)=Γ(u+c)/(Γ(c)u!)·B(α+c,β+u)/B(α,β); E[u]=cβ/(α−1) finite iff α>1; Var[u] finite iff α>2; cut variance > plug-in (Jensen), extra term c²Var(1/π); ratio → c/(π0 v) | exact; **elementary consequence of Beta–negative-binomial moments** |
| Thm 4 | finite validation frame (size M, n units): FPC (1−n/M)(1+(a+b)/M) for Var(π_F\|r) | exact |
| Prop. 5 | FPC inside the count model: ratio exactly (1−π) | exact |
| Prop. 6 | joint posterior is exactly Bayes-calibrated in the prior-averaged sense (tower property) | exact, standard |
| Boundary | Beta(1,1) prior with r=0 gives infinite posterior mean of u | exact |

Limits stated in docs/02 §5, §7: single stratum, independent Bernoulli selection, no covariate model, no outcome functional, **no frequentist-coverage theorem**, novelty "not established".

## 3. Gates 6–8 (the finite-population extensions) — VERIFIED

* Gate 6 (docs/15 spec): fixed frame U_N, covariates x_i, R_i ~ Bern(p(x_i)); validation by SRSWOR either from the same frame (V-a, which breaks independence of validation and catalogue at order f_N) or a separate frame (V-b); flexible Bayesian selection module (sieve/GP/BART) with pseudo-true f*_N; candidate cut posterior Π_cut(f,ψ) ∝ Π_1(f|D_val)Π_2(ψ|f,D_cat) normalised per f. **Specification only; no theorem.**
* Gate 7 (docs/16): exact moments; same-frame dependence Corr = √f (not f); **degeneracy**: if N and the catalogue size M are known, M/N is observed and validation adds no linear information on p̄_N.
* Gate 8 (docs/17–22): unknown stratum sizes; K=1 is classical two-sample capture–recapture; hypergeometric overlap factorisation (P2); validation not ancillary under SRS from the whole frame (P3); Chapman-type bias formulas E1–E3 proved; exact data-space coverage for K=1: cut 0.952–0.967, joint 0.944–0.972, plug-in under-covers; heterogeneity of p changes coverage < 0.0025 for the realised target with a flat prior; flat-prior joint improper at a=0. Verdict (docs/19, 22): NO-GO for confirmatory Monte Carlo, conditional GO only for exact enumeration; no novelty claimed (closest: Rivest–Yauck arXiv:2307.11705; Darroch 1961; Huggins 1989; Alho 1990; Chapman 1951 — all unverified at primary level in those docs).

## 4. Track B and Proposition P — separate programme, VERIFIED

Track B is the dark-siren H0 pipeline (parent redshift density, Bernoulli catalogue retention, validation split, arms A–E). **Implemented arm E is the h-marginal of the joint pseudo-posterior, not a cut** (BMC-024). Proposition P (docs/10 §4): conditional on H1–H3, √n_e(ĥ−h0) → N(0, V_E + aV_θ + bDΣ_cD′), coverage 2Φ(1.96/√(1+ρ))−1, ρ = bDΣ_cD′/(V_E+aV_θ). Judged a corollary (Pompe Sec. 2.4 eq. (14) + delta method + Chen–Li–Wu variance term); the unconditional-vs-conditional and b>0 issues are documented in docs/phase3_proposition_and_theory_audit.md and phase5_*. None of this is the original finite-population problem and I do not use it as such.

## 5. Decisions and their justifications — VERIFIED

| Decision | Date | Mathematical justification recorded |
|---|---|---|
| Phase 1–3: complete for the simplified model only | 12 Dec (docs/05) | Exact results are for a conjugate toy; no covariates/outcome functional |
| Phase 7 literature: **NO-GO for Track A toward Bayesian Analysis** | 13 Dec (docs/07 §8) | Claims A–D are direct consequences of Beta–NB moments, Jensen/total variance, feedback-term principle; Pompe et al. supply asymptotics; Morikawa et al. (2026) a competitor; toy model; no coverage theorem |
| Track B NO-GO as a theory paper | 13 Dec (docs/08 §6) | No unresolved problem identified; candidate C2 hard/unscoped; application not methodological |
| **Gate A NO-GO** | 14 Dec (docs/12 §4) | A: corollary; B: closed by code (no dependence beyond frame); C: standard unless sieve is novel; D: known; suggested only "Direction C: sieve selection model with modular calibration" after a targeted search |
| Gate 8: no confirmatory MC; conditional GO exact enumeration | 15 Dec (docs/19) | Prior sensitivity, unresolved derivations, literature unread |
| Phase 5/6 (this branch) | 18–19 Dec | ρ derivation; Pompe proof audit; exact finite-frame variance; recommendation NO-GO for a methods paper |

## 6. Established vs proposed; consequences of established literature

* **Established (exact, elementary):** Prop. 1, Thm 1–4, Prop. 5–6 of docs/02; Chapman-type bias; K=1 exact coverage tables.
* **Consequences of established literature:** cut–joint relation (feedback-term principle, Jacob et al., Plummer, SUPPORTED BY LITERATURE at page level per docs/15); Beta–NB moment existence; Jensen variance inflation; Proposition P (corollary of Pompe Sec. 2.4 + delta method + Chen–Li–Wu).
* **Proposed only:** the headline calibration theorem for cut posteriors of finite-population functionals with learned selection probabilities (docs/09 §3 conjecture; docs/15 Gate 6 spec). It was never stated as a theorem with assumptions in the repository before this phase.
* **NOT established anywhere in the repository:** any frequentist coverage theorem for the original model; any nonparametric/sieve first-stage theory; any optimal allocation result.

## 7. Original finite-population project vs dark-siren (Part VI)

Original project: unseen count / unseen outcome total for a finite population under independent retention with estimated probabilities; observation structure (catalogue counts, validation counts, outcomes of catalogued units). Dark-siren: posterior for H0 in which the catalogue enters through weights in an event likelihood. Differences that matter mathematically: (i) in Track A the catalogue count is *ancillary* for π under scale-invariant priors so cut = joint (Thm 2); in Track B no ancillarity argument exists and arm E ≠ cut; (ii) the Track A target is a finite-population quantity (random/fixed-N versions equivalent to first order, see phase7_mathematical_investigation M3); the Track B target is a superpopulation parameter H0; (iii) Track B's ρ is the ratio of catalogue-design variance to event+validation variance, which has no analogue in an unseen-count target. **Transfer:** (a) the uncertainty decomposition and the allocation formula (phase7 M2, M6) transfer *formally* with the event likelihood playing the outcome-model role; (b) Prop. 7 (cut = joint when the catalogue is ancillary) does not transfer; (c) the conditional-vs-unconditional distinction transfers. No unification is claimed; titles and targets stay separate.
