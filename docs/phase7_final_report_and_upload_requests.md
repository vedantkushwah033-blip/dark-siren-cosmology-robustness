# Phase 7 — Final investigation report: the ORIGINAL ISBA project (2026-12-19)

Branch `research/isba-cut-reopening-reconstruction-20261218`. Companion files: `phase7_original_isba_reconstruction.md` (Part I, VI), `phase7_literature_investigation.md` (Part III), `phase7_mathematical_investigation.md` (Parts II, IV, V). No code, no simulation, no manuscript, no historical file changed; Gate A NO-GO preserved.

## 1. Executive summary

* **Is there a genuinely original, ISBA-level theorem available?** Not established. Most of what the original project contains (Track A closed forms, cut=joint under scale-invariant priors, FPC, Jensen variance inflation, Beta–NB moment boundaries) is exact but elementary or a consequence of known results (VERIFIED, docs/02; SUPPORTED BY LITERATURE). The calibration statement for the original model is a CLT-level corollary (DERIVED, M3).
* **Strongest candidate for something new:** Conjecture C1 — a BvM/coverage theorem for the cut posterior of a finite-population unseen total with a non-parametric selection module and weights 1/π that may be unbounded (vanishing positivity). It is CONJECTURAL and UNRESOLVED; it may be routine given functional-BvM theory I have not read.
* **Newly relevant literature** found this round that sharpens the picture: Das–Kennedy–Jewell (doubly robust capture-recapture, frequentist, finite-sample), Sabbagh–Stephens 2026 (cutting feedback valid under Neyman orthogonality), Breunig–Liu–Yu (BvM + coverage with estimated propensity), Yiu–Fong–Holmes–Rousseau 2025, Moss–Rousseau (cut contraction, non-parametric), Mendelson–Elliott 2026 and Amorim et al. 2021 (allocation). All at summary level.
* **Decision:** NO-GO for a theorem paper on current evidence; CONDITIONAL GO only for a bounded, non-computational stage (literature upload + hand derivation of C1's step N2), described in §17.

## 2. Reconstruction of the original ISBA project
See `phase7_original_isba_reconstruction.md`. Key points: working title preserved verbatim; **no original proposal document exists in the repository** (earliest statements are docs/02 and docs/09); Track A is a single-stratum Beta/Poisson/Gamma model; the headline calibration theorem was never stated with assumptions before this phase.

## 3. Existing theoretical results and limitations
Docs/02 Props 1, 5, 6; Thms 1–4: exact (VERIFIED). Limits: one stratum, no covariates, no outcome functional, no coverage theorem. Gate 8: exact K=1 coverage (cut 0.952–0.967; joint 0.944–0.972) and Chapman-type bias formulas. Proposition P (docs/10 §4) is a Track B corollary with unresolved conditional/unconditional and b>0 issues.

## 4. Literature review
See `phase7_literature_investigation.md`: 24 entries with access level; closest five: Pompe–Kasprzak–Jacob; Das–Kennedy–Jewell; Chen–Li–Wu / Heng–Shen–Guo; Liao–Zigler; Sabbagh–Stephens with Breunig–Liu–Yu and Moss–Rousseau.

## 5. Five directions — one-line status
D1 calibration theory: corollary for parametric/K=1 (DERIVED); open candidate only for non-parametric + unbounded weights (C1, CONJECTURAL). D2 finite-sample: heavy tails and sparse strata quantified (DERIVED); second-order matching prior UNRESOLVED. D3 modular comparison: Prop. 7 (PROVED, elementary) and O(s/v) feedback (DERIVED); not original. D4 robustness: non-identification and bias-coverage formulas (PROVED/DERIVED, classical). D5 allocation: Neyman-type formula (DERIVED), prior art exists.

## 6. Mathematical investigation
`phase7_mathematical_investigation.md` M1–M7.

## 7. Candidate theorem statements
* **Prop. 7 (PROVED, elementary):** cut = joint for any π-prior and K strata under independent 1/N priors when all c_k ≥ 1; fails if some c_k=0.
* **Prop. C (DERIVED, CLT-level):** K=1 cut interval for u has coverage → 1−α as Nπ→∞, v→∞ at any rates; common variance s²=N²(1−π)/(πv)+N(1−π)/π.
* **Variance decomposition (DERIVED):** four additive posterior-variance components (a)–(d); valid under MAR-cell, cut/ancillarity and V-b.
* **Non-identification (PROVED):** unseen-total identified set has width (b−a)E[u] without MAR.
* **Conjecture C1 (CONJECTURAL):** BvM/coverage for the non-parametric cut posterior of the unseen total; assumptions A1–A6; new work N1–N4.

## 8. Novelty assessment
| Item | Assessment |
|---|---|
| Track A closed forms | NOT original (exact but elementary; docs/07) |
| Prop. 7 | NOT original in substance (ancillarity under scale-invariant priors; likely known in capture-recapture); literature check needed |
| Prop. C | NOT original (corollary of Pompe/Chen–Li–Wu type theory) |
| Variance decomposition | NOT original in substance (standard total-variance decomposition) but a useful clean statement |
| Allocation | NOT original (Neyman; Amorim et al.; Mendelson–Elliott) |
| Non-identification / sensitivity | NOT original (Manski; Giacomini–Kitagawa) |
| C1 | NOT ESTABLISHED either way; the only candidate |

## 9. Ranked research opportunities
D1 (0.72, conditional) > D4 (0.66) ≈ D2 (0.65) > D3 (0.57) > D5 (0.51); scores are judgemental. Table in M, Part V.

## 10. Recommended primary direction
D1 restricted to Conjecture C1, **conditional** on (i) the functional-BvM literature not already covering it, (ii) a hand derivation showing N2 (vanishing positivity) is non-routine. If either fails, stop and write the expository note (§16).

## 11. Recommended secondary direction
D2: second-order calibration and finite-sample behaviour of the NB⊗Beta cut posterior (including heavy-tail/positivity), because it shares the mathematics of N2 and can be tested by exact enumeration at negligible cost.

## 12. Relationship with dark-siren research
Separate programmes. Transfers: variance decomposition (formally), allocation formula (formally), conditional-vs-unconditional distinction. Non-transfer: Prop. 7; arm E is joint. The dark-siren replicated-catalogue pilot remains unapproved and untouched (cost/design in `phase6_final_report_go_no_go.md` §12).

## 13. Exact list of papers and documents to upload (Part VII)

### 13.1 PDFs (access level in brackets)
| # | Title | Authors | Year / identifier | Needed | Why | Level |
|---|---|---|---|---|---|---|
| 1 | Doubly robust capture-recapture methods for estimating population size | Das, Kennedy, Jewell | arXiv:2104.14091 | Thms 1–3, assumptions, proofs of Thm 2–3 | closest frequentist treatment of the estimated-inclusion unseen total; decides whether D1/D2 gap exists | summary of first ≈100k of 129k chars |
| 2 | Semi-parametric Bayesian inference under Neyman orthogonality | Sabbagh, Stephens | arXiv:2602.20371 | all theorems, orthogonality definition | decides whether cut/plug-in validity covers non-orthogonal unseen totals | abstract only |
| 3 | Efficient Bayesian estimation and use of cut posterior in semiparametric hidden Markov models | Moss, Rousseau | arXiv:2203.06081 / EJS 18(1), doi 10.1214/23-EJS2201 | general cut contraction theorem and its conditions | prior art for non-parametric cut theory (N2, A3) | abstract only |
| 4 | Double Robust Bayesian Inference on Average Treatment Effects | Breunig, Liu, Yu | arXiv:2211.16298 | Thm 3.1, Prop. 4.1, proofs (App. C onward) | template for BvM+coverage with estimated propensity | summary up to App. B |
| 5 | Semiparametric posterior corrections | Yiu, Fong, Holmes, Rousseau | JRSS-B 87(4):1025–1054, doi 10.1093/jrsssb/qkaf005 | Thm 1 and conditions | alternative route for BvM of a functional | summary of first ≈100k of 214k chars |
| 6 | Small Sample Inference for Two-way Capture-Recapture Experiments | Rivest, Yauck | arXiv:2307.11705 | full text | closest K=1 Bayesian work; check cut/joint and coverage statements | listing/abstract |
| 7 | Propensity Score Propagation: … | Heng, Shen, Guo | arXiv:2601.13150 | remaining ≈49k chars incl. appendix proofs | design-based propagation of estimated propensity | first ≈100k of 149k chars |
| 8 | Cutting feedback and modularized analyses in generalized Bayesian inference | Frazier, Nott | arXiv:2202.09968 | full text | modular theory | abstract |
| 9 | Carmona–Nicholls paper on semi-modular inference (exact title to be verified) | Carmona, Nicholls | arXiv:2003.06804 | full text | modular family beyond cut | abstract |
| 10 | Optimization-centric cutting feedback for semiparametric models | Tan, Nott, Frazier | arXiv:2509.18708 | full text | semiparametric cut, concentration results | partial |
| 11 | Wang–Kim–Yang paper (exact title to be verified) | Wang, Kim, Yang | Biometrika 105(1):91–102 (2018), doi 10.1093/biomet/asx073 | main text + supplement, main theorem | Bayesian informative-sampling theory named by you | abstract only |
| 12 | Two-Phase Sampling Designs for Data Validation… | Amorim, Tao, Lotspeich, Shaw, Lumley, Shepherd | JRSS-A 184(4), doi 10.1111/rssa.12689 | allocation theorems | confirm D5 prior art | summary |
| 13 | Bayesian optimal sample design for surveys with heteroscedasticity | Mendelson, Elliott | arXiv:2607.21775 | remaining ≈37k chars | confirm D5 prior art | summary |
| 14 | Pompe–Kasprzak–Jacob, Appendix B.3.3–B.5, Lemmas 3–4, A.5 examples, experiments | | arXiv:2110.11149v4 | **no upload needed** (PDF already held); I will read these sections on approval | complete the proof audit | partial full text |

### 13.2 Repository materials (exact paths)
1. The **original project proposal / specification** that contains the working title and the first statement of the intended theorem. I found none. Please attach it or tell me which branch/file holds it. Candidate locations I could not see: any `README`, `PROJECT_PLAN*`, or `docs/00_*` on `research/bayesian-modular-calibration-phaseI-pagelevel-20261214` (tip `5afeaa0d`) outside `research/bayesian_modular_calibration/docs/`.
2. `research/bayesian_modular_calibration/docs/03_REPRODUCIBILITY.md`, `04_ISSUES_REGISTER.csv`, `11_MODEL_SPECIFICATION_VERIFIED_FROM_CODE.md`, `13_RESEARCH_LOG.md`, `14_PHASE_I_ACCESS_AND_SUMMARY_LEVEL_AUDIT.md`, `15_PHASE_I_PAGE_LEVEL_LITERATURE_AUDIT.md`, `23_REPOSITORY_SOFTWARE_AUDIT.md` — I have not read these in full this phase; no upload needed, only approval to read.
3. `code/fp_modular/model.py` and `tests/` — not inspected this phase.
4. Output of `git merge-base --is-ancestor 4c512e03 5afeaa0d` run on a full (non-shallow) clone: ancestry between the audited branch and the later branch is unverified.

### 13.3 External academic material (not accessible to me)
Castillo & Rousseau (2015), "A Bernstein–von Mises theorem for smooth functionals in semiparametric models", Ann. Statist. (*recalled*); Castillo & Nickl, nonparametric BvM theorems (*recalled*; one search hit, arXiv:1208.3862, title "Nonparametric Bernstein–von Mises theorems in Gaussian white noise"); Welch & Peers (1963) JRSS-B; Datta & Mukerjee (2004) *Probability Matching Priors: Higher Order Asymptotics* (*recalled*); Brown, Cai, DasGupta (2001) Stat. Sci. (*recalled*); Manski (1989/2003) partial identification; Chaloner & Verdinelli (1995) Bayesian experimental design (*recalled*); Ghosh & Meeden (1997) *Bayesian Methods for Finite Population Sampling* (*recalled*). Only upload those you can actually obtain; the first three are most important.

### 13.4 Clarifying questions (only the necessary ones)
1. **Are the covariates of the unseen units observed in the intended application** (i.e. is there a frame with x for every unit)? If yes, M5 shows π is unnecessary under MAR and the project's premise changes.
2. Is the validation sample intended to come from the **same frame** as the catalogue (V-a) or a **separate** one (V-b)? The theory differs (Corr=√f).
3. Is the target the **unseen count** or an **unseen outcome total**? The second needs MAR-cell and an outcome module.
4. Is there a **real dataset or application** in mind, or is the contribution intended to be purely theoretical?

## 14. Outstanding mathematical problems
(1) C1 steps N1–N4; (2) existence of a second-order probability-matching prior for the NB⊗Beta sum uniformly in c/v; (3) whether Sabbagh–Stephens' orthogonality result covers any DR construction available when unseen-unit covariates are unknown; (4) literature status of Prop. 7 in capture-recapture; (5) F-FIXED version of C1; (6) conditional-on-catalogue vs unconditional coverage offset (carried from Phase 3, Track B).

## 15. Computational work eventually required
None now. If C1 survives: small deterministic or exact checks (e.g. exact enumeration for K=1,2; closed-form integration for GP-free sieve toy) — each would be proposed with purpose and cost for separate approval. The Track B replicated-catalogue pilot is a separate matter, not recommended by this report. **No new script is requested at this time.**

## 16. Realistic publication strategy
1. Most realistic: an **expository/benchmark note** collecting Track A exact results, Prop. 7, the variance decomposition, the heavy-tail table and the Neyman-type allocation, framed explicitly as exact benchmarks for modular-Bayes calibration (no novelty claim beyond organisation). Suitable for an arXiv preprint and teaching/benchmark-oriented outlets; a venue should be chosen only after the literature check.
2. A theory paper only if C1 (or the D2 matching question) is shown open and N2 is non-routine; that would require supervision by someone experienced in Bayesian asymptotics.
3. Do not target a top Bayesian journal on present evidence.

## 17. Final GO / NO-GO
* **NO-GO** for a methods/theorem paper (Gate A NO-GO stands; this investigation did not overturn it).
* **NO-GO** for any new simulation or the replicated-catalogue pilot.
* **CONDITIONAL GO (non-computational, bounded):** (a) you upload items 13.1 #1–#3 (and #4, #6 if possible); (b) I read them and the remaining Pompe sections; (c) I attempt the hand derivation of N2 for a toy (Beta-type vanishing positivity) and report within one document whether C1 is routine, open or false. **Stop rule:** if Das–Kennedy–Jewell, Sabbagh–Stephens or a functional-BvM result already covers C1, or N2 is routine, I will recommend stopping and writing the expository note only.

## New files created (this phase)
`docs/phase7_original_isba_reconstruction.md`, `docs/phase7_literature_investigation.md`, `docs/phase7_mathematical_investigation.md`, `docs/phase7_final_report_and_upload_requests.md` (all new; nothing existing modified).
