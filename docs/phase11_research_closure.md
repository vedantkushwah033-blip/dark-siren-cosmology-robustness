# Phase 11 — research-closure audit of the original ISBA investigation (Phases 1–10)

Branch `research/isba-closure-20261219` (created from `4e8b0cd8`; the main branch was not touched; remote default branch is `main` at `c0b2e83f`). New files only. No simulation, code change, deletion, history rewrite or manuscript. Companion files: `phase11_mathematical_results_inventory.md`, `phase11_expository_paper_proposal.md`.

## 1. Decision recorded
* The owner's instruction (19 Dec 2026, 21:35 IST): agree that no original theorem has been established; close the theorem project and document it.
* Phase 10 recommendation A (stop the theorem project) is adopted as the closure decision **on the evidence listed in §4 and in Phase 10 §5**. Gate A's NO-GO (docs/12, 2026-12-14) is unchanged and was never overturned.
* **No originality is claimed anywhere in the project.** Several items are exact and correct as stated; none is shown to be new, and most reproduce or follow from published/standard theory.

## 2. What was done, phase by phase

| Phase | Content | Principal files (branch `research/isba-cut-reopening-reconstruction-20261218`, commits) | Outcome |
|---|---|---|---|
| 1 | Original modular-calibration project: Track A exact model, Track B dark-siren pipeline, Gate A | `research/bayesian_modular_calibration/docs/02–12` (earlier branches) | Gate A NO-GO (14 Dec) |
| 2 | Read-only audit of the audited branch (`4c512e03`) and implementation consistency | `docs/phase2_implementation_consistency_report.md` (`a4c3ad4c`) | arm E ≠ cut; no code changed |
| 3 | Reconstruction; audit of Proposition P and Pompe assumptions | `phase3_*` (`603da181`) | P is a corollary; issues recorded |
| 4 | Inferential framework decisions (cut definition, Z(θ), conditional vs unconditional) | `phase4_inferential_framework_decision.md` | decisions F1–F3 |
| 5 | Delta-method derivation of ρ; evidence report | `phase5_*`, `research/isba_reopening/rho_delta_method.py` (+json) | ρ regime conflicts with P's assumptions |
| 6 | Pompe proof audit; literature matrix; cut-vs-joint variance gap; exact finite-frame variance; ISBA vs dark-siren separation | `phase6_*` (`c92b5358`) | recommendation NO-GO for a methods paper |
| 7 | Original ISBA reconstruction; five directions; candidate Conjecture C1 | `phase7_*` (`e7e078f6`) | no original theorem found; Prop. 7 etc. elementary |
| 8 | C1 conditions; identified-set audit; model questions | `phase8_*` (`f431ff3b`) | C1 incremental under strong positivity |
| 9 | Sabbagh–Stephens and Breunig–Liu–Yu read; proposal vs repository | `phase9_*` (`805cbdf0`) | S–S does not cover C1; proposal's estimands never implemented |
| 10 | Khan–Tamer, Crump et al., Ma–Wang, Ray–van der Vaart, Ritov et al., Moss–Rousseau supplement, Das et al. | `phase10_*` (`4e8b0cd8`) | Ma–Wang already gives the frequentist trimming/coverage theory; recommendation A |

## 3. Established, reproduced, unresolved (summary; full table in the inventory)
* **Established (exact and elementary; checked by rereading, not by a third party):** Track A closed forms and moment boundaries (A1–A8); Prop. 7 (cut = joint under independent 1/N priors for any π-prior, c_k≥1); additive variance decomposition (under MAR-cell, cut structure, separate validation frame); Manski-type non-identification and the corrected identified-set width; heavy-tail probabilities.
* **Reproduce or follow from existing literature:** Proposition P (Pompe §2.4 + delta method + Chen–Li–Wu); cut–joint relations (Plummer, Jacob et al., Pompe); estimated-weight variance term (Chen–Li–Wu); trimming rate and bias–variance trade-off in the weak-positivity regime (Ma–Wang Thm 1, Lemma 2, Sec. 3.1) — my heuristic and theirs agree; Neyman allocation (Neyman; Amorim et al.); identified sets (Manski).
* **Unresolved / not established:** Conjecture C1 (non-parametric cut posterior of an unseen total under vanishing positivity, Bayesian calibration); second-order probability matching for the NB⊗Beta sum; the N/v domination of the validation term as a *rigorous* statement; unconditional coverage in Track B; the proposal's outcome-total estimands.

## 4. Limitations of the literature review (must accompany any use of this project)

1. **Access.** Shell access to arxiv.org and publishers was blocked. Papers outside the owner's uploads were reached through WebFetch, which returns **model-written extractions of page text, not verbatim PDFs, without page numbers**. "VERIFIED" for those sources means "as extracted".
2. **Khan & Tamer (2010), Econometrica 78(6):2021–2042, doi 10.3982/ECTA7372: only the abstract was read** (garbled; the exponent of the slow rate was missing). Their assumptions, theorems, estimands, rates, any trimming and any impossibility results are **unread**. All statements about them are limited to: root-n estimation fails when arbitrarily large weights are needed for identification; the rate depends on tail conditions. The Phase 7–10 remark that the irregular IPW phenomenon "is known" rests on this abstract plus Ma–Wang's framing.
3. **Moss & Rousseau (EJS 18(1):1815–1886, 2024, doi 10.1214/23-EJS2201): incompletely read.** Read: first ≈100k characters of the arXiv text (main text), characters ≈100k–200k of the supplement (Theorem S2.7 conditions, end of Theorem 6 argument), and the landing page (the file `NIG.pdf` supplied by the owner contains only the landing page). **Unread:** the last ≈28k characters of the fetched copy (the fetched length was reported inconsistently, 228k vs 267k characters, so I cannot say which parts of the paper this misses), the proof of Theorem 5, the first part of Supplement S1–S2. The statement "no second-stage BvM or coverage result in the paper" is therefore **NOT ESTABLISHED to the standard of a full reading**; it is what the read portions show.
4. **Other incomplete readings:** Ma–Wang Supplementary Material (ATT, estimating equations, simulations, proofs) unread; Crump et al. read as a 2006 working-paper extraction, not the published Biometrika version; Das–Kennedy–Jewell Theorem 4 formal statement and proofs of Thms 2–3 not seen; Ray–van der Vaart proofs and last ≈55k characters unread; Breunig–Liu–Yu appendix proofs only sampled; Pompe–Kasprzak–Jacob Lemmas 3–4 and B.3.3–B.5 unread; Heng–Shen–Guo last ≈49k characters unread; Frazier–Nott, Carmona–Nicholls, Wang–Kim–Yang, Rivest–Yauck (proofs), Deng et al. (≈72% unread) at abstract/summary level; Giacomini–Kitagawa, Henmi–Eguchi, Amorim et al., Mendelson–Elliott at summary level.
5. **Recalled, never accessed:** Castillo–Rousseau (2015), Castillo–Nickl, Welch–Peers (1963), Datta–Mukerjee (2004), Brown–Cai–DasGupta (2001), Manski, Chaloner–Verdinelli, Ghosh–Meeden, Zigler et al. 2013, Si–Pillai–Gelman, Savitsky–Toth (listing only), Robins–Ritov 1997. No claim in the project should cite these without checking.
6. **Search method.** A handful of targeted web searches (US-only search tool), no systematic database search (no Scopus/Web of Science/MathSciNet/Google Scholar citation chasing), no forward-citation search of Pompe et al., Ma–Wang or Moss–Rousseau. Absence of a result in these searches is not evidence of absence. In particular the claims "I did not find a Bayesian treatment of the irregular regime" and "no probability-matching treatment for capture–recapture" are search-limited.
7. **Not obtained:** the original proposal as a single dated document (the owner's prompts in the attachments are the only statement of it); Ritov et al. was read, but the competitor Morikawa et al. was read only in part.
8. **Dates/versions.** arXiv version differences (e.g. Breunig–Liu–Yu v3 summaries vs v6 text; Pompe v4) were not systematically reconciled.

## 5. Repository integrity statement
* Branches preserved: audited branch `4c512e03`; modular-calibration line (`5afeaa0d`, gateA `3859ec0c`, phase1-3 `61e97a54`, phase1-audit-gate1 `97c6ab83`, phase7-literature `bb3e0e65`, trackb-feasibility `13c73a02`, trackb-formalisation `6ec4aad5`); reopening branch `research/isba-cut-reopening-reconstruction-20261218` (tip `4e8b0cd8`); USRESP branch untouched.
* No file deleted, no history rewritten, no merge, no force-push, no main-branch change (verified: remote `main` is `c0b2e83f`; all pushes in this project targeted research branches).
* **Pending owner decision (unchanged):** keep or remove `research/isba_reopening/rho_delta_method.py` — recommendation: keep (reproducibility of the Phase 5 ρ table; deterministic; imports nothing from the repository; modifies no existing code). It is not deleted.
* Previously issued reports were not edited, except for marking approximate line ranges in `phase6_pompe_proof_audit.md`.

## 6. Reopening criteria (what would justify reopening the theorem question)
A precisely stated Bayesian target (e.g. uniform calibration of cut credible sets for Σ_C(1−π)/π·m under π(x)≍|x−x0|^a, a>d, v≪N) **and** (i) the full Khan–Tamer and Moss–Rousseau texts read with no covering result, (ii) a supervisor experienced in nonparametric Bayesian asymptotics, (iii) an owner decision on the estimand and on covariate availability (setting 3: unseen-unit covariates unavailable — established for the coded pipeline only). Without these, no further mathematics is recommended.

## 7. Items needing the owner
1. Keep or remove `rho_delta_method.py`.
2. Decide whether to pursue the expository paper (see proposal) and who supervises.
3. Confirm the intended application setting (covariate availability category 1/2/3) and whether any real dataset is intended.
4. Dark-siren replicated-catalogue pilot: remains **not approved and not begun**.
5. AI-use disclosure: any outward-facing document must state accurately that this work was carried out with Claude (Anthropic); this follows the owner's earlier instruction not to claim AI was not used.
