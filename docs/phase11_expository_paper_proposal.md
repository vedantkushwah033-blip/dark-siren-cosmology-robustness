# Phase 11 — proposal for an expository methodological benchmark paper (not a draft)

Branch `research/isba-closure-20261219`. This is a plan and an assessment. It contains **no drafted paper text, no new results, no novelty claim, and no result presented as a theorem unless the inventory marks it PROVED**. Item IDs refer to `phase11_mathematical_results_inventory.md`.

## 1. Would it have genuine value?

**Honest assessment: modest but real educational value; low methodological value; no theoretical contribution.**

| Dimension | Assessment | Evidence |
|---|---|---|
| Educational value for students/practitioners | **Moderate to high.** A single worked model where plug-in, cut and joint posteriors can be compared in closed form and exact coverage can be computed exactly is rare. The cut=joint ancillarity phenomenon (A3, D1), the O(s/v) feedback (D2), the heavy-tail/moment boundaries (A4, D5) and the variance decomposition (D3) are easy to teach and easy to get wrong in practice. | A–D inventory rows |
| Methodological value | **Low to moderate.** A decision table ("when does propagation matter?") and the non-orthogonality explanation (D9, E7) are useful, but they follow from known theory (Pompe et al., Chen–Li–Wu, Sabbagh–Stephens). | Phase 9–10 |
| Novelty | **None claimed.** Most items are elementary or published; Ma–Wang already covers the weak-positivity frequentist theory. | inventory column Lit. |
| Reproducibility/benchmark value | **Moderate**, if the exact-enumeration coverage results (B6) are re-run by an independent script and archived. They were not re-run in Phase 11. | B6 |
| Risk of overlap | Real: Rivest–Yauck (two-source Bayesian small-sample inference), Das–Kennedy–Jewell (frequentist, finite-sample), Pompe et al., Liao–Zigler. A note must position itself as exposition and benchmark, not as a new method. | Phase 6–10 literature |
| Fit with ISBA-level journals | **Poor** for original-research journals; plausible for teaching/expository outlets, an arXiv note, a student/short-course note, or a supplementary benchmark in a larger applied paper. *Specific venues must be checked; I did not verify any venue's scope or acceptance criteria.* | – |

Recommendation: **worth doing only if framed as a teaching/benchmark note, supervised by someone able to check every formula, and with an independent re-derivation/verification of each reported number.** It should not be presented as research output of ISBA-journal standard.

## 2. Working title (non-claiming)
"Plug-in, cut and joint posteriors for an unseen count with a retention probability learned from a validation sample: exact results, tail behaviour and a decision guide."

## 3. Proposed structure and what each section may contain

| § | Content | Allowed source items | Verification required before drafting | Must NOT contain |
|---|---|---|---|---|
| 1. Motivation and scope | the three-module structure (catalogue counts, validation counts, outcome); explicit statement of settings 1/2/3 (covariate availability) and V-a vs V-b | closure report §1, phase8 §5 | owner confirmation of the intended setting | claims about dark-siren H0; claims of novelty |
| 2. Model and notation | Track A model, priors, definitions of plug-in/cut/joint (cut defined with Z(θ) where a nuisance density is involved) | A1–A2, phase4 decisions | notation check against docs/02 | the dark-siren arm E called "cut" |
| 3. Exact results | Prop. 1, Thm 1, closed forms; Thm 3 (beta-negative-binomial, moments), boundary α>1, α>2 | A1–A5 | independent hand re-derivation; test against numerical integration | any asymptotic claim |
| 4. When do the procedures coincide? | Thm 2 / Prop. 7 (ancillarity, c_k≥1, fails if some c_k=0); proper-prior feedback O(s/v) labelled DERIVED | A3, D1, D2 | formal proof of D2 (currently a Fisher-information order argument) | statement that cut=joint in general |
| 5. Uncertainty decomposition | components (a)–(d), assumptions MAR-cell, cut structure, V-b; double-counting discussion; Henmi–Eguchi caution | D3 | symbolic check of the identity; literature check of Henmi–Eguchi (summary-level only) | claims for V-a |
| 6. Finite-sample behaviour | tail probabilities (infinite mean/variance), exact K=1 coverage tables (cut vs joint vs plug-in) | D5, B6 | **independent exact re-computation** (new script requires owner permission); document that heavy tails cost width stability, not coverage, in K=1 | generalisation beyond K=1 and the stated priors |
| 7. Calibration, honestly | Prop. C as a CLT-level statement with its assumptions and stated gap (no rates); posterior probability vs repeated-sampling coverage; conditional vs unconditional | D4, A8 | write a complete proof or label as sketch | "calibration theorem"; Conjecture C1 as a result |
| 8. Robustness and limits | non-identification (Manski bound with corrected width), misspecification bias formula, non-orthogonality and why propagation is first order | D6, D7, D9, E6 | owner confirms setting 3; check bounds | claims about sensitivity-analysis methods as new |
| 9. Positioning in the literature | Pompe et al., Chen–Li–Wu, Ma–Wang, Sabbagh–Stephens, Breunig–Liu–Yu, Ray–van der Vaart, Ritov et al., Das–Kennedy–Jewell, Rivest–Yauck, Liao–Zigler; one table | Phase 6, 9, 10 matrices | read the "unread" parts listed in closure report §4 before citing | statements about content not read |
| 10. Weak positivity: a pointer, not a result | state that trimming rates and non-Gaussian limits are in the frequentist literature (Ma–Wang), that the Bayesian version is open/unknown to the authors, and list the heuristic E4–E5 as *remarks* | E3–E5 | full Khan–Tamer and Moss–Rousseau reading | any claim that the Bayesian case is solved or new |
| 11. Practical guide | a one-page decision table: setting 1/2/3, ancillarity, v vs c, prior propriety, positivity | inventory | consistency with §3–8 | recommendations not backed by an item |
| 12. Reproducibility | list of scripts, exact commands, test status, data/no-data statement, accurate AI-use disclosure | repository | independent environment run | undisclosed AI use |

Suggested length: 12–18 pages; 3–4 tables; 2–3 figures (variance decomposition schematic, tail probability curve, exact coverage vs v). Figures to be generated only from exact/closed-form computations, after owner approval of any new script.

## 4. Required work before any drafting (none started)
1. Owner decisions: setting (1/2/3), V-a vs V-b scope, whether to include outcomes (D3) or restrict to counts (A–D1, D5).
2. Independent verification of each formula used: (i) re-derive by hand with a second reader; (ii) symbolic/numerical check against existing tests in the repository; (iii) re-run exact enumeration for B6 only with owner permission for any new script.
3. Complete the unread literature in closure report §4 that bears on claims made in §9–10 of the paper (Khan–Tamer, Moss–Rousseau, Rivest–Yauck full text, Das et al. Thm 4).
4. Supervisor review (first-year student-led project; theoretical statements should be checked by someone experienced).
5. Venue check (scope, expository acceptability, AI-use policy).
6. A written claims register: every statement tagged with an inventory ID and its status; anything CONJECTURAL/UNRESOLVED appears only in a clearly labelled "open questions" section.

## 5. Claims policy for the paper
* Allowed: PROVED items with complete proofs; DERIVED items labelled as derivations with stated assumptions; exact numerical results with reproducible provenance; clearly attributed published results.
* Not allowed: originality statements; Conjecture C1, E4–E5 as theorems; Proposition P as verified; any statement about dark-siren H0 or about outcome totals unless the model is defined and verified; any use of "calibration theorem" without a proof.
* AI-use disclosure: accurate; this work was done with Claude (Anthropic).

## 6. Go / no-go for this proposal
**Conditional GO to *plan* (this document), not to draft.** Drafting should start only after §4 items 1–2 are done and a supervisor agrees the educational scope is worthwhile. If the owner prefers, the alternative is to archive the project as a closed research record with the inventory and closure report as the final deliverable.
