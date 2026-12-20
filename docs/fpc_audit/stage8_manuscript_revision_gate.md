# Stage 8 — Manuscript revision: gate decision and exact edit specification (manuscript NOT rewritten)

Gate status: Stages 1,2,3,4,5,7 resolved at the stated confidence levels; Stage 6 needs your decision; Berger (2025) full text and Binder/Fuller not read. Per your instruction not to rewrite prematurely, this file lists the edits that the verified results *require*, so the rewrite can proceed deterministically once you answer the open decisions.

## Mandatory corrections (supported by Stages 1–3, 7)
1. Title/abstract/introduction: remove any implication of a new principle; add AAIW (2020) and Berger (2025, 2022), Binder (1983, after reading), Kim–Kim (2007), Newey–McFadden as closest prior art; state contribution as bounded extension/exposition.
2. §4.1 "Reading Lemma 4 (3)": delete the claim that the lemma's remainder explains the 6–20% variance deficit; explain that the deficit is bias of the plug-in HC0 sandwich (order p/n); note the true remainder in Var β̂ is O(n⁻²) in the exact toy case. Add dimension p to constants; give K=b³/(6√3).
3. Lemma 4: add the truncated unpenalised version (δ1_G) as Lemma 4′, since the study uses the unpenalised MLE.
4. Prop 5(c): replace by 5(c′) (truncated estimator) with proof from Stage 2; state the exact non-existence probability [C(N₀,n)+C(N₁,n)]/C(M,n) for intercept-only and cite the paper2 exact 1-D result (after independent check); add that A_F⪰λI, ‖φ‖≤b must hold uniformly.
5. Theorem 7 / Remark 1: replace by Theorem 7′ and the repaired remark (Stage 3), include the toy exact decomposition as an illustration (clearly labelled toy/shrinkage estimator).
6. §5/Appendix C: relabel Experiment A as "run archived in an earlier environment; raw files unavailable; independent re-execution pending/performed (Stage 6)". Remove "confirmatory" if the re-execution is not done.
7. Appendix E/F: update status map (Lemma 4 verified-by-hand; 5(c) incorrect→5(c′); Thm 7 remark corrected; exact enumerations re-run byte-identically).
8. AI-use statement: must state the work was carried out with Claude (Anthropic); no OpenAI-only disclosure.
## Not to be done
- No new theorem claims; no sentence implying that the logistic FPC is first established here; no real-catalogue claims.
## Open decisions that change the text
(a) Approve/decline Replication A′ (Stage 6). (b) Provide Berger 2025 accepted manuscript (embargo should have lapsed 1 Jul 2026) and any copy of Binder 1983/Fuller. (c) Target venue (aims/scope not yet fetched). (d) Whether Prop 5(c′)/Theorem 7′ may be included as "derived by the author with AI assistance, verified by hand and numerically" pending a human referee.

---
## UPDATE 20 Dec 2026 (gate still CLOSED — manuscript not rewritten)
Done since: Replication A′; independent AI review of 5(c′)/7′ (`independent_AI_review_5c_7prime.md`); literature addendum (`stage4b…`); final originality assessment (`stage5b…`). **Still blocking the rewrite:** (1) qualified human review of 5(c′) and 7′ (none yet); (2) full texts of Berger 2025, Binder 1983, Fuller 2009, Kim & Kim 2007 and the identity of 'Chen–Kim (2014)'; (3) confirmation of the nine-stage numbering. JSSAM constraints to design the rewrite around (OUP pages retrieved today): ≤6,500-word research article or ≤3,000-word research note, double-blind with no identifying code links, data-availability statement, OUP AI-use disclosure (state Claude use accurately). Required edits in the first list of this file are updated by: 5(c)→5(c′) with the (1−f) caveat and 'β̃ with explicit fill-in'; Remark 1 'imprecise', not 'wrong'; Experiment A wording = 'archived earlier run; reproduced at hash level by an independent re-implementation (Replication A′), original source unavailable'.
