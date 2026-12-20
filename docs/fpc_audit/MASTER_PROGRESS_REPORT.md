# Master progress report — FPC research project (as of 20 Dec 2026)

Branch `research/isba-full-audit-20261220` (from baf3915b; `main` c0b2e83f untouched; no merge/rebase/force-push/delete). All files here are new; the manuscript and all earlier results are untouched. Verification code: `research/fpc_audit/` (4 new small scripts + outputs; each explained in its docstring; all exact/cheap, no Monte Carlo of substance). Python 3.13.18, numpy 2.5.3, scipy 1.18.1.

| Stage | Task | Status | Result (one line) | Report |
|---|---|---|---|---|
| 1 | Audit Lemma 4 | DONE | Correct (hand + exact numeric); standard; remainder actually O(n⁻²); "Reading Lemma 4 (3)" conflates variance of β̂ with bias of plug-in HC0 | stage1 |
| 2 | Prop 5(c)/existence | DONE | 5(c) ill-posed for unpenalised MLE (positive non-existence probability, exact formula; 134/134 brute-force cases agree with the exact 1-D count); repaired as 5(c′) for truncated estimator (my proof, hand-checked) | stage2 |
| 3 | Theorem 7 / Remark 1 | DONE | Theorem correct as an inequality; Remark 1 wrong; cross term not parametrisation-invariant; Theorem 7′ with invariant block 2Cov(H0,b); exact toy counterexample | stage3 |
| 4 | Literature | DONE (abstract-level for most) | Closest prior art: AAIW 2020 (linear FPC-on-sandwich), Berger 2025/2022, Kim–Kim 2007, Newey–McFadden, Binder 1983 (recalled) | stage4 |
| 5 | Originality | DONE | No original theorem; CONDITIONAL GO for a bounded methodological/expository paper | stage5 |
| 6 | Reconstruct Exp A? | ASSESSED — awaiting your approval | Cheap (~0.75M small fits, ~minutes); would be an independent re-implementation, not a recovery | stage6 |
| 7 | Exact enumerations | DONE | Both author scripts re-run: outputs byte-identical; independent implementation passes | stage7 |
| 8 | Revise manuscript | GATED (not rewritten) | Exact edit list prepared; waits for Stage 6 decision, Berger/Binder access | stage8 |

## Classification of results
- VERIFIED (hand and/or exact computation): Thm 1, 2, Prop 3; coverage closed forms; B−A formula; Lemma 4; Prop 5(a); exact-enumeration scripts; Theorem 7 identity (as bounded statement); Theorem 7′ (hand + exact toy); non-existence counting formula (1-D, small frames).
- CONDITIONAL: Prop 5(b) (uniform-in-frame constants), 5(c′) and 7′ proofs (mine, not independently refereed), all novelty statements (abstract-level literature).
- UNVERIFIED: Experiment A numbers (no raw files/code), Berger 2025 details, Binder/Fuller details, paper2 certificate experiments (not re-run).
- INCORRECT as written: Prop 5(c) (unpenalised variance), Theorem 7 Remark 1, Lemma 4 "Reading (3)" inference about the observed variance deficit.

## Remaining problems / decisions for you
1. Approve, modify or decline Replication A′ (Stage 6).
2. Supply Berger (2025) accepted manuscript, Binder (1983), Fuller (2009) ch. on estimating equations, Kim–Kim (2007) full text (I cannot fetch PDFs).
3. Which Chen–Kim (2014) paper you meant (I read the Statistica Sinica POEL abstract).
4. Target venue (aims/scope pages not yet checked).
5. Independent human check of 5(c′) and 7′ before they enter a paper.
6. AI-use disclosure: accurate (Claude).
## Negative findings (not concealed)
No new theorem; Experiment A unreproducible; Prop 5(c) and Remark 1 false as stated; main conceptual claim has prior art; ISBA cut/irregular-positivity lines remain NO-GO.
