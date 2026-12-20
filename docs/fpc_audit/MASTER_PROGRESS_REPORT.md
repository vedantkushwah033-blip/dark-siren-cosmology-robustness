# Master progress report — FPC research project (updated 20 Dec 2026, ~10:30 IST)

Branches (all new; `main` c0b2e83f untouched; no merge/rebase/force-push/delete): `research/isba-full-audit-20261220` (reports, scripts, results manifests) and `research/fpc-replication-A-raw-20261220` (raw .npz only). Original manuscript, results and all earlier files untouched.
**No qualified human has reviewed any result in this project.** "Reviewed" below means an independent AI referee (a separate Claude agent given the materials, not my conclusions).

## Stage numbering (please confirm)
The plan I received (owner's table, 20 Dec 09:16) has **eight** rows; you now refer to a **nine-stage** plan that I do not have. All reports use the eight-row numbering; I have **not** renumbered, to avoid inventing a ninth stage. Mapping used: 1 Lemma 4 · 2 Prop 5(c)/existence · 3 Theorem 7/Remark 1 · 4 Literature (+4b addendum) · 5 Originality (+5b final assessment) · 6 Experiment A (Replication A′) · 7 Exact enumeration · 8 Manuscript revision (gated). Additions since: 'independent AI review' (belongs under 2–3), 'JSSAM scope' (under 8). If the ninth stage is e.g. 'submission package/checklist', tell me and I will renumber mechanically.

## 1. COMPLETED (done at stated confidence)
| Stage | Item | Result | File |
|---|---|---|---|
| 1 | Lemma 4 audit | correct (hand + exact numerics); standard; remainder O(n⁻²); 'Reading Lemma 4(3)' to be removed | stage1_lemma4_audit.md |
| 6 | Replication A′ (approved, frozen first) | executed twice; A′-2 (seed 20261210) regenerates cells.csv & raw-manifest hash prefixes equal to the original's recorded hashes, 0/288 flags; A′-1 (seed 20261221) agrees qualitatively on H1a–H3b | research/fpc_replication_A/ , stage6 |
| 7 | Exact enumeration | author scripts re-run byte-identical; independent script passes | stage7 |
## 2. CONDITIONAL (verified by hand/AI review, depends on assumptions or on human check)
| Item | Status | Condition |
|---|---|---|
| Prop 5(c′) | CORRECT WITH CONDITIONS (AI review) | β̃ with explicit fill-in; constants depend on b,λ,p; remainder is absolute — refined ((1−f)/n)^{3/2} bound is an unchecked sketch; **human review pending** |
| Theorem 7 | correct as written | constants depend on N and weight ratios; fixed catalogue, n→∞ |
| Theorem 7′ | CORRECT WITH CONDITIONS (AI review) | bounded Hess_R/third derivatives uniform in R; validation ⊥ R; refinement, not a repair; **human review pending** |
| Remark 1 | 'imprecise/misleading', not 'wrong' | cross term not separable from same-order curvature term; parametrisation-dependent |
| Prop 5(c) as stated | unproved in the manuscript and not provable for the unpenalised β̂ (undefined with positive probability) | — |
| Replication A′ as 'reproduction' | hash-prefix evidence only (64-bit prefixes quoted in the owner's text) | original source files / FREEZE file / backup tarball unavailable; code remains a re-implementation |
| Originality | no new theorem; CONDITIONAL GO for a bounded methodological/expository paper | stage5b |
## 3. UNRESOLVED LITERATURE
Berger 2025 (abstract only; accepted manuscript embargo lapsed — owner to download), Kim & Kim 2007 (abstract), Binder 1983 (record only), Fuller 2009 (not accessed), AAIW 2020 (theorem statements only), Newey–McFadden (secondary), Henmi–Eguchi (abstract), Morel 1989 (abstract). **'Chen–Kim (2014)' unidentified:** only candidate found is Chen & Kim, Statistica Sinica 24:335–355 (population empirical likelihood; low relevance); possible intended: Kim & Haziza (2014) Statistica Sinica 24:375–394 or Chen–Li–Wu arXiv:1805.06432 — owner to confirm. Details: stage4b.
## 4. AWAITING INDEPENDENT (HUMAN) REVIEW
5(c′) incl. the (1−f) refinement; Theorem 7′; Stage 1 proof steps; the claim 'A′ reproduces the original'; novelty judgments. Suggested: a survey-sampling/M-estimation statistician or the supervisor.
## 5. OPEN DECISIONS FOR THE OWNER
(a) nine-stage plan numbering; (b) PDFs listed in §3; (c) 'Chen–Kim (2014)' source; (d) whether to look for the original backup `asa_fpc_confirmatory_A_backup_20261201.tar.gz` (sha256 e3138890a8d28f4e…) in your old environment — would let us compare source files and raw data directly; (e) target stays JSSAM provisionally (fit moderate; ≤6,500-word article or ≤3,000-word note; double-blind; code links must be anonymised; accurate AI-use disclosure — Claude).
## 6. NEGATIVE / CAUTIONARY FINDINGS (not concealed)
No new theorem; main principle has prior art (AAIW, Berger); Prop 5(c) not provable; Remark 1 imprecise; Lemma 4's remainder cannot explain the n=100 variance deficit; H2 threshold sits on its analytic prediction (inherited design weakness); my first-draft wording was too strong in two places (5(c) 'incorrect', Remark 1 'wrong') and is corrected; Replication A′ proves reproducibility of the computation, not correctness of the science.
## 7. Manuscript
**Not rewritten** (gate closed; see stage8 for the exact edit list and blockers).
