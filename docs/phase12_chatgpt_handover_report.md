# Handover to ChatGPT — FPC manuscript ("Which Population Is the Target?", 26 pp.)

Prepared 20 Dec 2026 by Claude (Sonnet 5.5). Docs only. Nothing was run, merged, rebased, deleted or force-pushed; `main` = `c0b2e83f` untouched. No simulation was executed; nothing below is "reproduced" unless it says so.

## 1. Repository / branch / commits
Repo `vedantkushwah033-blip/dark-siren-cosmology-robustness`.
| Branch | Tip | Content |
|---|---|---|
| `research/paper2-finite-validation-uncertainty-20261205` | `e2c152c8` | latest FPC-related branch: archived 496-row table, FPC notes, paper2 existence-certificate / rare-event / exact-SRSWOR work |
| `research/fpc-research-checkpoint-20261130` | `8d26cd93` | FPC notes of 30 Nov–3 Dec |
| `research/fpc-archived-table-audit-20261206` | `d43f32d0` | table audit |
| `research/isba-closure-20261219` | `baf3915b` | Phase 11 docs |
| `research/isba-full-audit-20261220` | (this branch) | Phase 12 docs + this report |
No branch contains the manuscript, its LaTeX/markdown source, or Experiment A code/raw data (searched all 236 remote branches by file name, by the hash prefixes in manuscript Table 14, by "20261210", "v10_exact_fpc", "asa_fpc_confirmatory"). The only repo trace is `research_completion/15_final_preservation/TEMPORARY_WORKTREE_AUDIT.csv` on `research/independent-verification-issue-register-20261207`, which lists the two exact-enumeration scripts with SHA-256s matching Table 14 but contains no file content.

## 2. Where the real sources are
Outside git, in the sandbox of the earlier session: `/home/claude/dark-siren-audit-2026-11-28/` (not a git repo) and the owner's uploads. These are included in the ZIP. Verified: `deliverables/SHA256SUMS.txt` checks OK for all six FINAL_FPC PDFs; sha256 of both enumeration scripts and both outputs match the Table 14 prefixes (e801b3e05eed644b, a2ac7162947c991a, 7f359d4eb222d2b9, dee198bf0d1fe5fa). That proves file identity only, not that the scripts' mathematics is right (I did not re-run them in this pass).

## 3. Item-by-item status
| # | Requested item | Exact location (in ZIP) | Exists / complete | Needed for | Recoverable from git history? |
|---|---|---|---|---|---|
| 1 | Manuscript, 26 pp, blinded (the one you gave ChatGPT) | `01_manuscript/FINAL_FPC_FULL_BLINDED.pdf` + `full_blinded.md` (markdown source) | Yes, complete; hash OK. Unblinded twin has a different title ("Fixed-Frame versus Regenerated-Frame…") and differs in ~2 lines | all | No (never committed) |
| 2 | Lemma 4, Prop 5, Thm 7 statements and proofs | manuscript §4, §6, Appendix A (in the PDF/md above) | Yes, complete as written; unrefereed | math verification | No |
| 3 | Framework/assumptions | manuscript §2, Appendix F; also `03_…/…HANDOVER…txt` B.5 (lines 1785–2033, "ASA_MATHEMATICAL_FRAMEWORK") | Yes | math | No |
| 4 | Experiment A source code | NOT present as files. Listings (asa_fpc_core.py, runner, evaluator, unit tests) are embedded as PDF-extracted text in `03_…/ASA_AIG_COMPLETE_RESEARCH_HANDOVER_2026-12-02.pdf.txt`, approx. lines 5575–5900; run command line ~1223; unit-test output ~5355 | Partial: text only, line-wrapped by PDF extraction, hashes cannot be re-checked; I did not rebuild runnable files | reproducibility (essential) | No |
| 5 | Config/protocol/freeze hashes | handover B.1 (lines 1143–1229) and B.2 (1230–1447) | Text only; original `ASA_FPC_CONFIRMATORY_PROTOCOL.md`, `…FREEZE.sha256` absent | reproducibility | No |
| 6 | Raw outputs (75 .npz, 165 MB) and manifest | ABSENT. Only hash prefix 614b79684b47e250 quoted | Missing | reproducibility (essential) | No. (The 1,926 .npz found locally belong to an unrelated five-arm dark-siren study) |
| 7 | Summary tables | `03_…/expA_cells_from_handover.csv` (36 rows, 12 cols) | Exists, but is a transcription of the handover's tables, not machine output; `cells.csv` (hash 132e007de4d681ff) itself absent | verification of tables | No |
| 8 | 36-configuration spec | manuscript §5; handover B.1: 3 model cases × n∈{100,300,1000} × f∈{0.1,0.3,0.5,0.7}, M=round(n/f) | Specified in prose; no planned-cells file | reproducibility | No |
| 9 | Archive manifest / reproducibility doc | `07_…/REPRODUCIBILITY.md`; manifest itself absent | Partial | reproducibility | No |
| 10 | Exact enumeration scripts+outputs | `02_exact_enumeration/` (4 files) | Complete; hashes match Table 14; not re-run by me | math (check by re-running) | No (listed only in temp-audit CSV) |
| 11 | Phase 11 / 12 audits | `06_phase_audits/` (phase9–12 docs); branches `isba-closure-20261219`, `isba-full-audit-20261220` | Complete. NB: Phase 11 did NOT cover the FPC manuscript | publication prep | Yes |
| 12 | Literature / prior art | `07_…/literature_review_and_novelty_matrix.md`, `references.bib`; `04_repo_fpc_docs/research-notes/fpc-literature-audit-novelty-reassessment-2026-12-03.md` (Berger 2025 etc.); `08_…/LITERATURE_COMPARISON.md` | Exists; mostly abstract/secondary level; no systematic search | novelty | repo notes yes (paper2 branch) |
| 13 | Supplementary technical notes | `04_repo_fpc_docs/` (30 Nov–3 Dec notes incl. conditional-logistic linearisation, numerical addendum, corrections, readiness), `08_…/MATHEMATICAL_AUDIT.md`, `CLAIM_EVIDENCE_REGISTER.*`, `COMPLEX_MATHS.pdf` (owner's 13-pp earlier manuscript) | Exists | math/publication | repo docs yes |
| 14 | 496-row archived table + audit | `04_…/data/fpc_uploaded_output_2026-11-30.tsv`, `research/paper2/archived_table_group_audit_2026-12-05.csv` | Exists; this is the EARLIER technical-note table (T1/T2), not Experiment A; no generator, no T2 replicates, no failure logs | context | yes |
| 15 | Paper2 certificate / exact-SRSWOR work | `05_repo_paper2_existence_work/` (records, exact 1-D separation summary; heavy CSVs left on branch) | Exists. These are fixed-frame MLE-existence studies (M=1500 frames; seeds 20261236–41; 360,000 fits in 36 groups). **Not Experiment A** despite the same counts — different design, seeds, date | relevant to Prop 5(c) existence issue | yes |

## 4. Mathematical claims still needing independent verification
1. Lemma 4 (penalised MAP: moment bounds, Eδ=O(1/n), sandwich variance with O(n^{-3/2}) remainder). My hand re-derivation found no error; constants in ‖Δ‖ and Hoeffding steps deserve a second check. Applies to penalised MAP, i.i.d. units; the confirmatory study used the unpenalised MLE.
2. Prop 5(b) (existence and linearisation, finite frame, Hoeffding without replacement): plausible; needs uniform-in-frame curvature assumption. 5(c) unproved; my derivation: Var(β̂|F) is undefined for the unpenalised MLE since all sampled labels may coincide (separation) with positive probability. The paper2 exact 1-D SRSWOR separation work is directly relevant.
3. Theorem 7 identity: re-derived, correct. Remark 1 ("cross term does not vanish") overstated: cross term and the curvature-bias covariance 2Cov_R(H0, ϱ) in the remainder are both O(s_R/n). Constants depend on catalogue size/weight ratios (asymptotics in n at fixed catalogue).
4. β_F vs β\* bookkeeping (Appendix "first-order consistency"): first-order only.
5. Exact identities Thm 1–2, Prop 3, coverage formulas 2Φ(1.96√(1−f))−1: classical; re-derived by hand.
6. Not in the manuscript at all: variance-estimator consistency; "all-labels-equal counterexample" and an explicit "overlap variance" expression (I did not find them; please say where they come from if they exist).

## 5. Computational claims that cannot be independently reproduced now
All Experiment A numbers (36-cell coverages, verdicts H1a–H3b, 0 failures, SEs 0.0014/0.0023, nested-covariance ratios, heavy-tail diagnostic): no raw files, no executable scripts, no manifest; only transcribed tables. Hash lines in Table 14 are quoted, not checkable. The one execution I could confirm is file identity of the exact-enumeration scripts (hash) — their outputs were not regenerated. Re-execution (reported 225 s on 2 cores) would be cheap but needs the scripts restored from the handover text, and I did not do it (not authorised in this task, and would be a reconstruction).

## 6. Literature / novelty questions open
Berger (2025, ISR 94(3):516–542, doi 10.1111/insr.70001) already treats unconditional variance with no FPC, logistic estimating equations named (secondary-level read). Also Benhin–Rao–Scott (2003), Wang (2025, Biometrics), McCullagh (2008), Bellec–Koriyama (2024). Not accessed in primary form: Henmi–Eguchi, Newey–McFadden, Robins–Rotnitzky–Zhao, Kim & Kim, Haziza–Beaumont, Särndal, Fuller, Binder, Hartman et al., Xu (2021). Manuscript itself says positioning rests on abstract-level reading and no systematic search.

## 7. My assessment of current weaknesses
Classical core identities; prior art (Berger) removes the main conceptual claim; Lemma 4 i.i.d./penalised only while study is unpenalised MLE; Prop 5(c) unproved/ill-posed; Theorem 7 untested and Remark 1 overstated; Experiment A unreproducible from available artefacts, single generator/β, Design II only, synthetic only, tolerance 0.02 with Wald intervals at four points; H2/H3 not supported (honestly reported); coverage averaged over four correlated points; author-written proofs unrefereed; blinded/unblinded titles differ; references verified mostly at listing level. Honest framing: careful methodological/expository note, not a new theorem or method.

## 8. Unavailable (genuinely)
Experiment A runnable scripts, protocol/freeze files, raw .npz, manifest, cells.csv, verdicts.txt, run_log.txt (all existed in an earlier environment per the handover; not present in repo or this sandbox). They can be recovered only if the owner still has them or the code is restored from the handover listings and re-run (needs approval).
