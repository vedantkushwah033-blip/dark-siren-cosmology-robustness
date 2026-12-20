# Stage 6 — Should Experiment A be reconstructed?  (assessment only; NOTHING was run; approval requested)

## What is and is not available
Present: the protocol text (handover B.1), results text (B.2), exceptions note (B.3), design, seeds (master 20261210, streams SeedSequence([master,cell,stream,index]), pilot 20261209), estimators, hypotheses, evaluation rules, unit-test output, run-log head, a 36-row cell table (transcribed), and code listings of asa_fpc_core.py / runner / evaluator / unit tests as PDF-extracted text (handover lines ≈5575–5900).
Absent: the original .py files, the FREEZE .sha256 (the four script hashes), the 75 raw .npz, cells.csv, verdicts.txt, run_log.txt, the manifest, and the 2 Dec "zip" the handover refers to.
Consequence: the frozen run **cannot be recovered or verified**; hash prefixes in Table 14 cannot be checked; bit-exact reproduction requires byte-identical code, which cannot be proven from line-wrapped PDF text (the handover lists no hash of the individual scripts).

## What a reconstruction would be
A **new independent implementation** ("Replication A′") of the pre-specified design, not a recovery. Valid scientific purposes: (a) check the 36-cell coverage/variance-ratio claims (H1a,H1b,H2,H3a,H3b); (b) provide raw outputs and a manifest the paper currently lacks; (c) with Experiment B-type extensions (weight-level test of Theorem 7′; penalised MAP; Design I) — **not requested, not proposed here**.
Invalid uses: claiming it "reproduces" the frozen artefacts; reusing the 2026-12-10 seed as if it were the original stream unless the code is shown identical; changing hypotheses after seeing results.

## Cost (estimate, from the handover's recorded 225 s wall on 2 cores)
- 36 regenerated-frame cells × 10,000 replicates = 360,000 logistic MLE fits (n≤1000, 2–3 parameters, Newton).
- 36 fixed-frame cells × (100 frames × 100 samples) = 360,000 fits + 3,600 census fits (M up to 10,000).
- Nested check: 3 cases × 10,000 replicates (M=1000).
- Total ≈ 0.75 M small fits; expected minutes on this sandbox (original: 225 s/2 cores); one-step jackknife included. Memory small; raw output ≈165 MB. **This is cheap relative to typical simulation budgets, but it is a new simulation, so I am asking first.**

## Proposed protocol (for your approval)
1. Re-implement from the handover protocol; unit tests as listed (10 checks).
2. Freeze: hash protocol + scripts before running; new master seed (e.g. 20261221) **and** one run with the original seed 20261210 for comparison; no hypothesis/tolerance changes.
3. Compare verdicts and cell coverages against the transcribed table with MC standard errors; report any difference ≥3 MC SE as a discrepancy.
4. Outputs to a new branch directory, plus manifest; never overwrite anything.
Alternative if you decline: keep Experiment A in the paper as "results transcribed from an earlier unarchived run, not reproducible", demoted from "confirmatory" to "exploratory, unverified" — journals will probably object.
**Recommendation: GO for the cheap re-implementation (high value for reproducibility); NOT recommended: Experiments B–D until Theorem 7′/5(c′) are independently checked.**
**Decision needed from you: approve / modify / decline Replication A′.**

---
## UPDATE 20 Dec 2026 — approval received and Replication A′ executed
The owner approved a fresh re-implementation (conditions: freeze first, label as re-implementation, preserve everything, no overwriting). Protocol and hashes were frozen in commit 9db7ed38 before any run; results and discussion: `research/fpc_replication_A/RESULTS_README.md`. Headline: A′-2 (original seed) regenerates artefacts with SHA-256 prefixes equal to the recorded `cells.csv` (132e007de4d681ff) and raw manifest (614b79684b47e250) hashes and all 288 transcribed numbers; A′-1 (fresh seed 20261221) agrees qualitatively on all verdicts. The code remains labelled a re-implementation; the original sources/backup tarball are still missing (backup sha256 e3138890a8d28f4e…, branch research/execution-20261128, commit d6093340 not in the repository).
