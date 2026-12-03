# FPC continuation status — 3 December 2026

## Work completed in this continuation

All work below was saved on `research/fpc-research-checkpoint-20261130`. No default-branch changes, PR merges, destructive Git operations, or new simulations were performed.

1. `research-notes/fpc-numerical-mathematical-audit-addendum-2026-12-03.md`
   - Rechecked 496 archived TSV rows and 32 setting groups.
   - Verified oracle FPC-column identity to floating-point precision.
   - Recalculated T1 frame-ratio SDs and documented a negligible centering issue in the old summarizer.
   - Identified five implied T1 and two implied T2 unsuccessful fits.
   - Recorded the limits of aggregate T2 output.

2. `research-notes/fpc-literature-audit-novelty-reassessment-2026-12-03.md`
   - Added a targeted literature audit.
   - Identified Berger (2025) as direct prior art for unconditional estimating-equation inference, explicitly including logistic regression and the absence of FPC for the distribution-defined target.
   - Added Benhin, Rao and Scott; Wang (2025); McCullagh (2008); and Bellec and Koriyama (2024).
   - Narrowed the possible contribution to finite-sample accuracy/failure behaviour of the particular fixed-frame logistic-MLE linearization, subject to verification.

3. `research-notes/fpc-conditional-logistic-linearization-2026-12-03.md`
   - Wrote a formal conditional score-linearization derivation.
   - Distinguished exact SRSWOR variance of the linearized score mean from approximate variance of the nonlinear logistic MLE.
   - Added the regenerated-frame target discussion, nested two-phase SRSWOR combinatorial result, and proof obligations.

## Repository recovery audit

Inspected the FPC checkpoint branch tree (723 entries, not truncated), searched repository code for `fpc_paper`, and checked path-specific commit history on both the FPC checkpoint branch and `main`.

The following exact paths have no commit history in either inspected ref and were not present in the inspected checkpoint tree:
- `final/fpc_paper/paper.tex`
- `fpc_paper/paper.tex`
- `final/fpc_paper/paper.pdf`
- `results/audit_independent_summary.csv`
- `TASK1_WEAKNESS_AUDIT.md`

The current FPC branch therefore contains research notes and the archived 496-row TSV, but not the actual manuscript source, PDF, or the listed independent audit outputs. A zero-result path-history query does not prove the files never existed on a different, uninspected repository, local machine, or external storage; it only establishes that no path-specific commit history was found in the two refs queried.

No exact repository paths, commits, or upload references were found for:
- the independent 64-setting implementation and its agreement report;
- the original simulation generator/configuration/seeds/logs for the 496-row table;
- T2 replicate-level output;
- failure-reason logs for the seven implied unsuccessful fits;
- the complete manuscript bibliography.

## Current scientific status

The broad theoretical claim that an unconditional, distribution-defined target need not use a design FPC is established prior art. Berger (2025) explicitly treats logistic regression in its estimating-equation framework. Do not present that general distinction as novel.

The narrower finite-sample study may still be worthwhile, but cannot be called independently reproduced or submission-ready without the missing source, outputs, and proof audit.

## Next actions, in order

1. Recover the real manuscript from the local project, a separate repository, an earlier archive, or another original storage location. Do not reconstruct it from notes and represent that as the original.
2. Recover the original bibliography and check every in-text citation against the actual source.
3. Recover the simulation generator, frozen configurations, seeds, full attempt ledger, and run logs.
4. Recover raw T2 replicate-level output and compute replicate-level Monte Carlo uncertainty.
5. Explain the seven unsuccessful fits and determine whether summaries condition on fit success.
6. Recover the independent 64-setting code and report; audit code independence and compare estimands/configurations before accepting the agreement claim.
7. Compare the original logistic remainder proof with the exact finite-frame SRSWOR design and implementation.
8. Integrate only verified corrections into the real manuscript, then compile and independently inspect the PDF.

## Guardrails

- No simulation reruns until the original generator, estimands, and frozen protocol are recovered and a defined rerun is authorized.
- Do not invent results, sources, seeds, or missing paper text.
- Do not overwrite the missing/original manuscript or default branch.
- Keep all new research changes on research branches.
