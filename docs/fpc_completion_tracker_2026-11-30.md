# FPC project completion tracker
**Updated:** 30 November 2026  
**Working branch:** `research/fpc-research-checkpoint-20261130`

| Task | Status | What has been completed here | Remaining blocker |
|---|---|---|---|
| Correct Hessian range argument | Drafted | Correct interval ([-B_jB_k/4,B_jB_k/4]), width (B_jB_k/2), independent Hoeffding bound; warning for SRSWOR | Must compare with actual proof and choose concentration inequality matching the design |
| Add finite-estimator existence assumption | Drafted | Explicit finite unique MLE/no separation/nonsingular information requirement | Verify estimator and fit-failure policy in source code |
| Two-phase sampling proposition | Drafted | Exact nested SRSWOR marginal-equivalence proof and conditional/marginal mean variances | Insert using manuscript notation; logistic extension requires linearization |
| First-order logistic variance | Structured | Estimating-equation expansion and exact design variance of linearized score | Existing remainder proof not available for line-by-line verification |
| Oracle-check table | Template specified | Required columns and ratio/excess definitions | New raw oracle output/script unavailable; cannot calculate exact table |
| Revise conclusions | Provisional paragraph saved | Cautious conclusion limits claims to examined synthetic designs | Align with final results and actual manuscript |
| Verify references marked † | Blocked | Audit requirements documented | Need bibliography and exact marked references |
| Blinded 30-page paper | Not built | Blinding rules documented in readiness note | Need full manuscript source and exact submitted version; ASA eligibility first needs confirmation |
| Four-page summary | Working framework only | Blinded summary structure saved | Need full manuscript, verified results, and bibliography |
| RAM&A requirements brief | Completed from official pages | CMT vs registration form distinction, fee table, missing full-paper deadline noted | Check live CMT record and written committee instructions for Paper 301 |
| Rebuild abstract and poster | Blocked | Scientific corrections identified | Need current abstract DOCX and poster source/PDF; rebuild only after results freeze |
| Final readiness assessment | Drafted | Scientific and ASA eligibility status separated | Need exact student-status, peer-reviewed submission, AIG membership, advisor letter evidence |

## Repository and provenance caveat

The current repository's accessible paper checkpoint describes a separate hidden-host dark-siren project, not the standalone finite-population correction paper. The FPC paper and independent implementation have not been located in the inspected repository tree. The files added on this branch are documentation and working drafts; they do not claim to contain or replace the missing manuscript, data, or code.

## Next steps in priority order

1. Upload or add the actual FPC `paper.tex`, bibliography, and compiled PDF to a dedicated research branch.
2. Add the exact independent implementation and new oracle-check raw outputs/configuration.
3. Recalculate the oracle table with uncertainty and document failed fits.
4. Compare and correct the actual proof; verify the remainder bound after the Hessian correction.
5. Audit all dagger-marked references against the bibliography and original sources.
6. Freeze the final scientific results; only then rebuild abstract and poster.
7. Generate blinded competition files only if eligibility is confirmed and the submitted-for-publication version exists.
