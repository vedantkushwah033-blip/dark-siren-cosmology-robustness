# Research log, ISBA reopening (2026-12-18, IST). Append-only; earlier log: research/bayesian_modular_calibration/docs/13_RESEARCH_LOG.md (unchanged)

| Time | Event | Evidence | Result |
|---|---|---|---|
| 15:49 | Owner confirms conditional reopening; Gate A NO-GO preserved; F1 cut primary, F2 H0 estimand, F3 conditional-first; Proposition P = docs/10 section 4 | owner message | no manuscript, no simulation, no code |
| 15:5x | Read-only git reconciliation | git ls-tree/diff on audited tip 4c512e03 and 5afeaa0d | 5afeaa0d contains every audited path (+174); 5 core likelihood files identical; generative_selection.py differs by optional event_seed; clone shallow, ancestry unverified |
| 16:0x | Recovered docs 02, 10-15, 22, issues register BMC-001..049, trackb_diagnostic | git show | Proposition P found; BMC-024 cut-vs-joint finding matches Phase II audit |
| 16:1x | Pompe v4 appendix A.3 (A.1-A.7), Theorem 1, Sec 2.4 read from full-text extract | scratchpad txt, lines 336-407, 1471-1600 | assumption table written; proofs not read |
| 16:2x | Statement-level issues in P identified (phi0/U, b vs n_e/N, information equalities, H2 fails for floor DGP, conditional-vs-unconditional) | by hand | DERIVED, unverified numerically |

Unresolved: Pompe proofs/Appendix B-C; literature search; value of rho; ancestry of branches; title mismatch of Pompe v4 in docs/15; uniformity over catalogues.
Verified: git facts, blob identities, quoted assumptions. Unverified: all asymptotic claims.
Commits: base 5afeaa0d (earlier line), audited tip 4c512e03 (untouched).
