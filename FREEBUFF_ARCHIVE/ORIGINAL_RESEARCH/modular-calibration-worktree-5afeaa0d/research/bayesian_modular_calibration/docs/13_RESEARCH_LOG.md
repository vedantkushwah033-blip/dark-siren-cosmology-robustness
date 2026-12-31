# Research log
| Date | Investigation | Sources / evidence | Result |
|---|---|---|---|
| 2026-12-13 | Phase 1-3 audit; Track A theory; verifier | repo branches, 11 checks, 14 tests | Track A results known/direct consequences (docs/07) |
| 2026-12-13 | Phase 7 literature; Track B feasibility; Pompe via ar5iv (chars 0-500k of 562k) | summarising fetch tool | No gap shown; Thm 1/2 concern bootstrap (docs/10) |
| 2026-12-14 | Code inspection of generator and likelihood | generative_selection.py, shared_inclusion_likelihood.py | Conditional independence given frame; hosts with replacement; repo posterior is joint, not cut (docs/11) |
| 2026-12-14 | One smoke dataset (22 s) and offline cut re-normalisation | trackb_diagnostic/ | cut vs repo posterior differ (mean 73.27 vs 73.79; TV of theta-weights 0.117) |
| 2026-12-14 | Gate A | docs/12 | NO-GO; Phase I page-level reading still blocked; no PDFs available |
| 2026-12-14 | Researcher decision (01:41 IST) | message | Gate A NO-GO accepted. Phase I to be completed from researcher-supplied PDFs. Direction C to be reassessed **after** Phase I, starting with a comprehensive literature search, before any theorem or originality claim. No simulations, manuscript or submission until the literature audit is complete. All branches preserved. |
| 2026-12-14 | Upload check | /mnt/user-data (attachments, uploads) | None of the eight PDFs present yet (only earlier CV, FPC and ASA files). Phase I remains **blocked pending upload**. |

## Status vocabulary used from now on
ESTABLISHED = proved in a cited source and checked against the source text; VERIFIED = checked by me against code, exact arithmetic or independent computation; CONJECTURE = stated, unproved; UNRESOLVED = open question; REPORTED = stated by a source I could not check.
| 2026-12-14 | Attempted automatic retrieval of all eight papers | shell: arxiv.org 403; WebFetch only | Phase I cannot be completed to page-level; summary-level reads of unread portions done; see docs/14 |
| 2026-12-14 | New REPORTED findings | docs/14 s3 | Pompe Sec 5: cut Laplace lacks coverage, only asymptotic theory, finite-sample results only for WLB; Williams-Savitsky Thm 2 is an upper bound; Plummer is computational |
| 2026-12-14 | Phase I page-level reading of 7 supplied PDFs | docs/15 | ESTABLISHED: Pompe v4 Thm 1 + Sec 2.4 eq.(14) covers independent-sample regime (parametric, iid); PBMI (Thm 3) gives nominal coverage; Prop P is a corollary |
| 2026-12-14 | Correction | docs/15 s0 | Plummer file is the Stat Comput 2015 paper, not a talk. Wang-Kim-Yang still missing |
| 2026-12-14 | UNRESOLVED lead for Direction C | docs/15 s3 | Pompe p.14 lists semi/nonparametric as future work; Tan-Nott-Frazier 2025 (arXiv:2509.18708) unread |
| 2026-12-14 | Gate 7 completed for the known-stratum-size K=3 baseline | docs/16, gate7/ | VERIFIED-EXACT/MC: moment formulas; DERIVED: same-frame Corr=sqrt(f); degeneracy when N and M known |
| 2026-12-14 | Gate 8 specification (unknown N_k) | docs/17, gate8/ | PROVED P1-P3 (finite model), VERIFIED-EXACT P4; K=1 problem is classical capture-recapture (CLASSICAL, citations unverified) |
| 2026-12-14 | Gate 8 derivations and exact verification (no simulation) | docs/18, gate8/g8_derivations_verification.py, g8_boundary_and_identifiability.py, g8_heterogeneity_exact.py | PROVED finite-model results; EXACT-NUMERIC coverage tables; allocation B favoured (K=2 example only); no novelty claimed; literature partly unverified; BMC-034 to BMC-040 |
| 2026-12-15 | Gate 8 pre-simulation review: general K, priors/propriety, exact coverage, literature, software audit (partial) | docs/19-23, gate8/g8_ws_*.py | no MC; docs/18 conditional-coverage caveat; NO-GO confirmatory MC; BMC-041 to BMC-049 |
