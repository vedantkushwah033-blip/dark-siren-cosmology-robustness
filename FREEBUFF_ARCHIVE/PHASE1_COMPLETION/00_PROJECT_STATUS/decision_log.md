# Decision Log

Date: 2026-12-31.

| ID | Decision | Reason | Evidence |
|---|---|---|---|
| D1 | Work in `FREEBUFF_DARK_SIREN_COMPLETION/` and do not modify the original repository | Mission rule; preserve audit trail | Clean git status at c0b2e83f |
| D2 | Treat H0 ~ 171 as a diagnostic, not a measurement | Single event, low-z approximation, 1.86x host/PE redshift mismatch, no selection model | `07_REAL_DATA_ANALYSIS/empirical_results.md` |
| D3 | Reject pure power-tilt explanation | Exact flat/raw weight ratio is H0/dL^3; regression slope 2.16, corr 0.79; PE support max 67.57 | `03_H0_DISCREPANCY/` |
| D4 | Use order-averaged Shapley attribution | Sequential decompositions order-dependent; Shapley sums to total and is order-invariant | `shapley_decomposition.json` |
| D5 | Present contamination bounds as standard Manski-type bounds, not new theory | Proposition 6 is a known bound; only application is new | `05_MATHEMATICAL_RESULTS/` |
| D6 | Target MNRAS; alternative Astronomy and Computing | Contribution is methods/diagnostic, not new statistics theory | `12_PUBLICATION_PREPARATION/journal_assessment.md` |
| D7 | Verdict CONDITIONAL GO | Scoped claims defensible; external review, author metadata and LaTeX compilation missing | `13_FINAL_ASSESSMENT/scientific_verdict.md` |
| D8 | Do not claim novelty for HT correction, cluster failure or bounds | Verified prior art | `04_LITERATURE_AND_NOVELTY/novelty_audit.md` |
| D9 | Do not submit or contact editors | Mission rule; requires author approval | No submission made |
