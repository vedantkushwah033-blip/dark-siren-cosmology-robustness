# Phase 1 research audit (2026-12-17). No manuscript rewrite, no experiment run.
Scope and limits: current manuscript = my own draft (main.tex, 17 pp; journal-style 13 pp). The earlier "main 2.pdf" was never supplied, so no comparison with it is possible. Every numeric claim was checked by manuscript/audit_numbers.py (148/148 pass; output in manuscript/audit_numbers_output.txt). Test suite: 655 passed, 1 failed (environment/package-metadata error, no test edited).

## Strongest sections
1. Exact one-event fixed-truth coverage by quadrature, with simulation cross-check (largest difference 0.0056 for n≤3) — two methods agree; likelihood independently checked to <1e-15.
2. Fixed-truth versus prior-averaged coverage (Props/Exps C, D): the identity under a matched model holds in the data; the omitted analysis loses prior-averaged coverage too at 5–10% noise (this corrected an earlier over-optimistic wording).
3. Experiment A (2,000 reps, B=200 bootstrap): correct size (0.039–0.055), power rising slowly with n, joint "miss and not detected" up to 0.37 (5% noise, n=5); independent-seed replicate (5%/10% noise) agrees within 0.025.
4. Reproduction-status table and verification of archives (hash match; one archive fully regenerated).
## Weakest sections
1. Diagnostics: only parametric-bootstrap KS and CvM on PIT values; no likelihood-ratio, posterior-predictive or SBC diagnostic. The "lag" claim is limited to these.
2. Generality: one hidden host; known σ (taken from the true H0); detection tested at truth 70, z_h=0.035 only; B–D single run per cell.
3. Mathematics: coverage formula Eq.(3) is an application of existing theory with unchecked regularity; separated-host pseudo-true closed form is heuristic and fails at 20% noise and the tie.
4. Literature: the four papers now read at keyword/abstract/selected-passage depth, not cover to cover; remedies are not SafeBayes or the Syring–Martin procedure.
5. Independence: exp2 code (A–D) not independently re-implemented; no second-reader audit.
## Contradictions / unsupported claims found and already corrected earlier
Prior-averaged "looks fine" claim removed; widths, power and cell-count statements corrected; Markov-bound misstatement fixed; VanWyngarden first initial corrected (M.). No open numerical contradictions remain in the audit script. Open wording risk: the abstract says "the pattern persists across true values" — supported by Exp. B (truths 60/70/80, coverage decay at 5% and 10% noise) but NOT for detection power, which was tested at one truth only; keep the phrase attached to coverage.
## Reference status
Verified (author/title/year/venue/DOI as listed in the bibliography): Gray 2020, Cook et al., Talts et al. (arXiv), Dawid, Grünwald–van Ommen. Unverified: Gair AJ DOI, Frazier DOI, Lilliefors original. Texts of the four Phase-2 papers and five newly supplied papers now available on disk and searched; see literature matrix.
