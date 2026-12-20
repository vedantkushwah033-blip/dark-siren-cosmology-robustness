# Stage 5 — Is a genuinely original, defensible, publishable contribution left?

Decision rule: no novelty claim without primary-text evidence (Stage 4 gives mostly abstract-level access). Candid result below.

## Inventory of candidate contributions
| # | Candidate | Math status | Prior art | Verdict |
|---|---|---|---|---|
| C1 | Target-determines-FPC taxonomy (census β_F, superpopulation β\*, parent β_P), exact identities | verified (Stages 1,7) | AAIW (linear), Berger 2025 (unconditional), textbook | **Not original**; useful exposition |
| C2 | Prop 5 for logistic: FPC on sandwich A_F⁻¹S_u²A_F⁻¹ | first-order verified; variance-level repaired by 5(c′) | AAIW Thm 3 (linear), Binder-type (recalled) | Probably known; **at most a bounded extension** |
| C3 | Prop 5(c′): truncated-estimator variance expansion with exponential tails for SRSWOR logistic fit | my derivation (hand-checked) | Not found, not searched in primary sources | **Possibly new in exact form, but routine**; needs independent check and literature search |
| C4 | Exact finite-frame MLE non-existence probability (1-D) and intercept-only formula | exact; brute-force-confirmed (134 cases) | Albert–Anderson existence; exact SRSWOR counting not found | Small, neat, **not a main result**; novelty unchecked |
| C5 | Theorem 7′ (second-order variance of Hájek estimator with estimated weights; invariant cross block, parametrisation counterexample) | verified (hand + exact toy) | Newey–McFadden two-step; Kim–Kim | **Standard delta-method refinement; incremental**; the observation that the manuscript-style "cross term" is not parametrisation-invariant is a correction, not a theory |
| C6 | Frozen coverage study (Exp A) | unreproducible now | — | evidence only; cannot support a claim until re-executed |
| C7 | Bayesian cut/joint, irregular positivity (earlier ISBA lines) | Phases 1–11: no original theorem | Ma–Wang, Breunig et al., Sabbagh–Stephens… | **NO-GO** (unchanged) |

## Decision
- **No genuinely original theorem has been established.** The manuscript's headline ("the FPC follows the target") is covered by AAIW (linear) and Berger (2025, unconditional) and textbook sampling theory.
- **Defensible paper (CONDITIONAL GO, Option C+D):** a careful methodological note for a venue that values applied-methods clarity, stating: (i) the target taxonomy for validation-fitted inclusion models in incomplete catalogues; (ii) the logistic fixed-frame FPC-on-sandwich result with the corrected existence-aware statement 5(c′); (iii) corrected Theorem 7′ with an honest statement about parametrisation; (iv) exact enumerations; (v) a re-executed simulation (Stage 6) — **all framed as bounded extension/exposition, with AAIW, Berger, Binder, Newey–McFadden, Kim–Kim as primary prior art.**
- **Conditions before GO:** Berger 2025 full text and Binder 1983/Fuller read; independent check of 5(c′) and 7′ by a second mathematician (or Lean/numerical); Experiment A re-executed or demoted to "transcribed, unverified".
- **Not claimed:** novelty of any theorem; superiority of any estimator; any statement about real catalogues.
Reviewer objections to expect: "classical"; "linear case is AAIW"; "synthetic only"; "unrefereed proofs"; "why logistic with bounded features and uniform curvature".
