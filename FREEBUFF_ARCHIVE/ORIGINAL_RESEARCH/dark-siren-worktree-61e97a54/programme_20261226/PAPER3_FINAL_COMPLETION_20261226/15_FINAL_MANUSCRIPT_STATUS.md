# 15 — Final manuscript status

Date: 2026-12-26.

## Status: no manuscript produced

No `.docx`, `.tex`, `.pdf` or submission-ready manuscript was produced for
Paper 3. This follows the decision in 14 (C — NO-GO) and the instruction not
to draft a manuscript when the gates fail.

## Gates that failed

| Gate | Requirement | Result |
|---|---|---|
| G1 — Original materials | Original PAPER3 directory, manuscript, `p3_estimator_limits.py`, generators, outputs, configs, seeds, reports recovered | **Fail** — none found (01, 02) |
| G2 — Original result check | Original 75/4000 weak-overlap result verified | **Fail** — unverifiable |
| G3 — Theory | Original theorem statement/proof available; distinct new result beyond standard theory | **Fail** — missing; derived results are standard templates |
| G4 — Correctness | Necessity claim (if in original) supported | **Fail** — refuted by three-stratum counterexample (04, 12) |
| G5 — Independent evidence | New simulations labelled as independent, not reproduction; cross-checked | **Pass** — but evidence is toy-only |
| G6 — Weak overlap | Unconditional failures, fallbacks, trimming, ESS reported | **Pass** — new design only (06, 07) |
| G7 — Dark-siren nonlinear | Pseudo-target convergence shown; misspecification distortion shown | **Pass (conditional)** — high-level assumptions, toy model only |
| G8 — Real-world validity | Real data or realistic detector likelihood | **Fail** — synthetic only |
| G9 — Prior art | Full-text comparison adequate for novelty claim | **Fail** — several key sources snippet-only |
| G10 — Provenance safety | No commits, branch changes, uploads | **Pass** — detached worktree, untracked audit files only |

## What exists instead

- Deliverables 00–14 in this directory: theory, prior-art matrix, independent
  simulations, counterexamples, claim ledger, and the NO-GO decision.
- Scripts in `scripts/`, results in `results/`, figures in `figures/`, raw
  replicate arrays in `raw/`.
- An applied-note fallback scope is described in 14, not drafted.

## Conditions to lift the NO-GO

1. Recover the original Paper 3 files with provenance, or obtain explicit
   author authorisation for a new paper with a new scope.
2. Establish a distinct theorem with primitive conditions, including
   uniqueness and rate conditions, or drop the theorem claim.
3. Validate against a realistic or real detector/catalogue likelihood.
4. Complete full-text prior-art comparison for the key references.
5. Withdraw the 75/4000 claim unless the original design and definition are
   recovered.
6. Correct the necessity claim for Hájek and report exact orthogonality
   conditions.
7. Report unconditional failure probabilities in all weak-overlap tables.

Until these are met, no manuscript should be generated from this audit.
