# 01 — Project reconstruction (FPC paper only)
Date: 2026-12-03. Scope: record R3 only (the finite-population-correction paper). The older five-arm project, the H0 calibration-floor simulator and RAM&A are separate and are not used as evidence. Sources: the 105-page handover text, COMPLEX_MATHS.pdf, the 26-page blinded/unblinded manuscripts, and my own verification scripts under `/home/claude/dark-siren-audit-2026-11-28/`. **Not inspected in this session:** the repository's Git history beyond `git status`, earlier manuscript versions in the repo, and the raw Experiment A CSV/JSON files (they were never present in this environment). No new simulation was run; no Git operation was performed other than read-only status.

## Answers to the 14 questions
1. **Scientific question.** For a logistic inclusion model fitted on a validation sample drawn without replacement from a finite frame, which variance should be attached to the fitted coefficients (and to a downstream weighted estimator), and when does the finite-population correction (FPC) belong in it?
2. **Estimands.** (E1) frame census coefficient β_F; (E2) superpopulation pseudo-true β*; (E3) parent census β_P (Design I, untested). For downstream use: a Hájek-type weighted mean of a bounded host value.
3. **Conditioned on.** E1: the frame (and events, parent) fixed. E2: nothing about the frame (regenerated). E3: the parent.
4. **Random / fixed.** Fixed-frame design: only the SRSWOR validation sample is random. Regenerated design: frame values (i.i.d.) and sample. Catalogue indicators R: random, independent of the validation data in Theorem 7. Event-level uncertainty and the parent: fixed.
5. **Implemented design.** Experiment A: Design II (regenerated frame then SRSWOR of n) and a fixed-frame design (100 frames × 100 samples) in a synthetic Euclidean low-redshift benchmark. Design I (finite parent) is not implemented.
6. **Role of validation sample.** It supplies the units whose inclusion status is known and is the only data used to fit the inclusion model.
7. **Estimated from it.** Logistic coefficients β (unpenalised MLE in Experiment A; penalised MAP in Lemma 4).
8. **Subsequently estimated.** A Hájek weighted mean with weights 1/π̂ (theory only, Theorem 7; not simulated).
9. **Propagated.** Coefficient (validation) uncertainty and catalogue sampling in Theorem 7.
10. **Ignored.** Event-level (GW) uncertainty; parent-population uncertainty; dependence between validation data and catalogue indicators; weight-model misspecification beyond one mild quadratic case; calibration/model-assisted corrections.
11. **Independent computational support.** Exact enumerations of sample-mean identities (re-run by me, byte-identical); Experiment A (frozen, 36 cells, 360,000 fits) — **not independently re-executed** from raw files. Nothing supports Theorem 7 or Lemma 4 computationally.
12. **Proofs.** Theorems 1–2, Proposition 3 (standard); Lemma 4, Prop 5(a,b), Prop 6, Theorem 7 (my derivations, unrefereed). Prop 5(c) unproved.
13. **Assumptions.** Bounded features; positive-definite information; independence of validation data and catalogue; i.i.d. units in Lemma 4; Gaussian approximations in closed-form coverages.
14. **Unverified.** Experiment A raw-file integrity and hashes; fitted-weight decomposition; Design I; penalised-MAP behaviour under SRSWOR; fixed-frame variance-level convergence; novelty (see file 10).

## Claim–evidence classification (summary; full matrix in `16_CLAIM_EVIDENCE_MATRIX.csv`)
PROVED (standard): SRSWOR variance with FPC; regenerated-frame total variance; two-phase identity. NUMERICALLY VALIDATED (small cases): those identities by exact enumeration. PARTIALLY VALIDATED: first-order coverage predictions (Experiment A, not re-executed). PROVED (unrefereed): Lemma 4 bound/bias/sandwich; Prop 5(a)(b); Theorem 7. CONJECTURED: Prop 5(c); finite-parent coefficient rule; second-order behaviour. UNSUPPORTED: any claim about real catalogues or H0. CONTRADICTED: earlier statements that the Hájek cross term vanishes; a 0.899–0.911 Gaussian-heuristic value (not reproducible; 0.920–0.925 is the recomputed value). No overall PASS is given.
