# 43. Independent computational validation protocol

**Goal.** Make it possible for a different agent or person to check every
computational claim without trusting the code author. This is a protocol for
the programme; the checks already done in this audit are reported in §6.

## 1. Independence requirements

- **Code separation.** The verifier must not import the production module under
  test; re-implement from the written specification and stored data files.
  (Existing example: `verification/verify_independent.py` does not import
  `code/fp_modular`.)
- **Data separation.** Use stored raw or enumerated inputs; do not regenerate
  them from the same RNG stream to hide a DGP bug. For MC replication, use fresh
  seeds in a new cell directory.
- **Route separation.** At least two algebraic/numeric routes: e.g. closed-form
  Beta-negative-binomial vs θ-quadrature vs direct data-space summation; exact
  rational `Fraction` enumeration vs floating-point vectorised summation.
- **Agent/author separation.** This audit is a new session by Agent C
  (Freebuff). It re-read the prior files and recomputed selected cells, but it
  is not an external human review. Agent B (Kilo) must independently verify the
  mathematics and Agent A (Claude) the literature; those are separate gates.

## 2. Artefact and hash checks

- Hash every input and output (`sha256`), record file paths relative to the
  repository root, sizes and timestamps in a manifest
  (`computational_audit_20261228/results/MANIFEST_SHA256.csv`).
- Record the exact commit hash of the programme branch (`5afeaa0d` for this
  audit), the worktree path, `git status --short`, and confirm that no tracked
  file changed.
- Record environment: Python version, NumPy, SciPy, OS; rerun with a frozen
  environment where possible. This audit: Python 3.15.2, numpy 2.5.4,
  scipy 1.18.1, matplotlib 3.11.2 on Windows Git Bash; historical Gate 7/8
  used Python 3.13/numpy 2.5.3/scipy 1.18.1 (docs/03; docs/16).
- Do not overwrite earlier result files; write new dated outputs. Compare
  numbers by loading both fresh and stored files.

## 3. Known-answer and regression tests

1. Run the existing deterministic suite before anything else:
   `python -m pytest -q -p no:cacheprovider test_fp_modular.py` (14 tests);
   `python verification/verify_independent.py` (V1–V10).
2. Reproduce stored exact values at anchor points:
   - D-A old model N=60, pi=0.6, v=10: plug-in 0.6744786, cut 0.9628187.
   - D-B Gate 8 flat K=1 `(N=300,n=60,theta=0.5)`: cut 0.9533, joint 0.9481,
     naive 0.9823, plug-in 0.6381; `(300,30,0.5)`: 0.9529/0.9453/0.9658/0.4934;
     `(300,60,0.1)`: 0.9531 (marginal) vs conditional 0.967, joint 0.9359,
     plug-in 0.6317; `(100,90,0.5)`: cut 0.9668, plug-in 0.9565.
   - Gate 7 moments: exact rational N=6/5 cases; MC means within ~1%.
   - Gate 8 K=2 exact: coverage table from `g8_ws_generalK_exact_results.json`.
3. Run the audit's independent recomputation:
   `python computational_audit_20261228/scripts/diagnose_coverage_discrepancy.py`
   and `python …/audit_stored_outputs.py`; compare to stored JSON.
4. Any mismatch bigger than tolerance (40 §4) is a defect; preserve the failing
   output, do not edit the old result.

## 4. Independent replication of MC cells (when authorised)

- Pick at least one cell per experiment with a **new seed** and fresh code path;
  replicate the full cell (not a subsample) if budget allows; otherwise
  replicate a pre-specified number of replicates equal to the original `R` for
  at least two anchor cells.
- Compare coverage difference `Δ = p_hat_1 - p_hat_2` to
  `1.96 sqrt(MCSE_1^2 + MCSE_2^2)`; agreement means |Δ| within that bound.
- If paired arms are intended (common random numbers), replicate the pairing;
  do not compare independent-arm variance to paired variance.
- Re-run one cell bit-for-bit from saved seeds: generated data checksums must be
  identical.
- Record runtime per replicate for budget planning (41).

## 5. Pre-execution review checklist (Gate 6)

Before any MC run is approved, a reviewer checks:
- [ ] Arm in `36_FACTORIAL_EXPERIMENT_MATRIX.csv`; DGP in 37; protocol in 38;
      stress conditions tied to 39; precision in 41.
- [ ] Estimand and coverage notion named; target realised vs expected; marginal
      vs conditional; fixed-population vs superpopulation.
- [ ] Validation design D-A/B/C/D named and not mixed.
- [ ] Prior fixed from external information; improper/undefined rule fixed.
- [ ] Interval rule and `a<3` treatment fixed.
- [ ] Exact anchor cell computed and agrees with stored/analytic value.
- [ ] Seed registry generated; arms paired/unpaired declared.
- [ ] Expected MCSE meets 41; resources approved.
- [ ] Falsification condition written before results.

## 6. Results of this audit (what was actually checked)

**Read in full or relevant sections (read-only):** docs/02, 03, 04, 05, 06,
08, 09, 11, 12, 13, 15(Gate6), 16, 17, 18, 19, 20, 21, 22, 23; code
`fp_modular/model.py`; `gate7/exact_enumeration.py`, `posterior_coverage.py`,
`superpop_arm.py`, `analyze_predictions.py`; `gate8/g8_derivations_verification.py`,
`g8_heterogeneity_exact.py`, `g8_boundary_and_identifiability.py`,
`g8_ws_priors_coverage.py`, `g8_ws_generalK_exact.py`, `g8_ws_independent_checks.py`;
`src/dark_siren_robustness/generative_selection.py` and `validation_design.py`.

**Recomputed (deterministic, no simulation):**
- Gate 8 K=1 plug-in coverage at 7 `(N,n,theta)` configs and cut coverage at 2
  configs by an independent scipy implementation; matches stored values to
  ≤4.3e-5 (plug-in) and cut `0.953347` at `(300,60,0.5)` vs stored `0.9533`.
- First-order formula `2Φ(1.96√f)−1` reproduced to 16 digits; implied f for
  0.6745 and 0.8342; provenance of 0.6745 in D-A row.
- All stored Gate 7/8 JSONs parse; 24 Gate 7 doc values match stored to <0.001;
  Gate 8 doc values match stored to rounding; V1/V2/V4 checks true; 3,393
  general-K identities exact; Bayes coverage check ≥0.95.
- 14 fp_modular tests passed (15.08 s); `verify_independent.py` all checks
  passed at 1e-15/1e-16 for the shown metrics.
- Evidence-file SHA-256 hashes recorded (34 files).

**Incidental write and restoration (important for provenance):** running
`verification/verify_independent.py` in place rewrites the tracked file
`verification/verification_results.json` (environment metadata changes). This
audit noticed it in `git status`, inspected the diff, and restored the file
from Git HEAD (`git checkout -- …`). No historical file remains modified.
Future runs of that script must be made from a copied directory if the
historical JSON is to be preserved; the hashes in the manifest refer to the
restored HEAD file.

**Not checked here:**
- No Gate 7 MC was re-executed; no Gate 8 MC exists.
- The full repository test suite was not run; BMC-047 remains open.
- `exact_calibration_exploratory.py` was not re-run (431 s stored); only its
  JSON was inspected.
- Track B code path was not executed; one-dataset diagnostic stored only.
- No external human proof or literature check.
- No other agents' named deliverables were available; not inspected because
  absent.

## 7. Discrepancy resolution procedure

1. Reproduce both sides with independent code and seeds.
2. Compare configurations element by element (validation design, target, prior,
   interval, estimator, N, f, theta).
3. Check stored vs newly computed; if stored is wrong or obsolete, document
   with a new dated note; do not overwrite.
4. Classify: implementation bug, DGP mismatch, target mismatch, finite-sample
   effect, approximation error, transcription error, or unresolved.
5. Escalate to Kilo (mathematics) or Claude (literature) if relevant; owner
   decides any change of claim.
6. Record the decision in the issue register (new dated file; do not modify the
   historical CSV without a copy).

## 8. Reproducibility commands for this audit

From `research/bayesian_modular_calibration/`:

```
python -m pytest -q -p no:cacheprovider tests/test_fp_modular.py
python verification/verify_independent.py
python computational_audit_20261228/scripts/audit_stored_outputs.py
python computational_audit_20261228/scripts/diagnose_coverage_discrepancy.py
python computational_audit_20261228/scripts/make_manifest.py
```

Outputs go to `computational_audit_20261228/results/`. No existing file is
modified.

## 9. Sign-off rule

Computational results may be marked **independently verified** only when:
(i) the stored/reported number is reproduced by a separate route within
tolerance, and (ii) the input data and configuration match. Numerical agreement
on one cell is not verification of a general theorem or of an entire table.
