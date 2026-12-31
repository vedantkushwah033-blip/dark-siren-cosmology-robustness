# 00. Computational audit file map (2026-12-28)

Agent C / Freebuff computational workstream for *Bayesian Modular Calibration
for Finite-Population Inference with Estimated Inclusion Probabilities*.

Base: detached worktree `modular-calibration-worktree-5afeaa0d` at commit
`5afeaa0d` (`origin/research/bayesian-modular-calibration-phaseI-pagelevel-20261214`),
descendant of the historical reference commit `61e97a54`. No tracked file was
modified; the folder below is untracked.

## Deliverables

| File | Content |
|---|---|
| `35_COMPLETE_SIMULATION_RESEARCH_DESIGN.md` | Audit of existing computational design; C1 coverage matrix; core specification; E0–E11 architecture; gates; limitations |
| `36_FACTORIAL_EXPERIMENT_MATRIX.csv` | 33 arm rows with factors, procedures, targets, inference mode, reps, MCSE, falsification condition, status |
| `37_DATA_GENERATING_MECHANISMS.md` | Exact DGP specifications D-A (independent), D-B (same-frame overlap), D-C (disjoint split), D-D (Track B), DGP-E (logistic sieve), DGP-F (outcome-dependent), DGP-G (unknown N) |
| `38_FREQUENTIST_COVERAGE_EXPERIMENT_PROTOCOL.md` | Coverage notions, frozen procedure definitions, exact/MC protocol, resolution of 0.6745 vs 8342, hypothesis list |
| `39_ADVERSARIAL_STRESS_TEST_DESIGN.md` | Stress suites A–F; known-answer boundary cases; falsification standards; stop rules |
| `40_NUMERICAL_ACCURACY_BENCHMARK_PROTOCOL.md` | Existing errors; required benchmarks; tolerance table; failure handling |
| `41_MONTE_CARLO_PRECISION_AND_COMPUTATIONAL_BUDGET.md` | MCSE/power tables; measured runtimes; Tier 0–3 budgets; storage; stopping rules |
| `42_THEOREM_TO_EXPERIMENT_TRACEABILITY.md` / `.csv` | 37 trace rows for all available programme results; mission-named theorems marked UNAVAILABLE |
| `43_INDEPENDENT_COMPUTATIONAL_VALIDATION_PROTOCOL.md` | Independence, hashes, replications, Gate 6 checklist, what this audit did/did not check |
| `44_COMPUTATIONAL_RESEARCH_ASSESSMENT.md` | Verdict, classification of results, gate readiness, required actions from Kilo/Claude/owner |
| `45_FREEBUFF_HANDOFF_20261228.md` | Cross-agent handoff: findings, evidence, unresolved, contradictions, decisions |

## Scripts and results (new, deterministic)

| File | Content |
|---|---|
| `scripts/diagnose_coverage_discrepancy.py` → `results/diagnose_coverage_discrepancy.json` | Independent exact K=1 plug-in/cut coverage; implied f for 0.6745 and 0.8342; provenance of 0.6745 in old D-A row; 19 s, no RNG |
| `scripts/audit_stored_outputs.py` → `results/audit_stored_outputs.json`, `…_stdout.txt` | Read-only consistency audit: doc vs stored numbers, seed collision, mission-value search, absence flags, evidence hashes |
| `scripts/make_manifest.py` → `results/MANIFEST_SHA256.csv` | SHA-256 manifest of new deliverables/scripts/results + 34 historical evidence files; CSV/JSON parse checks |
| `results/diagnose_coverage_discrepancy.json` | Detailed diagnostic output |
| `results/audit_stored_outputs.json` | Detailed audit output |
| `results/MANIFEST_SHA256.csv` | Hash manifest |

## Key findings at a glance

1. The mission's deliverables 35–44 were absent; they are created here.
2. Existing corpus: Gate 7 MC (known K=3, 3000 reps) + Gate 8 exact (K=1/K=2) +
   old `fp_modular` verification. Not a complete simulation design.
3. 0.6745 is the old independent-validation D-A value at N=60, pi=.6, v=10
   (stored 0.6744786); 0.8342 is the Gate 7 D-B f=0.5 formula. Comparing them is
   a DGP mismatch. 0.9669 is not in any stored file (unresolved).
4. Stored Gate 7/8 numbers pass independent checks at anchor points; 14 existing
   fp_modular tests and all V1–V10 checks pass.
5. Gate 7 seed formula pairs correct/misspec arms without documentation.
6. MC is NO-GO until the other gates close and the owner authorises it;
   deterministic exact work can proceed after decisions.

## Reproduction

Run from `research/bayesian_modular_calibration/`:

```
python -m pytest -q -p no:cacheprovider tests/test_fp_modular.py
python verification/verify_independent.py
python computational_audit_20261228/scripts/diagnose_coverage_discrepancy.py
python computational_audit_20261228/scripts/audit_stored_outputs.py
python computational_audit_20261228/scripts/make_manifest.py
```
