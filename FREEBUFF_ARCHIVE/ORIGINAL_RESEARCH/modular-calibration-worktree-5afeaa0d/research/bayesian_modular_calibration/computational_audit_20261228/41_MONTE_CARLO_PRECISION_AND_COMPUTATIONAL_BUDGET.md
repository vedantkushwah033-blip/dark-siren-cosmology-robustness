# 41. Monte Carlo precision and computational budget

**Scope.** Planning numbers only. No new large-scale MC was run in this audit.
The only computation run here is deterministic exact enumeration (19 s for the
coverage diagnostic). The mission requires explicit owner authorisation for
confirmatory MC; that permission has not been given.

## 1. Precision formulas

For a binary coverage estimate `p_hat = k/R` at nominal `p0 = 0.95`:
- Monte Carlo standard error: `MCSE = sqrt(p_hat(1−p_hat)/R)`.
- Wilson 95% CI: `(p_hat + z²/(2R) ± z sqrt(p_hat(1−p_hat)/R + z²/(4R²))) / (1 + z²/R)`,
  `z=1.96`.
- Approximate replicates for a two-sided α=0.05 test with 80% power to detect a
  deviation `δ` from `p0`: `R ≈ (z_{1−α/2}+z_{1−β})² p0(1−p0)/δ²`, i.e.
  with `p0=0.95`: `R ≈ 7.85 × 0.0475 / δ²`.

### Reproducible table

| R (replicates) | MCSE at p=0.95 | 95% CI half-width | MCSE at p=0.80 |
|---:|---:|---:|---:|
| 1,000 | 0.00689 | 0.0135 | 0.01265 |
| 2,000 | 0.00487 | 0.00955 | 0.00894 |
| 5,000 | 0.00308 | 0.00604 | 0.00566 |
| 10,000 | 0.00218 | 0.00427 | 0.00400 |
| 20,000 | 0.00154 | 0.00302 | 0.00283 |
| 50,000 | 0.000975 | 0.00191 | 0.00179 |

Power (80%, two-sided 5%) to detect a true coverage deviation `δ` at p≈0.95:
- δ=0.01: R≈3,730;
- δ=0.02: R≈932;
- δ=0.03: R≈414.

**Default choices.**
- Primary confirmatory cells: `R=20,000` (MCSE 0.0015) where runtime permits;
  minimum `R=5,000` (MCSE 0.0031) for secondary cells.
- A cell with `R<2,000` is labelled exploratory only; it cannot establish
  calibration within ±0.01.
- Exact computation replaces MC where the complete data space is enumerable
  (K=1 up to N≈600; K=2 tiny N; all moments and identities).

## 2. Existing measured runtimes (evidence base)

| Item | Measured / documented | Source |
|---|---|---|
| `fp_modular` 14 tests | 15.08 s (this audit) | run log |
| `verify_independent.py` (12 PASS lines) | seconds | this audit |
| `exact_calibration_exploratory.py` | 431.1 s stored | `verification/exact_calibration_results.json` |
| Gate 7 `posterior_coverage.py 3000` (all 6 rows) | about 4 min (documented) | docs/16 s10 |
| Gate 7 `replicate_borderline.py` (12,000 reps × 2 cells) | about 7 min | docs/16 s10 |
| Full repository test suite (earlier, stopped at failure) | 1,065.9 s for 1,090 tests | docs/23 |
| Deterministic coverage diagnostic (this audit) | 19 s | this audit |
| Gate 8 `g8_ws_priors_coverage.py` (25 prior×config cells) | minutes (documented) | docs/19 s4 |
| Track B one smoke dataset | 22 s | docs/13 |

From Gate 7 `posterior_coverage.py 3000`: 6 rows × 3000 = 18,000 replicates in
~240 s ≈ 0.013 s per replicate (including 1000-draw posterior simulation).
This is the only per-replicate cost measured for a multi-cell MC arm. It is a
4-method, K=3 closed-form computation; it is **not** a cost measure for
logistic or dark-siren arms.

## 3. Budget tiers

### Tier 0 — deterministic exact/audit (low risk; no RNG)
Arms: E0, E2.1, E2.3, E3.1 (K=2 exact), E7.2, E8 (full grid), E11.1–E11.3.
Estimated total: 1–3 CPU-hours; memory < 2 GB. Vectorised exact K=1 coverage
with N=600 and 25 cells is the largest item; run individually and monitor.

### Tier 1 — core MC (would require owner authorisation; exact anchors mandatory)
Arms (from 36):
- E1.1–E1.5: 20,000 + 20,000 + 20,000 + 10,000 + 10,000 = 80,000 replicates.
  At ~0.013 s/replicate (closed form, no posterior draws if exact quantiles) one
  estimate is ~17 min; with exact Beta quantile calls likely faster/equal.
  Budget 0.5–1.5 CPU-hours.
- E2.2: 24 cells × 5,000 = 120,000 cheap K=1 replicates; exact ppmf/quantile
  calculations; estimate 10–30 min (measure first).
- E3.2: 18-ish cells × 5,000 = 90,000 replicates with K=3–5 posteriors; if
  0.02–0.05 s/replicate, 0.5–1.3 CPU-hours.
- E7.1 MC arms: ~12 cells × 5,000 = 60,000 replicates; 0.5–1 CPU-hour.
- E4.1/E4.2 MC arms: ~8 cells × 5,000 = 40,000; 0.5–1 CPU-hour.
- Total Tier 1: roughly 3–6 CPU-hours, memory < 4 GB, single machine feasible
  overnight. Still needs approval because it is a simulation programme, not a
  diagnostic.

### Tier 2 — covariate/outcome logistic (requires pilot cost measurement)
Arms E5.1–E5.3, E6.1, E9.2.
- Per replicate requires: generate population, SRS validation, fit logistic
  sieve (MAP/Gauss–Hermite or MCMC), compute target and interval. Cost depends
  strongly on implementation (Laplace vs full quadrature vs MCMC).
- If ≈1 s/replicate: 10 cells × 2000 reps = 20,000 s ≈ 5.6 CPU-hours per
  design; if ≈10 s/replicate: ≈56 CPU-hours.
- Budget before execution: measure one cell × 20 reps with a timer; multiply by
  planned reps and cells; add 50% for re-runs. Hard cap: 20 CPU-hours without
  re-approval.
- Track B has a documented 22 s per smoke dataset (single fit + events +
  posterior grid). At 2,000 reps per cell that is ~12 h per cell; a 12-cell
  pre-registration would be ~146 CPU-hours. Must not be started without
  optimisation and explicit approval.

### Tier 3 — dark-siren pre-registration (deferred; not approved)
Arms E10.1/E10.2. Cost unmeasured at scale; lower priority than closing Gates
2–5. No work authorised.

## 4. Resource estimates summary

| Tier | Arms | Mode | Replicate requirement | CPU-hours (est.) | Memory | Authorization |
|---|---|---|---:|---:|---:|---|
| 0 | E0, E2.1/2.3, E3.1, E7.2, E8, E11 | exact/deterministic | NA | 1–3 | <2 GB | not required for exact diagnostics; report to owner |
| 1 | E1, E2.2, E3.2, E4.1/4.2, E7.1 | MC | 5,000–20,000/cell | 3–6 | <4 GB | **required (not granted)** |
| 2 | E5, E6, E9.2 | MC + logistic fit | 2,000/cell | 10–60 (to measure) | <8 GB | **required + pilot cost** |
| 3 | E10 | MC, Track B | 2,000/cell | >100 (to measure) | TBD | **required + Pompe audit** |

## 5. Storage and reproducibility

- Store per-replicate summary rows (not raw posterior draws) by default:
  columns `experiment, arm, cell, replicate, method, target, covered, width,
  bias, undefined_flag, seed`. For 90,000 replicates × 4 methods × 2 targets
  ≈ a few million rows; compressed parquet/CSV < 1 GB. Raw draws only on
  request for diagnostic cells.
- Each run writes a manifest: code hashes, package versions, seed registry hash,
  start/end time, machine, command. Do not overwrite historical result files;
  write new dated folders.
- Checkpoints every ~100 replicates (or every 5 min) so long runs can resume;
  resuming must reproduce the saved seeds.

## 6. Stopping and safety rules

- Stop if any exact anchor cell differs from MC by >3 MCSE; fix before
  continuing.
- Stop if `undefined_rate` >0.05 without a pre-specified rule; report.
- Stop if a cell's runtime exceeds the approved budget by >25%; ask owner.
- No automatic launch; all MC runs wait for explicit approval and a filled
  pre-registration record (arm ID, estimand, method, R, seed registry hash,
  expected MCSE, anchor exact value, owner approval date).

## 7. What the precision plan does not claim

- It does not estimate the cost of the logistic or Track B arms; those require
  measurement.
- It does not make any MC results confirmatory; the mathematical and literature
  gates (G2–G5) remain open.
- It does not justify choosing `R` after seeing results; R is set per cell in
  advance from this table and the pre-registration.
