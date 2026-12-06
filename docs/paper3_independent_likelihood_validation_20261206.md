# Paper 3 — independent numerical validation of the exact shared-PPP likelihood

**Status:** numerical identity validated (synthetic only).
**Date:** 2026-12-06.
**Script:** `scripts/validate_paper3_exact_likelihood_independent.py`
**Artifacts:** `artifacts/paper3_likelihood_validation_20261206/`
**Test:** `tests/test_paper3_independent_likelihood_validation.py` (3 passed).

## Why this check exists

The production likelihood
`exact_shared_ppp_likelihood` (`scripts/run_paper3_exact_shared_latent_ppp.py`)
marginalises one shared Poisson missing-galaxy catalogue with a set-partition
expansion. Each partition term carries `coefficient_C(mu, nobs, k, r)`, the
Poisson expectation of `(nobs + r + N')^-k`. That combinatorics is subtle, and
the historical implementation bug was an extra `mu**r` factor in `C_r`.

A formula can be self-consistent and still wrong. This check validates the
algebra against a **structurally independent** route that never uses set
partitions or `coefficient_C`.

## Independent reference calculation

On a small discrete redshift grid (`n_bins` cells) the shared missing
population is a product of independent Poisson cell counts
`N_b ~ Poisson(mu_b)`, with

```
mu_b = Lambda * p(z_b) * (1 - c(z_b | eta)) * (Z_MAX - Z_MIN) / n_bins.
```

For a realised count vector the catalogue-conditioned likelihood is

```
prod_k [ (A_k + sum_b N_b L_kb) / (nobs + sum_b N_b) ],
```

where `A_k` is the observed-catalogue contribution for event `k`, `L_kb` the
distance likelihood of a missing galaxy in cell `b`, and `nobs` the number of
**observed galaxies**. The marginal likelihood is the Poisson-weighted sum over
all count vectors with `0 <= N_b <= n_max`.

The production value and the brute-force value use the same `mu_b`, `A_k`,
`L_kb`; only the marginalisation algorithm differs. Agreement therefore tests
the partition/factorial-moment identity itself.

A deliberately wrong variant that inserts the spurious `mu**r` factor is also
computed. It uses the production code's own helpers but must fail the check.

## Results

| case | k | mu | model vs brute force | wrong `mu^r` variant vs brute force | truncation tail | MC z |
|---|---|---|---|---|---|---|
| n_events_1_lam3 | 1 | 1.391 | 1.65e-12 | 4.21e-02 | 5.5e-12 | 0.94 |
| n_events_2_lam3 | 2 | 1.391 | 5.98e-13 | 3.92e-01 | 5.5e-12 | -1.04 |
| n_events_3_lam3 | 3 | 1.391 | 1.19e-11 | 7.99e-01 | 5.5e-12 | 1.50 |
| n_events_4_lam3 | 4 | 1.391 | 6.49e-14 | 4.95e-01 | 5.5e-12 | -1.31 |
| n_events_4_lam6 | 4 | 2.782 | 3.59e-12 | **3.24e+00** | 2.7e-10 | 0.31 |
| n_events_4_lam1 | 4 | 0.464 | 1.67e-15 | -5.44e-01 | 0.0 | 0.36 |
| n_events_4_h0_60 | 4 | 1.391 | 5.15e-14 | 2.35e-01 | 5.5e-12 | 1.44 |
| n_events_4_h0_80 | 4 | 1.391 | 4.70e-12 | 7.91e-01 | 5.5e-12 | 1.57 |
| n_events_4_eta_alt | 4 | 1.472 | 3.09e-14 | 5.67e-01 | 2.6e-12 | -1.63 |
| n_bins_4_lam3 | 4 | 1.376 | 2.80e-13 | 7.20e-01 | 3.0e-11 | 0.05 |

- Maximum absolute relative difference between the production likelihood and
  brute-force enumeration: **1.19e-11** (double-precision round-off).
- Maximum truncated Poisson tail mass: **3.0e-11**, far below the differences
  being tested.
- The wrong `mu**r` variant is wrong by 4%–324%, and the error grows with `mu`,
  exactly as expected for a spurious extra intensity factor.
- Independent Monte Carlo over per-cell Poisson counts (200,000 draws) agrees
  with the enumeration with all `|z| < 1.7`.

Verdict: **PASS** (`paper3_likelihood_validation_summary.json`).

## What this does and does not establish

- It establishes that the production partition-sum implementation solves the
  stated discrete shared-PPP marginalisation identity correctly.
- It does **not** establish that the continuous quadrature is converged; that is
  a separate numerical question addressed by the grid-convergence study.
- It does **not** validate the astrophysical realism of the model, the uniform
  host assumption, or coverage of the H0 intervals.
- Synthetic numerical validation only; no real GW or galaxy data are used.

## Reproduce

```bash
python scripts/validate_paper3_exact_likelihood_independent.py
python -m pytest -q tests/test_paper3_independent_likelihood_validation.py
```

Deterministic seeds; runtime under one second. Every output file is hashed in
`paper3_likelihood_validation_manifest.json`.
