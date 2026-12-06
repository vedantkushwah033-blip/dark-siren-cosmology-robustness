# Paper 3 — posterior-grid convergence and H0 support truncation

**Status:** numerical diagnostic completed (synthetic only); the H0 marginal is
not quantile-converged at the production resolution.
**Date:** 2026-12-06.
**Script:** `scripts/run_paper3_grid_convergence.py`
**Artifacts:** `artifacts/paper3_grid_convergence_extended_20261206/`
**Tests:** `tests/test_paper3_grid_convergence.py` (helpers) and
`tests/test_paper3_grid_convergence_artifact.py` (committed-artifact integrity).

## Why this study exists

The production posterior (`posterior_for_dataset`) evaluates H0 on a uniform
13-point grid over `[55, 85]` km s^-1 Mpc^-1. A previous resolution audit varied
`n_h`, `n_alpha`, `n_beta` and `n_z` but *held the support fixed*, so it could
only test resolution inside that box. It reported apparent convergence with a
residual H0 95% lower bound pinned at 55.0 and a boundary mass of 1.8%–5.9%
(`artifacts/paper3_grid_convergence_20261206/`).

A boundary mass that survives refinement is a support-truncation signature, not
a resolution artefact. This study therefore asks four separate questions:

1. **Support sensitivity.** Does `[55, 85]` truncate the posterior? Compare
   `[55, 85]`, `[20, 100]` and `[10, 120]` at the same fine resolution.
2. **H0-grid convergence.** How much do the H0 median, credible intervals and
   marginal density move as `n_h` goes from 21 to 221 over `[10, 120]`?
3. **Redshift quadrature.** Is `n_z = 90` sufficient?
4. **Completeness grid.** Is a 9x9 `(alpha, beta)` grid sufficient?

## Design

- Uniform nested grids: the 221-point H0 grid over `[10, 120]` has spacing 0.5,
  and every coarser grid (`n_h = 21, 45, 111`) is an exact subset. One fine
  likelihood grid therefore serves the whole ladder.
- Fixed synthetic datasets: seeds `20261206` and `20261208`, four GW events,
  truth `H0 = 70`, `alpha = 0.8`, `beta = -1.4`, parent PPP rate 1200.
- Reference: `n_h = 221` over `[10, 120]`, `n_alpha = n_beta = 9`,
  `n_z = 90`. Auxiliary ladders fix the other axes while one varies.
- Statistics: H0 median and 68%/95% quantiles; total-variation distance (TVD)
  and maximum CDF difference on a common 0.5 km/s/Mpc grid; log evidence.

The script separates the *support* question from the *resolution* question by
evaluating every support on the same fine grid. Comparisons are therefore not
confounded by resolution.

## Results

### 1. Support truncation

| seed | H0 support | n_h | median | 68% interval | 95% interval | lower-edge mass | upper-edge mass | logZ |
|---|---|---|---|---|---|---|---|---|
| 20261206 | [55, 85] | 61 | 63.586 | [58.922, 67.916] | [55.492, 71.880] | 1.20e-2 | 8.1e-8 | -53.6331 |
| 20261206 | [20, 100] | 161 | 62.964 | [56.885, 67.631] | [48.680, 71.704] | 1.14e-7 | 9.1e-18 | -53.5308 |
| 20261206 | [10, 120] | 221 | 62.964 | [56.885, 67.631] | [48.680, 71.704] | 2.80e-10 | 2.2e-33 | -53.5308 |
| 20261208 | [55, 85] | 61 | 64.672 | [59.428, 69.720] | [55.645, 74.771] | 1.01e-2 | 3.7e-5 | -53.5088 |
| 20261208 | [20, 100] | 161 | 64.100 | [57.674, 69.435] | [49.203, 74.579] | 2.19e-8 | 3.4e-10 | -53.4248 |
| 20261208 | [10, 120] | 221 | 64.100 | [57.674, 69.435] | [49.203, 74.579] | 8.48e-12 | 5.8e-21 | -53.4248 |

Change relative to the wide `[10, 120]` reference at the same resolution:

| seed | H0 support | Δmedian | Δlo68 | Δlo95 | TVD | ΔlogZ |
|---|---|---|---|---|---|---|
| 20261206 | [55, 85] | +0.622 | +2.037 | +6.812 | 0.097 | -0.102 |
| 20261206 | [20, 100] | +0.000003 | +0.000014 | +0.000081 | 5.2e-7 | -5.2e-7 |
| 20261208 | [55, 85] | +0.571 | +1.754 | +6.442 | 0.081 | -0.084 |
| 20261208 | [20, 100] | +0.0000003 | +0.000001 | +0.000007 | 4.7e-8 | -4.7e-8 |

Reading: the old support truncates the **lower** tail, not the upper tail. The
median moves by only about 0.6 km/s/Mpc, but the 95% lower bound moves by about
6.5 km/s/Mpc and roughly 1% of the marginal mass is left on the old lower edge.
`[20, 100]` already removes the truncation (lower-edge mass < 2.2e-8) and is
numerically indistinguishable from `[10, 120]` at spacing 0.5.

### 2. H0-grid convergence over `[10, 120]`

| seed | n_h | spacing | median | 68% interval | 95% interval | logZ |
|---|---|---|---|---|---|---|
| 20261206 | 21 | 5.5 | 60.542 | [54.394, 64.880] | [45.544, 69.809] | -53.53079 |
| 20261206 | 45 | 2.5 | 61.940 | [55.799, 66.710] | [47.688, 70.872] | -53.53083 |
| 20261206 | 111 | 1.0 | 62.710 | [56.623, 67.394] | [48.414, 71.483] | -53.53083 |
| 20261206 | 221 | 0.5 | 62.964 | [56.885, 67.631] | [48.680, 71.704] | -53.53083 |
| 20261208 | 21 | 5.5 | 61.565 | [54.983, 67.452] | [46.315, 72.734] | -53.42479 |
| 20261208 | 45 | 2.5 | 63.099 | [56.600, 68.532] | [48.151, 73.765] | -53.42478 |
| 20261208 | 111 | 1.0 | 63.849 | [57.413, 69.191] | [48.959, 74.352] | -53.42478 |
| 20261208 | 221 | 0.5 | 64.100 | [57.674, 69.435] | [49.203, 74.579] | -53.42478 |

Residual relative to `n_h = 221`:

| seed | n_h | Δmedian | TVD | ΔlogZ |
|---|---|---|---|---|
| 20261206 | 21 | -2.422 | 0.136 | +4.2e-5 |
| 20261206 | 45 | -1.024 | 0.072 | -5.1e-9 |
| 20261206 | 111 | -0.254 | 0.086 | +1.7e-10 |
| 20261208 | 21 | -2.536 | 0.180 | -7.9e-6 |
| 20261208 | 45 | -1.002 | 0.071 | +2.0e-7 |
| 20261208 | 111 | -0.251 | 0.018 | -8.3e-11 |

Two facts stand out. First, **the evidence converges almost immediately**:
`logZ` is stable to better than `1e-6` across the whole ladder. Second,
**quantiles converge slowly and not monotonically in TVD**: at spacing 1.0 the
median still moves by ~0.25 km/s/Mpc, and the TVD is 0.086 for one seed but
0.018 for the other. The H0 marginal is spiky because each GW event may be
hosted by several catalogue galaxies along the line of sight; thin spikes that
fall between grid points shift quantiles and TVD rather than the normalisation.
Spacing 0.5 is the finest grid tested, so the remaining discretisation error at
that spacing is unknown; the recommendation below therefore treats spacing 1.0
as clearly inadequate and spacing 0.5 as the best available choice rather than a
proven-converged one.

### 3. Redshift quadrature (`n_h = 45`)

| seed | n_z | Δmedian vs 180 | ΔlogZ vs 180 |
|---|---|---|---|
| 20261206 | 45 | -0.0075 | -8.1e-5 |
| 20261206 | 90 | -0.0015 | -1.6e-5 |
| 20261208 | 45 | -0.0220 | -1.9e-3 |
| 20261208 | 90 | -0.0044 | -3.9e-4 |

`n_z = 90` is adequate: the residual median shift is below 0.005 and the
evidence shift below `4e-4`. `n_z = 180` changes nothing material.

### 4. Completeness grid (`n_h = 45`, `n_z = 45`)

| seed | n_alpha=n_beta | Δmedian H0 vs 9x9 | ΔlogZ vs 9x9 | alpha median | beta median |
|---|---|---|---|---|---|
| 20261206 | 3x3 | +0.158 | +1.523 | 0.300 | -2.050 |
| 20261206 | 5x5 | +0.103 | +0.277 | 0.514 | -1.621 |
| 20261206 | 9x9 | 0 | 0 | 0.527 | -1.200 |
| 20261208 | 3x3 | -0.179 | +0.833 | 0.353 | -2.129 |
| 20261208 | 5x5 | +0.017 | +0.538 | 0.948 | -2.271 |
| 20261208 | 9x9 | 0 | 0 | 1.027 | -1.984 |

The H0 median is insensitive to the completeness grid, but the **evidence is
not**: 3x3 is off by 0.8–1.5 log units and even 5x5 is off by 0.28–0.54. A 9x9
grid is required for evidence comparisons. (The recovered `(alpha, beta)`
medians are themselves poorly constrained and differ between seeds; that is a
model-identifiability issue outside the scope of this grid study.)

### Corroboration from the archived replicate runs

The truncation is not confined to the two study seeds. In the committed
archives, the 95% lower bound sits exactly on the old support edge for a large
fraction of replicates:

| archive | replicates | `lo95 == 55.0` | fraction | `lo68 == 55.0` | `hi95 == 85.0` |
|---|---|---|---|---|---|
| `20261207` | 200 | 59 | 29.5% | 1 | 0 |
| `20261208` | 300 | 87 | 29.0% | 0 | 0 |

For those replicates the reported 95% interval is a one-sided truncation of the
true interval, so `coverage95` and `mean_width95` in those archives cannot be
interpreted as calibrated interval statements. The point estimates are much
less sensitive: the median moves by about 0.6 km/s/Mpc when the support is
widened at fixed fine resolution.

## Recommendation

Use the wide support and the finest tested resolution:

- **H0 support:** `[20, 100]` (adequate; lower-edge mass < 2.2e-8) or
  `[10, 120]` (conservative). **Not** `[55, 85]`.
- **H0 resolution:** spacing 0.5 (`n_h = 161` on `[20, 100]`, or `n_h = 221` on
  `[10, 120]`). Spacing 1.0 (`n_h = 111`) is not adequate for quantiles: the
  median still moves by ~0.25 km/s/Mpc and the TVD reaches 0.086.
- **Completeness:** `n_alpha = n_beta = 9`.
- **Redshift quadrature:** `n_z = 90`.

**Cost.** The reference configuration (`221 x 9 x 9 x 90`) took 258–287 s per
synthetic dataset in the final run (494–514 s in an earlier run under heavier
machine load), and the whole two-seed sweep took 891 s. A 300-replicate
production run on this grid would therefore take roughly a day single-threaded
(about 23 h at 280 s per dataset, up to ~42 h under the earlier timing) and is
not feasible under the 120-minute CI limit without vectorisation or
parallelisation. The corrected-grid 300-replicate experiment is **not** run
here; it is a separate, explicit follow-up. The historical `20261208` archive is
preserved unchanged.

## What this does and does not establish

- It establishes that the production H0 support truncates the posterior for the
  study datasets, that the H0 marginal is spiky, that the evidence converges
  much faster than the quantiles, and that 9x9 completeness and `n_z = 90` are
  adequate.
- It does **not** establish that spacing 0.5 is fully converged: a finer H0 grid
  was not tested, so the quoted quantiles remain lower bounds on the residual
  discretisation error.
- It does **not** establish astrophysical realism, correct host modelling,
  interval calibration, or performance against other methods.
- The wide uniform H0 prior is a numerical device to expose truncation, not a
  physically motivated prior.
- Two synthetic realisations are a diagnostic, not a population-level
  convergence proof.

## Reproduce

```bash
python scripts/run_paper3_grid_convergence.py \
  --full --seeds 20261206 20261208 \
  --output artifacts/paper3_grid_convergence_extended_20261206
python -m pytest -q tests/test_paper3_grid_convergence.py \
  tests/test_paper3_grid_convergence_artifact.py
```

The run is deterministic. Runtime is reported in the summary JSON; every output
file is hashed in `paper3_grid_convergence_extended_manifest.json`. Text files
are hashed after LF normalisation so the checksums are identical on Windows
(`core.autocrlf`) and Linux checkouts. The tests run in CI under Python
3.10/3.11/3.12 via the `numerical-diagnostics` job.
