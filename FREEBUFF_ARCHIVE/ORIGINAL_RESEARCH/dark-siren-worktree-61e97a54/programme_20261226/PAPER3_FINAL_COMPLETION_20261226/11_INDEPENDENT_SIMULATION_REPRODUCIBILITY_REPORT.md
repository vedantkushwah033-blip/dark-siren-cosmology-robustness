# 11 — Independent simulation and reproducibility report

Date: 2026-12-26. Status: new independent computations. **The original Paper 3
simulation was not reproduced** because `p3_estimator_limits.py`, the
generators, raw outputs, configurations, seeds and reports are missing (01,
02). Everything below is new audit evidence and is labelled as such.

## 1. Environment and commands

- Python 3.15.2; numpy 2.5.4; scipy 1.18.1; matplotlib 3.11.2.
- Working directory: detached worktree
  `dark-siren-worktree-61e97a54`, commit
  `61e97a54ff679d741fc32812eac2d9829d20ad76`.
- Audit root: `programme_20261226/PAPER3_FINAL_COMPLETION_20261226/`.
- Commands (from the audit root):

```
python scripts/weak_overlap_audit.py
python scripts/dark_siren_audit.py --seed 2026122602 --r-cat 10 --m-event 20 \
       --n-validation 2000 --n-parent 4000 --e-values 10 30 100 300
python scripts/analyse_dark_siren.py
python scripts/crosscheck_dark_siren_targets.py
python scripts/counterexample_mean_vs_distribution.py
python scripts/make_figures.py
```

The dark-siren run log is `results/dark_siren_run.log` (elapsed 271.5 s;
60/60 fits `ok`). The weak-overlap run has R = 4000 replications at each of
six `pi_min` values and seed 2026122601.

## 2. Weak-overlap experiment (new design)

Design and results are in 06/07. Reproducibility checks:

- Exact empty-stratum and undefined-plug-in probabilities match the Monte
  Carlo rates within about two MC standard errors at all six `pi_min` values
  (max deviation 0.013 at `0.005`, SE 0.005; `results/weak_overlap_events.csv`).
- At the baseline `pi_min = 0.01`: undefined MC = 0.02025 (81/4000, SE
  0.00223), exact = 0.01789; catalogue empty any MC = 0.01850, exact = 0.01822;
  validation zero selected any MC = 0.02100, exact = 0.01822.
- Replicate-level arrays for `pi_min = 0.01` and `0.001` are saved in
  `raw/weak_overlap_replicates.npz`.
- Fallback rules were pre-specified in code before running (Jeffreys,
  Laplace, floor 0.005, floor 0.001, pooling) and all are evaluated on every
  replication.
- No result is conditioned on success without also reporting the success
  probability. Conditional rows in `weak_overlap_grid.csv` carry
  `kind=conditional_success` and explicit `p_success`.

Limitations: one design, four strata, Bernoulli selection within stratum,
equal validation and catalogue parent sample sizes 1600. The exact formulas
are specific to this multinomial cell design; the qualitative claims are
generic.

## 3. Dark-siren experiment (new independent reconstruction)

The model follows the repository toy truth definitions (05): redshift
`0.01 <= z <= 0.40`, intensity `lambda(z)`, base host weight
`h(z) = 1 + 1.5(z-0.01)/0.39`, Gaussian distance noise `sigma = 140 Mpc`,
detection threshold `T = 250 Mpc`, true `H0 = 70`, H0 grid 55–85 with step
0.75 (41 points). Working inclusion models are fitted by unpenalised logistic
MLE on a validation sample of 2000; the catalogue is formed from an
independent parent sample of 4000 with retention by the true selection
probability. Ten validation/catalogue draws per scenario and 20 event sets of
up to 300 events give 200 event sets per scenario per E. The selected
likelihood includes the detection denominator and host weights normalised
over the catalogue. Scenarios:

- S0: quadratic-logit truth with `gamma = 0` (linear), linear working model —
  correct.
- S1: quadratic-logit truth with `gamma = 1`, linear working model —
  misspecified.
- S2: same truth, quadratic working model — correct.
- S3: floor-logit truth with floor 0.10, linear working model — misspecified.
- S4: floor-logit truth with floor 0.02, linear working model — misspecified.
- S5: outcome-dependent selection with interaction
  `expit(alpha - 1.5x + 1.5y + 2xy)`, working joint logistic `[1, x, y]` —
  interaction omitted.

### 3.1 Pseudo-true targets and independent cross-check

| Scenario | target (41-grid) | repo `dsr_theory` target | abs diff | distortion vs 70 | L1 density distortion |
|---|---:|---:|---:|---:|---:|
| S0 | 69.998266 | 69.999224* | 7.9e-05 | -0.0017 | 1.5e-17 |
| S1 | 73.228430 | 73.229321* | 5.7e-05 | +3.2284 | 0.1666 |
| S2 | 69.998266 | 69.999224* | 7.9e-05 | -0.0017 | 5.0e-17 |
| S3 | 72.614075 | 72.613913* | 6.4e-05 | +2.6141 | 0.1198 |
| S4 | 71.135644 | 71.135532* | 7.3e-05 | +1.1356 | 0.0484 |
| S5 | 71.334491 | 71.335239* | 4.5e-05 | +1.3345 | 0.0960 |

*The `dsr_theory` values in `dark_siren_crosscheck.csv` are computed on a
different grid; the reported abs difference is between the audit's 41-grid
target and the repository code's independent target. The main pseudo-target
table (`dark_siren_pseudo_targets.csv`) uses the 41-grid values.

Maximum absolute difference between the two independent implementations is
`7.9e-05`, saved in `results/dark_siren_crosscheck.csv`. This is a coding
cross-check, not external validation.

### 3.2 Finite-sample convergence

Mean `H0_hat` with cluster MCSE (clustered by validation/catalogue draw,
10 clusters; see `dark_siren_summary.csv`):

| Scenario | target | E=10 mean (MCSE) | E=30 | E=100 | E=300 | bias vs target at E=300 |
|---|---:|---:|---:|---:|---:|---:|
| S0 | 69.998 | 72.384 (0.818) | 70.906 | 70.326 | 70.182 (0.422) | +0.184 |
| S1 | 73.228 | 75.853 (0.904) | 73.963 | 73.388 | 73.312 (0.404) | +0.084 |
| S2 | 69.998 | 73.332 (0.925) | 70.577 | 70.080 | 69.946 (0.506) | -0.052 |
| S3 | 72.614 | 75.840 (0.592) | 73.210 | 72.610 | 72.227 (0.323) | -0.388 |
| S4 | 71.136 | 74.986 (1.356) | 72.176 | 71.584 | 71.251 (0.574) | +0.115 |
| S5 | 71.334 | 74.005 (0.538) | 72.085 | 71.250 | 71.273 (0.192) | -0.061 |

At E=300 all six means are within about 1.2 cluster MCSEs of their predicted
pseudo-targets, while S1, S3, S4 and S5 remain far from the true `H0 = 70`.
This separates the `O(1)` target distortion from the `O(E^-1/2)` event-noise
variance. At E=10 the finite-sample bias is 2.4–3.9 km/s/Mpc because the
H0 grid is bounded and the profile likelihood is flat/skewed at small E.

All 60 fits (6 scenarios × 10 catalogue draws) returned status `ok`; no
catalogue had fewer than 5 hosts and no estimated `pi_hat` was nonpositive
(`results/dark_siren_fits.csv`). Mean ESS and weight ratios are in
`dark_siren_summary.csv`: the largest mean max/mean weight is 33.8 (S0) and
the mean ESS ranges from 342 (S1) to 1165 (S5).

### 3.3 Numerical checks

For the first catalogue draw in each scenario, the binned host-density
log-likelihood (120 bins) was compared with the full-host calculation for 60
simulated events (`results/dark_siren_numerical_check.json`):

- maximum absolute per-event log-likelihood difference: 0.0274 (S0);
- mean absolute difference: 0.0006–0.0010 across scenarios;
- positive bin counts: 111–120 of 120.

The binning error is small compared with differences between scenarios
(1.3–3.2 units in the target) and with the MCSEs. The 41-point H0 grid step
is 0.75, and targets are refined by parabolic interpolation; target rounding
uncertainty is much smaller than the scenario distortions.

## 4. Mean-preserving counterexample

`scripts/counterexample_mean_vs_distribution.py` builds a degree-2
perturbation of the true host density with zero integral against `1` and `z`.
At `eps = 0.8` the mean redshift changes by `5.6e-17` and the variance by
`7.3e-5`, while the dark-siren pseudo-target changes from 69.998 to 70.086
(+0.086). Output: `results/counterexample_mean_vs_distribution.json`. This
is an exact (up to quadrature) algebraic counterexample, not a simulation.

## 5. What this report establishes and what it does not

**Establishes (for the toy model only):**

- The dark-siren estimator converges to the predicted pseudo-target as E
  grows; misspecification shifts that target by 1.1–3.2 km/s/Mpc.
- The audit implementation agrees with the repository's independent
  expectation calculation to below `1e-4`.
- Weak-overlap failure rates in the new four-stratum design agree with exact
  formulas; conditioning on success hides bias; trimming changes the target.

**Does not establish:**

- Any reproduction of the original Paper 3 results (including 75/4000).
- A real-data or detector-likelihood validation; the toy model omits the GW
  mass model, real catalogue selection, host-galaxy correlations, and
  non-Gaussian distance errors.
- Uniform convergence rates or uniqueness for the dark-siren pseudo-target.
- That synthetic results are observational evidence. They are not.

## 6. Reproducibility checklist

| Item | Status |
|---|---|
| Original Paper 3 script/outputs/seeds recovered | No — missing (01, 02) |
| New weak-overlap code present and run | Yes — `scripts/weak_overlap_audit.py` |
| New dark-siren code present and run | Yes — `scripts/dark_siren_audit.py` |
| Seeds recorded | Yes — 2026122601, 2026122602 |
| Exact checks vs Monte Carlo | Yes — `weak_overlap_events.csv` |
| Independent code cross-check | Yes — max diff 7.9e-05 |
| Numerical binning check | Yes — max 0.0274 per event |
| All fits reported including failures | Yes — 60/60 ok, failures columns included |
| Branch changes / commits | None — detached worktree, untracked audit files only |
