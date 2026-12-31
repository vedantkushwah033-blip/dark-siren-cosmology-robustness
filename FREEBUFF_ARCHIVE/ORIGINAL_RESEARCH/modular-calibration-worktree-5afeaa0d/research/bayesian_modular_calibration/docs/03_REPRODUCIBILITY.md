# Reproducibility documentation (Phase 3)

**Environment used:** Python 3.13 (container), numpy 2.x, scipy 1.x, pytest. Only numpy/scipy/pytest are required; no network. No random numbers are used anywhere in this
package (all computations are deterministic enumeration, closed forms or Gauss-Jacobi/adaptive quadrature), so there are no seeds.

**Layout**
* `code/fp_modular/model.py`: the three posteriors, closed forms, exact calibration functions.
* `tests/test_fp_modular.py`: 14 automated tests.
* `verification/verify_independent.py`: independent script that does **not** import the package (11 checks V1-V10, results in `verification_results.json`).
* `verification/exact_calibration_exploratory.py`: exploratory exact calibration (id FPC-BMC-EXACT-001), output `exact_calibration_results.json`.

**Commands** (from `research/bayesian_modular_calibration/`)
```
python3 verification/verify_independent.py          # expect: ALL PASSED
cd tests && python3 -m pytest -q test_fp_modular.py # expect: 14 passed
python3 verification/exact_calibration_exploratory.py   # ~3-6 minutes
```
**Mutation check (done once, by hand):** four deliberate bugs (wrong Beta update, wrong joint Beta-function argument, dropped prior correction in the Bayesian FPC, wrong plug-in
estimator) were each caught by the tests (3, 2, 1 and 1 failures respectively).

**Numerical-accuracy evidence:** conditional NegBin law vs adaptive quadrature 1.7e-15 (V1); closed-form joint pmf vs a 2-D numerical integral 3e-15 relative (V2); cut pmf vs closed form 3e-15
(V3); BNB moments vs direct summation to 1e-6/1e-4 (V4); joint == cut when s=rho=0 to 6e-16 (V6); Bayesian FPC exact rational equality in 5 cases (V8).

**Known limitations:** pmfs are truncated at `umax`; heavy-tailed cases (alpha<=2) return a tail-mass estimate that is a heuristic (power-law extrapolation), not a bound. Exact
calibration tables are truncated at cmax=umax (300-900) with table mass >= 0.9999997 reported. Gauss-Jacobi uses 400 nodes; convergence checked against adaptive `quad` at selected points only.
