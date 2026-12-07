# Hidden-population quadrature CI repair audit

**Date:** 7 December 2026  
**Base commit:** `d43f32d050b6fd91f1c8a07cd6beb1288c990f16`  
**Repair branch:** `research/fix-hidden-population-quadrature-tolerance-20261207`  
**Repair commit:** `a00afa4e4ebcd118aa7bdba231b809b8d624ff37`

## 1. Triggering CI evidence

The full `tests` workflow run `47651863992` (6 December 2026) did not pass:

- Python 3.10: failed at `tests/test_hidden_population.py::test_hidden_component_quadrature_converges`.
- Python 3.11: cancelled before completion.
- Python 3.12: cancelled during the production-dimension KDE benchmark.
- The Python 3.10 failure was a single absolute-tolerance miss: maximum difference (2.00152481\times10^{-8}), against an absolute tolerance of (2.0\times10^{-8}). The displayed arrays agreed to the shown precision; 11 other tests in that file passed.

The failure was not evidence of a likelihood normalization error. It exposed a brittle convergence assertion comparing quadrature orders 48 and 96 at a threshold that the coarse-order comparison exceeded by approximately (1.52\times10^{-11}).

## 2. Numerical investigation

The hidden-component integral was independently re-evaluated using the same Gauss–Legendre nodes, truncated-normal normalization, Gaussian log-distance likelihood, and log-sum-exp aggregation.

For (u=\log(100,180,260)), (H_0=70), (mu_h=0.075), (sigma_h=0.012), and (sigma_u=0.1), the maximum absolute differences were:

| Orders compared | Maximum absolute difference |
|---|---:|
| 48 vs 96 | (2.00152535\times10^{-8}) |
| 64 vs 128 | (2.22044605\times10^{-13}) |
| 96 vs 192 | (1.59872116\times10^{-14}) |
| 128 vs 256 | (7.10542736\times10^{-15}) |

The 96-, 128-, 192-, 256-, 384-, 512-, and 768-point evaluations agree to floating-point precision for this test case. This supports the interpretation that the original assertion compared a coarse rule with a converged rule, rather than detecting a defect in the high-order result.

## 3. Repair made

Only `tests/test_hidden_population.py` was changed:

- Compare 64-point and 128-point quadrature instead of 48-point and 96-point quadrature.
- Tighten the asserted absolute tolerance to (10^{-10}), which is materially looser than the observed (2.22\times10^{-13}) discrepancy but still stringent.
- Document why the previous coarse-order comparison was brittle.

No scientific model, likelihood, prior, data-generating process, posterior calculation, or archived result was changed.

## 4. Validation status and limitations

- Independent numerical reproduction of the quadrature calculation: **completed** for the specified test case.
- Targeted repository pytest execution: **not yet run** in this environment.
- Full three-version GitHub Actions matrix on the repair commit: **not yet observed**.
- The earlier run's Python 3.11 and 3.12 jobs were cancelled; they are not passes.
- This repair validates one numerical regression test only. It does not validate the full scientific model, identify a novel astrophysical method, or establish publication readiness.

## 5. Reproducibility

The calculation can be reproduced from the implementation in `src/dark_siren_robustness/hidden_population.py` and the test inputs in `tests/test_hidden_population.py`. The relevant earlier workflow is [run 47651863992](https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness/actions/runs/47651863992).

