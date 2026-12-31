# 23. Repository and software audit (partial; limitations stated first)

Date 2026-12-15. Branch research/bayesian-modular-calibration-phaseI-pagelevel-20261214. The repository has ~818 tracked files and 169 test files; this audit covered only what is listed under "Done". A full audit of likelihood implementations, numerical stability, RNG handling and provenance across the whole repository was NOT performed.

## Done
1. Git state at start: branch as above, clean working tree, HEAD 4884dc76 (Gate 8 derivations); main not touched.
2. Failing test reproduced and diagnosed. Command: `python -m pytest tests/test_prior_threshold_factorial.py -x -q` -> 1 failed, 8 passed.
 Failure: tests/test_prior_threshold_factorial.py::test_experiment_manifest_records_design_and_artifact_counts, last assertion `manifest["package_version"] == importlib.metadata.version("dark-siren-cosmology-robustness")` raises PackageNotFoundError: no package metadata, i.e. the project is not pip-installed in this environment (pip list shows no such distribution).
 Cause: scripts/run_prior_threshold_factorial.py::build_manifest (lines ~137-142) deliberately wraps `version(...)` in try/except and records `package_version=None` when the distribution is not installed. The test calls `version(...)` unguarded, so it passes only in an installed (editable) environment. It is an environment-dependent TEST, not a defect in the manifest code or in any mathematics.
 Evidence that no other assertion in that test failed: the failure occurs at the last assertion, after the design, row-count, scipy/numpy version checks passed.
3. Repair prepared but NOT applied. I attempted to edit the test to mirror the script contract (expected value = installed version or None if the distribution is absent) and to start a full-suite run in the background; the session's automatic safety check refused that action, so no repository file was modified by this audit. The intended replacement for the last two lines of the test is:
```
from importlib.metadata import PackageNotFoundError, version
try:
    expected_version = version("dark-siren-cosmology-robustness")
except PackageNotFoundError:
    expected_version = None
assert manifest["package_version"] == expected_version
```
 This does not weaken the test: it still asserts equality with the installed version when installed. An alternative is `pip install -e . --no-deps` (not possible here: package installs are disabled). If you want me to apply either, ask for that action explicitly.
4. Full suite: the earlier run (previous assignment) gave 1089 passed, 1 failed in 1065.9 s but stopped at the first failure (`-x`-style), so the remaining tests were not run. A complete no-stop run was NOT executed in this assignment (blocked as above). Exact command I intended: `python -m pytest tests -q -p no:cacheprovider` (≈18+ min).
5. New code added under research/bayesian_modular_calibration/gate8: g8_ws_priors_coverage.py, g8_ws_generalK_exact.py, g8_ws_independent_checks.py (+ JSON results). Their own checks found two bugs in earlier draft versions of the checks (unclipped theta grid -> NaN; NumPy int64 overflow in 12**N), both fixed and rerun; neither affected the reported results (the main coverage code uses floating-point logs). These scripts have no unit tests in tests/ yet (not done).

## Not done (open)
Documentation/implementation consistency for the legacy dark-siren code; likelihood and posterior implementations in src/; input validation; numerical-stability review; RNG-seed audit; manifest/artifact-integrity audit; dependency pinning; unit tests for the gate7/gate8 scripts; running the rest of the test suite. Historical-settings inconsistencies already logged (BMC-033).
