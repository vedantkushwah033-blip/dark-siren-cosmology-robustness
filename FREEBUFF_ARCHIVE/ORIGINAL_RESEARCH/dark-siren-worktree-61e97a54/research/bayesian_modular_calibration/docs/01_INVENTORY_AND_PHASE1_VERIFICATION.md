# Phase 1: repository inventory, verification and research-gap report

Date: 2026-12-12. Method: read-only inspection (`git ls-tree`, `git show`, detached worktrees in a scratch directory, no checkout of the working branch).
Classification: **VERIFIED** (I re-derived or re-ran it and it agreed), **REPORTED** (stated in a repo document, not re-run by me),
**PARTIALLY VERIFIED**, **UNVERIFIED**.

## 1. Scope actually covered (limits)
223 remote branches exist (211 under `research/`). I listed Bayesian-related files on 6 branches, read ~8 documents in full or in large part, ran tests on 2 branches
and re-computed one posterior independently. I did **not** review all 223 branches, all ~41 source modules or all documents. Findings are therefore a sample, not a census.

## 2. Existing Bayesian-related implementations found
| Item | Where | Status |
|---|---|---|
| Logistic inclusion-coefficient posterior by Laplace-Gauss-Hermite quadrature (`inclusion_posterior.py`, 448 lines) | branch `inclusion-posterior-quadrature-prototype` (and descendants) | **VERIFIED** on one dataset (d=1, n=60, order 19): posterior mean agrees with an independent 1201x1201 grid posterior to 4.9e-11, covariance to 1.5e-10. Its tests (`test_inclusion_posterior.py`, `test_shared_inclusion_likelihood.py`, `test_inclusion_posterior_smoke.py`) **34 passed** (my run). Only d=1 and one prior checked. |
| Modular H0 propagation (`log_marginalize_shared_parameter`, `shared_inclusion_likelihood.py`) | same | **REPORTED / PARTIALLY VERIFIED**: tests pass; the design document itself states "implementation and numerical validation not yet complete". No independent derivation by me. |
| Exact shared-latent Poisson-process marginal likelihood (Paper 3) | branch `paper3-bayesian-missing-galaxies-20261205` | **PARTIALLY VERIFIED**: 13 tests passed (my run, incl. the independent-likelihood validation test). Reported max relative difference 1.19e-11 vs the independent implementation is **REPORTED** (not re-derived by me). |
| Selected-likelihood SBC / posterior-calibration protocols and results | many docs, `tests/test_selected_likelihood_sbc.py` etc. | **REPORTED** only. |
| Exact SRSWOR 1-D logistic-MLE non-existence probability (Paper 2) | branch `paper2-finite-validation-uncertainty-20261205` | **REPORTED** (frozen record; brute-force comparison on 660 small frames reported). Not re-run. |
| Bernstein-Serfling certificate bound, vacuous in all 36 cells | same | **REPORTED**; my own check of the Prop. 5(b) bound at one design agrees that such bounds are vacuous (**VERIFIED** for that design only). |
| Full joint posterior, finite-frame Bayesian FPC, exact calibration of cut vs joint | - | **None found.** Created in this phase (`code/fp_modular`). |

## 3. Reported results I could not reproduce
* Historical Experiment A (360,000 fits): no raw files in any ref, generator absent: **UNVERIFIED** (unchanged from earlier audit; must not be cited).
* Paper 2 archived Monte Carlo tables (36 groups x 10,000 draws), Paper 3 200/300-replicate archives, CI-generated artifacts: raw CSVs are in the repo for some; I did not
  re-execute them (cost, and CI-only provenance). **REPORTED.**
* The repository's full pytest suite (~1,300 tests): my earlier attempt did not finish; outcome **UNVERIFIED**.

## 4. Reproducibility problems and missing items
1. No pinned lockfile found for the Bayesian branches (versions appear only in run manifests, e.g. Python 3.12.x, numpy 2.5.x, scipy 1.18.1 in Paper 3 notes).
2. Several results exist only as GitHub-Actions artifacts or as reports of runs (Paper 3 `20261208` archive was lost once, per its own status file).
3. Modular design contract (proper Gaussian prior, adaptive Gauss-Hermite) is specified for a logistic model with a **host-redshift H0 likelihood**; there is no
   finite-population (census) functional and no exact-enumeration reference in the existing code. That is the gap this project targets.
4. Undocumented assumptions to resolve in later phases: independence of validation and catalogue draws; ignorability of the validation design; stratum structure.
5. Prior audit items still open: ISS-001 (Experiment A), ISS-002 (wording), ISS-013 (21 unreviewed modified files, committed for preservation only), ISS-017 (full test suite).

## 5. Research gap (as supported by the repo evidence and my literature reading so far)
Existing repo work propagates uncertainty of *logistic coefficients* into an H0 grid posterior and studies frequentist finite-frame linearisation. It has no
(a) exact-enumeration comparison of plug-in / cut / full-joint posteriors, (b) closed-form finite-frame target, (c) statement of when cut equals joint.
Whether these gaps are *scientifically* novel is a Phase 7 question and is **not** settled here.
