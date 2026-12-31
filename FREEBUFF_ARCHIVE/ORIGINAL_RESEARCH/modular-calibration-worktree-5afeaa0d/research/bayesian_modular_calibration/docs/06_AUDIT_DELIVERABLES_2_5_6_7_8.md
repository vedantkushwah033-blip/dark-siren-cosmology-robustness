> **Erratum (2026-12-13):** the "KEY FINDING" below applies to `validation_design.py` and the frequentist benchmark module only. The Bayesian inclusion pipeline generates validation data from an independently seeded frame; see docs/08 section 1.

# Phase 1-3 audit: genealogy, compatibility, decisions, readiness, next steps (2026-12-13)

Supplements docs/01-05. Method: `git log`, `merge-base --is-ancestor`, `git ls-tree` against `origin/research/*` (read-only); one new test run (below).
Everything here is a statement about the repository as read; nothing was modified on any existing branch.

## D2. Genealogy (computed ancestry, not inferred from names)

Branch tips and size relative to `origin/main` (commits ahead / files at tip):

| Branch | Tip date | Ahead | Files | Ancestry result |
|---|---|---|---|---|
| inclusion-posterior-modular-design | 2026-11-08 | 875 | 513 | ancestor of the 3 inclusion branches below and of the quadrature prototype |
| inclusion-posterior-quadrature-prototype | 2026-11-08 | 1084 | 540 | descendant of modular-design |
| inclusion-posterior-mode-refinement-20261114 | 2026-11-14 | 1266 | 575 | descendant of both above |
| strict-inclusion-posterior-mode-20261120 | 2026-11-21 | 1643 | 665 | descendant of both above (mode-refinement is NOT a git ancestor of it) |
| fpc-research-checkpoint-20261130 | 2026-12-03 | 111 | 713 | ancestor of paper2 |
| paper2-finite-validation-uncertainty-20261205 | 2026-12-06 | 354 | 1259 | descendant of fpc checkpoint only |
| linear-finite-population-bootstrap | 2026-11-02 | 1301 | 624 | no ancestry link to the others in this set |
| paper3-bayesian-missing-galaxies-20261205 | 2026-12-06 | 72 | 436 | no ancestry link to the others in this set |

Reading: two lines of descent. (1) Bayesian inclusion posterior: design (8 Nov) -> quadrature prototype -> mode refinement / strict mode (Nov). (2) Finite-validation / FPC (frequentist): fpc checkpoint -> paper2. The bootstrap and Paper 3 branches are separate directions.
Caveat: "ahead of main" counts are large because main is far behind; they say nothing about quality. The modular-design tip has **no** `inclusion_posterior.py` (design only); the module first appears on the quadrature prototype.
Whether modules were *modified* between branches (as opposed to present) was not diffed file by file: **UNVERIFIED**.

## New test evidence (this session)
Branch `strict-inclusion-posterior-mode-20261120` tip, 7 test files (`test_inclusion_posterior`, `_shared_inclusion_likelihood`, `_inclusion_posterior_calibration`, `_validation_design`, `_estimated_inclusion`, `_h0_posterior`, `_inclusion_diagnostics`): **73 passed in 1.87 s** (worktree in scratch directory, since removed). Passing unit tests show the code behaves as its tests say, not that it is calibrated. `test_inclusion_posterior_calibration.py` was not read for scope; whether it is a smoke test or a confirmatory study is **UNVERIFIED**.

## KEY FINDING: validation design in the code differs from my Phase 2 model
`validation_design.py` (strict-mode tip): validation objects are an SRSWOR (`rng.choice(..., replace=False)`) of size n_validation from the **parent frame**; the analysis catalogue is the parent frame **minus** the validation objects (asserted disjoint). Hence validation and analysis catalogue are **dependent** (a without-replacement split), and the validation frame is the same finite population as the target.
My Phase 2-3 model (docs/02) assumes validation r ~ Bin(v, pi) **independent** of the catalogue counts. These coincide only approximately (negligible when v is small relative to the parent frame); the finite-frame split changes the joint law, and the cut-equals-joint theorem was proved only for the independent case. Option 2/1 hybrid of the brief's list (disjoint draw from the same parent frame); not option 3 (separately generated population), which is what my model effectively represents. **No claim from docs/02 transfers to the existing code's design without a new derivation.** Logged as BMC-014.

## D5. Compatibility matrix

| Component | Existing target | Existing assumptions | Compatible with proposed project? | Required changes |
|---|---|---|---|---|
| Inclusion-posterior branches (logistic, quadrature) | posterior of inclusion coefficients theta, propagated to H0 | logistic link, Gaussian prior, disjoint SRSWOR validation, host-redshift H0 likelihood | Compatible with explicit modifications | Replace H0 target by a finite-population functional; define Y_i, covariates and the census target; the posterior of theta is reusable |
| Modular H0 propagation (`shared_inclusion_likelihood`) | H0 grid posterior | cut-style marginalisation over theta | Conceptually related but mathematically distinct | Target is H0, not a population functional; it is evidence the cut idea exists in the repo, not for the proposed estimand |
| Paper 2 finite-validation (frequentist) | variance/FPC of estimated-weight estimators | fixed frame, 1-n/M rule, SRSWOR validation | Conceptually related but mathematically distinct | Frequentist coverage is a benchmark, not a substitute for Bayesian calibration; its disjoint design is the one my model must be extended to |
| Linear FP bootstrap | finite-population mean (linear) | bootstrap resampling design | Insufficient evidence | Estimand and design not audited in detail; compare only after reading |
| FPC checkpoint | FPC rule and Experiment A | Experiment A not reproducible | Compatible with explicit modifications (rule only) | Cite only the algebraic rule; never Experiment A |
| Paper 3 shared-latent missing galaxies | Poisson-process completeness, H0 | different latent structure | Conceptually related but mathematically distinct | Do not merge without a compatibility proof |
| New `fp_modular` (this work) | finite count u of uncatalogued objects (toy) | independent validation, Beta/Gamma priors, Bernoulli selection | Compatible only as a toy | Re-derive for the disjoint validation split; extend to covariates and ratio/mean functionals |

Answer to the integration question: **not yet, without changing assumptions.** The pieces share a theme but have different estimands (H0, variance of an estimator, a count) and the validation designs differ. A unified project requires deciding items 1-3 below.

## D6. Decisions needing your approval
1. **Validation design**: independent sample (my model), or the existing disjoint SRSWOR split of the parent frame? The latter is what the code does; the theory must then be redone (hypergeometric-type dependence).
2. **Estimand**: finite count of unseen objects (toy), finite-population mean/total of an outcome Y, or a ratio? The repo has no outcome Y beyond the retention label.
3. **Model scope**: keep the conjugate toy as an exact benchmark, or move to the logistic model of the existing branches (no closed form; quadrature reference)?
4. Whether to correct the "frozen Experiment A" wording in earlier deliverables (ISS-002); not changed without your approval.
5. Whether Phase 7 (literature) should start before 1-3 are settled. (Recommendation: yes, it does not depend on them.)

## D7. Readiness (overall: **PARTIALLY RECOVERABLE**, with a MATHEMATICALLY COHERENT BUT INCOMPLETE toy core)

| Area | Status | Evidence | Missing work |
|---|---|---|---|
| Existing project recovery | Partial | 8 priority branches inventoried and ancestry computed; sample of 223 branches | file-level diffs, remaining ~41 modules |
| Estimand definition | Incomplete | repo targets H0 and estimator variance; none is a finite-population mean/total | researcher decision (D6.2) |
| Sampling design | Inconsistent | code: disjoint SRSWOR split; my model: independent | decision D6.1, new derivation |
| Bayesian model | Toy only | docs/02 | covariates, outcome, H0 link |
| Posterior factorization | Defined for toy | Thm 1-2 | disjoint-split version |
| Mathematical theory | Elementary, proved for toy | Props/Thms 1-6; independent script 11/11, 14 tests, 4/4 mutants | external review; frequentist-coverage theory |
| Numerical implementation | Verified for toy and one d=1 logistic dataset | 1e-15 to 1e-10 agreement; 73 + 34 + 13 existing tests passed | d>1, prior sensitivity |
| Calibration evidence | Exploratory only | exact enumeration at 8 points | confirmatory plan, K>1, competitors |
| Reproducibility | Weak | no lockfile; CI-only artifacts; Experiment A lost; full suite never finished | pins, full suite run |
| Research coherence | Not yet | three estimands, two validation designs | decisions D6.1-3 |

## D8. Next steps in dependency order
1. You decide D6.1-D6.3.
2. Derive the posterior structure for the chosen validation design (if disjoint split: joint law of catalogue and validation counts) and re-verify with the independent script.
3. Full-text literature pass (Phase 7) in parallel; it decides novelty.
4. Full diff of inclusion modules across branches; run the repo's complete test suite with a time budget.
5. Only then a pre-registered confirmatory plan.

PHASES 1-3 AUDIT COMPLETE - AWAITING RESEARCHER APPROVAL.
