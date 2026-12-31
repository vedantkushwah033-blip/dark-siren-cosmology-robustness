# Phase 1-3 completion assessment (2026-12-12)

**Verdict: Phases 2 and 3 are complete for the stated *simplified model*; Phase 1 is complete only as a *sampled* audit. Nothing here is confirmatory, and originality is not established.**

| Requirement | Evidence | Status |
|---|---|---|
| P1 inventory of branches/files/derivations | docs/01 (sample: 6 branches listed, ~8 docs read, 2 branches tested) | PARTIAL: not all 223 branches or ~41 modules |
| P1 identify Bayesian implementations | docs/01 section 2 | DONE (sample) |
| P1 verify derivations/results | existing quadrature posterior re-derived by independent grid (4.9e-11 / 1.5e-10; one dataset); 34 + 13 existing tests executed | PARTIAL |
| P1 reproduce existing results | Paper 2/3 archives and Experiment A not re-executed; Experiment A impossible | NOT DONE / BLOCKED |
| P1 classified report + gaps | docs/01, docs/04 | DONE |
| P2 model, sampling, validation likelihood | docs/02 sections 1-2 | DONE (single stratum, Bernoulli selection) |
| P2 plug-in, cut, joint | docs/02 section 2, Theorem 1 | DONE |
| P2 uncertainty expressions, FPC | Thm 3, 4, Prop 5 | DONE |
| P2 identifiability, regularity | docs/02 section 4 | DONE (for this model) |
| P2 theorems with complete proofs | Prop 1, Thms 1-4, Props 5-6 proved in docs/02; checks V1-V10 | DONE; **independent checking is numerical + my own re-derivation, not external review** |
| P3 three implementations, deterministic integration | `code/fp_modular/model.py` (closed form + Gauss-Jacobi) | DONE |
| P3 independent verification scripts | `verification/verify_independent.py`, 11 checks, ALL PASSED | DONE |
| P3 accuracy / convergence / stability | errors 1e-15 to 1e-6; truncation reporting; heavy-tail boundary | DONE for this model |
| P3 automated tests | 14 tests pass; 4/4 deliberate mutants detected | DONE |
| P3 reproducibility documentation | docs/03 | DONE |
| Updated issues register | docs/04_ISSUES_REGISTER.csv (13 items) | DONE |

## Exploratory exact results (FPC-BMC-EXACT-001; deterministic, *not* confirmatory)
Bayesian (prior-predictive) coverage of the 95% interval for u: joint 0.9595, 0.9595, 0.9646; cut 0.9582, 0.9590, 0.9645; plug-in 0.7562, 0.8771, 0.7669
(priors Beta(2,3) with Gamma(2,0.05); v = 10, 40; and Gamma(0.5,0.01), v = 10). Frequentist coverage at fixed (N, pi), scale-invariant prior, cut: 0.973, 0.953, 0.963, 0.956, 0.958; plug-in: 0.685, 0.812, 0.674, 0.826, 0.623
(N,pi,v) = (60,.3,10), (60,.3,40), (60,.6,10), (60,.6,40), (200,.3,40). Reading: in this model the cut posterior tracks the joint closely and the plug-in interval badly under-covers.
This is a calculation at 8 parameter points in a toy model; it supports no general claim.

## What this does NOT show
* No result for the logistic/covariate model, a continuous-outcome or ratio functional, or any H0 likelihood.
* No theorem on frequentist coverage of the cut posterior; no comparison against competing methods (Morikawa et al., Pompe et al.) has been run.
* The mathematical review is mine; a statistician has not checked it.

## Correction to the Phase 7/8 premise
The next task text says Phases 4-6 are completed and verified. They have not been given to me or done, and no confirmatory simulation, real-data analysis or manuscript exists. Phase 7 (full-text literature) can be started independently; **Phase 8 must not proceed**: the novelty assessment is unresolved, the model is a toy, and there is no confirmatory evidence or real-data application.
