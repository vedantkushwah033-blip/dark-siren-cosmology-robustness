# 35. Complete simulation research design (Agent C / Freebuff audit, 2026-12-28)

**Scope.** Audited computational workstream for the programme *Bayesian Modular
Calibration for Finite-Population Inference with Estimated Inclusion
Probabilities*. Base: detached worktree of `origin/research/bayesian-modular-calibration-phaseI-pagelevel-20261214`
at `5afeaa0d` (descendant of the historical reference commit `61e97a54`).
Nothing in `main`, the historical branches, `research/bayesian_modular_calibration/`
(gate7, gate8, verification, docs/01–23) or the earlier Paper 3 worktree was
modified. All files below live in the new folder
`research/bayesian_modular_calibration/computational_audit_20261228/`.

**Status vocabulary** (used consistently in 35–44):
- **AUDITED-VERIFIED**: checked in this audit by re-reading code/outputs or by an
  independent deterministic recomputation.
- **STORED-UNCHECKED**: exists in a stored JSON/document; not re-executed here.
- **PLANNED-DESIGN**: specified here, not executed.
- **BLOCKED**: cannot be executed or finalised without a missing input or an
  owner/other-agent decision.
- **REFUTED**: contradicted by documentary or numerical evidence.
- **UNRESOLVED**: no sufficient evidence either way.

## 1. Why this file is created now

The Master Research Mission names ten existing Agent C deliverables
(`35_COMPLETE_SIMULATION_RESEARCH_DESIGN.md` … `44_COMPUTATIONAL_RESEARCH_ASSESSMENT.md`).
A search of the workspace, the repository working trees, all local Git objects
and every `research/bayesian-modular-calibration-*` remote branch shows that
**none of these ten files existed before this audit**
(`results/audit_stored_outputs.json`, field `assigned_deliverables_preexisting`).
The same search shows none of the named Agent A/B deliverables
(`17_IDENTIFICATION_AND_IMPOSSIBILITY_RESULTS.md`, `18_ORIGINAL_THEOREMS_AND_PROOFS.md`,
`25_INDEPENDENT_PROOF_VERIFICATION.md`, `29_COMPLETE_PRIOR_ART_REVIEW.md`,
`31_THEOREM_LEVEL_NOVELTY_COMPARISON.md`, `55_MATHEMATICAL_FRAMEWORK_RECONSTRUCTION.md`).

The real prior computational corpus is:

| Component | Files | What it is | Execution class |
|---|---|---|---|
| Gate 7 | `gate7/` (8 scripts, 7 result files) | Known-stratum-size baseline: K=3 cells, N=1500, 3000-rep Monte Carlo (MC), exact enumeration of moments, Gaussian predictions, borderline replication, genuine superpopulation arm | MC + exact enumeration |
| Gate 8 | `gate8/` (8 scripts, 8 result files) | Unknown stratum sizes, unseen-total estimand; K=1 and small K=2 complete data-space enumeration; general-K identities; prior/coverage sensitivity; allocation variants | Deterministic exact / exact-numeric (no random numbers) |
| Phase 1–3 benchmark | `code/fp_modular/model.py`, `verification/` (2 scripts, 2 JSONs), `tests/test_fp_modular.py` | Independent-Bernoulli-validation count model; closed-form and quadrature posteriors; exploratory exact calibration grid | Deterministic; 14 tests |
| Track B diagnostic | `trackb_diagnostic/`, `trackb_toy/` | One-dataset cut-vs-joint diagnostic for the dark-siren H0 pseudo-model; three-sample Gaussian caricature | Deterministic; no confirmatory run |

Therefore 35–44 are written **from scratch as an audit and design**, not as
updates to files that existed. Where the mission attributes specific values or
theorems to deliverables that cannot be found, this is recorded explicitly.

## 2. What the existing computational design covers (C1 audit)

The required coverage list from the mission is checked item by item.

| Required design element | Existing coverage | Evidence | Gap |
|---|---|---|---|
| Independent Bernoulli validation | YES, in the old `fp_modular` model: `c~Bin(N,pi)`, `r~Bin(v,pi)` independent | docs/02; `verification/exact_calibration_results.json` (8 parameter points) | Only 8 exploratory points; priors Beta(2,3)/Gamma; no full coverage protocol; not linked to Gate 8 |
| Disjoint SRSWOR validation split (`validation_design.py`) | Code exists, reads as documented (SRSWOR from full parent, analysis catalogue excludes validation) | `src/dark_siren_robustness/validation_design.py`; docs/06, docs/08 | No calibration experiment, no target definition, no exact/MC study; BMC-014 is about this design vs old model |
| Same-frame SRSWOR validation with catalogue overlap (Gate 7/8) | YES; exact factorisation proved and enumerated | docs/16–21; `gate7/`, `gate8/` | This is the primary design but the overlap dependence is only studied in the known-size baseline and K=1/2 exact cases |
| Conditional hypergeometric sampling | YES: `a | (N,M,n) ~ Hypergeom(N,M,n)` and exact factorisation | docs/17 P2; docs/20 s2; `g8_ws_generalK_exact.py` (3,393 exact identities) | No general-K exact coverage beyond K=2 N=18; no random-n_k unconditional variance (K≥2) |
| Finite-population correction | PARTIAL: exact variance formulas (Gate 7 L1–L5), Theorem 4 frame proportion, `fp_modular` checks | docs/02 Thm 4; docs/16 s2; V8 debug | No FPC result for the disjoint split; realised-vs-expected target FPC difference only exact-checked for K=1 |
| Validation fractions f = n/N | PARTIAL: Gate 7 MC f∈{0.2,0.5}; Gate 8 exact f∈{0.05,…,0.9} at selected N | docs/16 s6 table; docs/18 s5; docs/21 s3 | No systematic f grid in one design; no f→0 or f→1 boundary; no MC at K≥3 over f |
| Estimated inclusion probabilities | YES in the bash cell model, logistic toy model, Track B | docs/16–21; docs/11 | No logistic-sieve coverage study; no comparison of estimated-π uncertainty with frequentist sandwich/Hajek intervals |
| Covariate-dependent inclusion | PARTIAL: Track B generator `p(z)=floor+(1-floor)/(1+exp((z-mid)/w))` and polynomial logistic working model; docs/11 | `generative_selection.py`; docs/11 | No systematic coverage study; Track B pilot 20 reps (SE≈0.10) is not calibration evidence; no same-frame logistic study |
| Outcome-dependent inclusion | ABSENT | — | No DGP, no identifiability result, no experiment |
| Positivity violations | ABSENT as a designed factor (only corners reached accidentally: theta=0.05, a=0) | docs/21 (theta=0.05: P(a<3)=0.417; P(a=0)=0.046) | No explicit design; no n_k=0 / a_k=0 / a≈n grid; no rule pre-registered for undefined plug-in |
| Model misspecification | PARTIAL: within-cell heterogeneity with unchanged means (Gate 7 K=3; Gate 8 exact K=1); constant-θ working model | docs/16 s6; docs/18 s6; docs/21 | No misspecification that biases the target (nonlinear target, selection weights, misspecified logistic degree); no proper-prior heterogeneity coverage |
| Unknown population counts | YES (Gate 8 Case II, K=1 exact) and Case I unknown N_k (K=2 N=18 exact) | docs/17–21; `gate8/` | No MC for K≥3 or N≳1000; no proper-prior expected-target posterior; no general-K non-degeneracy proof |
| Discrete posterior distributions | YES: negative-binomial / beta-negative-binomial count posteriors; integer equal-tailed intervals | `fp_modular/model.py`; docs/18 s4–5; docs/21 | Discreteness-induced over-coverage not characterised; quantile conventions need tests |
| Different population sizes | PARTIAL: N=6…600 exact; N=1500 MC | docs/16, 18, 20, 21 | No scaling study N∈{100,300,1000,3000} under one design; no N→∞ check of first-order coverage |
| Different asymptotic regimes | ABSENT except f=0.05, 0.5, 0.9 points | docs/16 s10; docs/18 s5 | No fixed-f vs f→0 distinction, no growing sieve K_n, no n_cat/n_val ratio study (Pompe alpha→0 regime) |
| K≥3 strata with unknown sizes | ABSENT (only K=3 known sizes MC; K=2 exact) | docs/16, 20 | Needs design |
| Proper priors on N (flat/Poisson/NB) | PARTIAL: exact prior-sensitivity and coverage K=1 for 5 priors; not for expected target, heterogeneity, K≥2 | docs/21 | Needs full coverage design and prior pre-registration |
| Competing estimators | PARTIAL: plug-in, cut, coherent joint, naive joint; Chapman point estimator bias/variance derived; frequentist interval not implemented | docs/18 s3, docs/20 s6 | No Chapman/Seber interval coverage, no Hajek/sandwich, no posterior bootstrap comparator in Gate 8 |
| Reproducible seeds/precision | PARTIAL: Gate 7 seeds in script; exact scripts use no RNG | `gate7/posterior_coverage.py`; docs/16 s10 | Gate 7 seed formula collides across `correct`/`misspec` (paired CRN, undocumented); no seed registry; no MCSE plan |
| Independent verification | PARTIAL: `fp_modular` has independent verifier and tests; gate8 has internal re-implementations | `verification/verify_independent.py`; `g8_ws_independent_checks.py`; audit results | Gate 7/8 scripts have no unit tests; Gate 7 production MC was never independently replicated; full repo test suite not complete (BMC-047) |

**Finding.** The existing design is strong as a deterministic finite-model core
(K=1/K=2 exact; exact moment identities; chance to check algebra in rational
arithmetic) but **far from a complete simulation design for the stated mission**.
The largest gaps are: (i) no MC validation of Gate 8 beyond exact small cases;
(ii) no logistic/sieve covariate-dependent study with a valid comparison;
(iii) no outcome-dependent-selection design or identifiability statement;
(iv) no explicit positivity/boundary grid; (v) no disjoint-split study;
(vi) no expected-target posterior/coverage; (vii) no pre-registered power/MCSE
plan; (viii) no independent Gate 7 replication.

## 3. Core specification that every experiment must fix first

A simulation protocol that does not state the following is not admissible.
These points correspond to unresolved choices in docs/15 s10 and docs/17 s7,
docs/18 s11, docs/19 s5.

1. **Validation design.** Three distinct designs must never be mixed:
   - **D-A Independent validation sample** (old `fp_modular`, docs/02):
     catalogue `c` and validation `(v,r)` independent; superpopulation form.
   - **D-B Same-frame SRSWOR with overlap** (Gate 7/8 primary):
     `S ⊂ U_N`, `|S|=n` SRSWOR independent of `R`; the catalogue is the retained
     set `C = {i: R_i=1}` and includes `S ∩ C`; observed `(n_k, a_k, b_k)`,
     with `a_k=|S ∩ C_k|`, `b_k=|C_k \ S|`, `M_k=a_k+b_k`. The overlap is
     `Hypergeom(N_k,M_k,n_k)` conditional on `(N_k,M_k)`, whatever the retention
     probabilities (docs/20 s2).
   - **D-C Disjoint SRSWOR split** (`validation_design.py`): `S` SRSWOR from
     the parent frame; validation is removed from the analysis catalogue
     (`analysis = {retained} ∩ (U_N \ S)`). The target must be named explicitly:
     full-frame total (includes validation units) or analysis-frame total (excludes
     them). No existing derivation covers this design.
   - **D-D Independent validation frame** (repository Bayesian Track B pipeline):
     a separately seeded frame of 4,000 objects and SRS `n_validation`; this is
     approximately D-A, not D-B/D-C.

2. **Estimand.** At least: realised unseen total `U = N-M`; expected unseen total
   `N(1-θ)`; stratum unseen `U_k`; realised retained fraction `Rbar_N=M/N`; expected
   retained fraction `pbar_N`; finite-population mean of a bounded outcome;
   module-2 pseudo-true parameter. Realised and expected targets have different
   variances (Gate 7 L1–L4; Gate 8 V3); they must be reported separately.

3. **Probability space.** Design-based (over `S,R | fixed p/N`), superpopulation
   (also over `p_i` or `N_k`), Bayesian posterior (given data under the working
   model). Coverage is always one of: fixed-population repeated sampling; averaged
   over a superpopulation; conditional on the realised catalogue; coverage of a
   pseudo-true value (docs/15 K1–K4).

4. **Procedures.** Cut (allocation B for K≥2, with A/C ablations; and the plain
   validation-only θ update for K=1), coherent joint (exact likelihood (L)),
   naive joint (independent product, double counts the overlap), plug-in
   (`θhat=(a+1)/(n+2)` primary; MLE secondary), and where relevant: Chapman/Seber
   interval, Hajek/sandwich interval, posterior bootstrap. Definitions must be
   frozen before data generation.

5. **Interval rule.** Equal-tailed 95% interval on the integer target (exact
   quantile convention fixed: smallest `u` with CDF ≥ 0.025, smallest with CDF ≥
   0.975; report both boundaries); for continuous targets, equal-tailed Beta or
   asymptotic interval as specified. One level is primary (0.95); secondary levels
   0.90/0.99 only if declared.

6. **Improper/undefined data rule.** Pre-specify prior (flat on N only with an
   explicit rule for `a<3`, or a proper prior). An improper posterior, undefined
   plug-in (`a=0` or `n_k=0`) or non-converged numerical computation is a separate
   outcome category and reported twice (as miss and as cover) — never silently
   dropped. Stored Gate 8 already shows why: at θ=0.1, P(a<3)=0.053; at θ=0.05,
   0.417; the flat-N joint at `a=0` is improper (docs/21 s1, s3).

7. **Replication/precision.** Exact enumeration whenever the complete data space
   is enumerable; otherwise MC with a stated MCSE target and paired seeds across
   procedures (see 41).

## 4. Experimental architecture (E0–E11)

Detailed arm-level definitions are in `36_FACTORIAL_EXPERIMENT_MATRIX.csv`.
Each experiment maps to a theorem or claim in `42_THEOREM_TO_EXPERIMENT_TRACEABILITY.md`.

| ID | Name | Question | Mode | Status before this audit |
|---|---|---|---|---|
| E0 | Evidence-consistency audit | Do stored outputs match documents? Are 0.9669/0.6745/0.8342 attributable? | Deterministic | **Executed in this audit** (see 44; `results/audit_stored_outputs.json`, `results/diagnose_coverage_discrepancy.json`) |
| E1 | Gate 7 baseline replication | Are Gate 7 coverages reproducible with an independent implementation and exact posterior quantiles? | MC | Prior: 3000 reps single implementation; not replicated. Planned with exact quantiles and 20,000 reps |
| E2 | Gate 8 K=1 exact/MC bridge | Validate exact K=1 coverage by an independent data-space implementation and MC bridge; extend grid | Exact + MC | Exact partial (5 configs × 5 priors); planned extension |
| E3 | Gate 8 K≥2 unknown sizes | Coverage/width of coherent joint, cut B/C/A, naive, plug-in for K=2,3,5; random `n_k`; zero `n_k` | Exact small + MC | Only K=2 N=18 exact; no K≥3 |
| E4 | Misspecification and heterogeneity | When does heterogeneity preserve coverage (flat prior, realised target) and when does it break it (proper priors, expected target, biased weights)? | Exact + MC | Only exact K=1 flat-prior heterogeneity table; proper-prior arm missing |
| E5 | Covariate/sieve logistic selection | Coverage of cut/joint/plug-in for polynomial logistic working models, same-frame vs independent validation, fixed vs growing sieve | MC | Only 20-rep Track B pilot; no design |
| E6 | Outcome-dependent selection | Is the finite-population target identified when retention depends on Y, and what coverage is achievable? | Deterministic + MC | Absent |
| E7 | Positivity and boundary stress | Rare inclusion, `a=0`, `n_k=0`, `a≈n`, f→0/1, equal/unequal strata | Exact + MC | Absent as a designed grid |
| E8 | Independent Bernoulli validation | Full exact frequentist/Bayesian coverage grid for the `fp_modular` model; FPC Theorem 4 | Exact | Exploratory 8 points + 14 tests; planned full grid |
| E9 | Disjoint SRSWOR split | Exact and MC behaviour under D-C vs D-B; target definition; FPC | Exact + MC | Absent |
| E10 | Dark-siren Track B pre-registration | Pre-registered test of three-source variance conjecture and cut-vs-joint; only after Pompe assumptions verified | MC (deferred) | 1-dataset diagnostic only; 20-rep pilot; not confirmatory |
| E11 | Numerical accuracy and software benchmark | Cross-implementation agreement, quadrature/grid tail control, RNG streams, unit tests; full test suite | Deterministic | Partial (`fp_modular` checks; gate7/8 no unit tests; BMC-047 open) |

## 5. Pre-registration and reporting rules

- Every arm in `36_…csv` is registered with estimand, procedure, metric and
  falsification condition before execution. No arm is added or dropped after
  seeing results.
- Every cell reports: number of simulated/exact data points, MCSE or exactness,
  coverage with a 95% CI (Wilson for MC), mean interval width, bias of point
  estimator if relevant, rate of undefined/improper outcomes (both as miss and
  cover), seed(s), code hash, runtime.
- A "success" (coverage within 0.01 of nominal) is not proof of validity; it is
  evidence against gross miscalibration. A failure is reported in full.
- No tuning of prior, DGP or interval after observing coverage. Any exploratory
  arm is labelled exploratory and excluded from confirmatory claims.
- Results from different validation designs (D-A…D-D) are never pooled.
- The mission requires that no large-scale simulations start without explicit
  owner permission. Status: **not granted** (see 44, 45).

## 6. Gate dependencies

| Gate | Required before E1–E11 execution | Current state |
|---|---|---|
| G2 model | One validation design, target, module allocation, prior rule fixed | Open (docs/15 s10, docs/17 s7, docs/18 s11) |
| G3 literature | Rivest–Yauck, Darroch, Chapman, Huggins, Alho and Pompe read at theorem level | Open (docs/22; BMC-046) |
| G4 mathematical | Kilo's theorem statements/proofs supplied; expected target derivation; unconditional variance; BMC-014/024 resolved | Open (other-agent deliverables absent) |
| G5 originality | At least one defensible non-classical contribution or formal NO-GO | Open; docs/12/22 currently NO-GO |
| G6 experimental readiness | This design + 36–43 reviewed by the other agents and owner | This audit delivers the design; review pending |

Until these close, only deterministic E0/E2.1/E3.1/E7.2/E8/E11 may run (and only
with owner awareness). Monte Carlo arms E1/E2.2/E3.2/E4/E5/E6/E7.1/E9/E10 remain
**NO-GO**.

## 7. Limitations of this design

- It is designed from the files actually present (Gate 7/8, `fp_modular`,
  Track B code). If Agent A/B hold different theorem statements under the names
  in the mission, the traceability matrix must be updated.
- The K=1/K=2 exact core uses the constant-θ-within-stratum model; the logistic
  models have no exact closed forms, so all statements there will be MC-based.
- No cost model exists for the logistic or dark-siren arms; 41 gives tiers, not
  measured runtimes for E5/E10.
- The design protects against overclaiming: it includes explicit failure arms
  and pre-specified improper-data handling.
