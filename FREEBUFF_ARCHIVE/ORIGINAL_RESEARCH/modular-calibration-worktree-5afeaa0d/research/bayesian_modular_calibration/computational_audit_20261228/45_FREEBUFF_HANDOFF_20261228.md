# 45. Handoff — Freebuff (Agent C) to Kilo, Claude and the owner (2026-12-28)

**Scope of this handoff.** Agent C (computational research design, experimental
architecture, numerical validation). Base: detached worktree of
`origin/research/bayesian-modular-calibration-phaseI-pagelevel-20261214` at
`5afeaa0d`. Nothing in `main`, historical branches, or existing Gate 7/8 files
was changed. New files are under
`research/bayesian_modular_calibration/computational_audit_20261228/`.

**What I actually inspected.** Docs 02, 03, 04, 05, 06, 08, 09, 11, 12, 13, 15
(Gate 6), 16, 17, 18, 19, 20, 21, 22, 23; `code/fp_modular/model.py`;
`gate7/*.py` (exact_enumeration, posterior_coverage, superpop_arm,
analyze_predictions); `gate8/*.py` (derivations_verification,
heterogeneity_exact, boundary_and_identifiability, ws_priors_coverage,
ws_generalK_exact, ws_independent_checks); `src/dark_siren_robustness/generative_selection.py`,
`validation_design.py`; all stored JSONs in gate7/gate8/verification; tests
`test_fp_modular.py`; Git branch lists and object search. I did **not** inspect
the missing Agent A/B deliverables (they were not present) and did not re-run
Gate 7 MC or the full repository test suite.

## 1. Findings

1. The mission's named deliverables **35–44 did not exist**; I created them. The
   named Agent B/A files (`17`–`25`, `29`–`33`, `55`–`56`) are also absent from
   this repository/workspace/branch history.
2. The actual computational corpus is Gate 7 (K=3 known-size MC, 3000 reps) plus
   Gate 8 (K=1/K=2 exact enumeration, no MC) plus old `fp_modular` verification.
   It is internally consistent and reproducible at its anchor points, but covers
   only a small part of the mission's factor list (35 §2).
3. Gate 7 stored values match docs/16 to <0.001; the first-order limit 0.8342 is
   reproduced to 16 digits. Gate 8 anchor values reproduce independently to
   ≤4.3e-5 (plug-in) and cut `0.953347` at (300,60,0.5).
4. **0.6745 is not a same-design discrepancy:** it equals
   `verification/exact_calibration_results.json`, `frequentist_coverage[2].plugin`
   = 0.6744786 at `N=60, pi=0.6, v=10`, Beta(2,3), model D-A (independent
   validation). 0.8342 is Gate 7 D-B (same-frame SRSWOR, K=3, f=0.5, target
   Rbar). First-order implied f: 0.2517 vs 0.49994. **0.9669** is not in any
   stored file; nearest stored cut values are 0.9628 (same D-A row as 0.6745),
   0.9668 (D-B N=100,n=90,theta=0.5, whose plug-in is 0.9565), and 0.967 (D-B
   conditional a≥3, plug-in 0.6317).
5. Gate 7 seed formula `int(1e4*f)+len(spec)*7+len(mode)` gives the same seed for
   `correct` and `misspec` at each f (2054, 5054): paired common random numbers,
   undocumented. Gate 7/8 scripts have no unit tests. BMC-047 (full test suite)
   remains open.
6. Three validation designs are conflated in earlier notes: D-A independent
   sample (old `fp_modular`), D-B same-frame SRSWOR with overlap (Gate 7/8),
   D-C disjoint split (`validation_design.py`), plus D-D independent frame
   (Track B Bayesian pipeline). Results do not transfer between them.

## 2. Exact evidence

- Audit outputs: `results/audit_stored_outputs.json`,
  `results/audit_stored_outputs_stdout.txt`:
  Gate 7 doc-vs-stored table; seed list/collision; Gate 8 matches; general-K
  identities; search hits for 0.9669/0.6745/0.8342; assignment-absence flags.
- Coverage diagnostic: `results/diagnose_coverage_discrepancy.json`:
  implied f; exact plug-in grid N=300, f={0.2,0.25,0.3,0.5}, theta={0.5,0.1};
  exact cut at f=0.2 (0.953347) and f=0.25 (0.950945); provenance block.
- Existing verification: `verification/verification_results.json`;
  `verification/exact_calibration_results.json`;
  `gate7/*.json`; `gate8/*.json`.
- Deliverables: 35 (design), 36 (33-row experimental matrix),
  37 (DGPs A–G), 38 (coverage protocol + discrepancy resolution),
  39 (adversarial tests), 40 (numerical benchmarks), 41 (precision/budget),
  42 (traceability MD+CSV), 43 (independent validation), 44 (assessment).
- Manifest: `results/MANIFEST_SHA256.csv` (new deliverables + hashed historical
  evidence).

## 3. Unresolved questions (with section references)

| Question | Evidence location | Resolve by |
|---|---|---|
| Where does 0.9669 come from? | 38 §4; 44 U1 | Claimant supplies code/DGP/run, or withdraw |
| Does 0.9669 belong with 0.6745 in any one config? | 38 §4; 44 §2.3 | No stored config pairs them; supply source |
| Is the primary design D-A, D-B, D-C or D-D? | 35 §3; 37 | Owner decision (G2) |
| Is target U, N(1−θ), or finite-population mean? | 35 §3; 42 | Owner decision + Kilo derivation |
| Which prior on N and improper-data rule? | 35 §3; 39 B/C | Owner + Kilo |
| Expected-target posterior/coverage | 42 TR-022; 44 U2 | Kilo derivation |
| Random-n_k variance K≥2 | 42 TR-030; 44 U3 | Kilo derivation |
| Proper-prior heterogeneity; boundary a≈n | 44 U5 | Kilo + exact checks |
| Disjoint-split likelihood/target | 42 TR-034; 44 U6 | Kilo derivation |
| Outcome-dependent identifiability | 42 TR-034; 44 U8 | Kilo witness/model |
| Dark-siren three-source conjecture | 44 U9; 42 TR-033 | Proof + Pompe audit + owner |
| "Theorems 18.1 and 18.2" content | 42 §0; 44 U10 | Kilo supplies files |
| BMC-047 full suite | 43 §6; 44 U11 | Owner authorisation |
| Grid-vs-closed-form 5.2e-6 error | 44 U12 | Higher-resolution check |

## 4. Contradictions with previous work (documented, not silently resolved)

1. **0.6745 vs 0.8342**: resolved as a design mismatch (D-A row vs Gate 7 D-B
   f=0.5 limit). Do not repeat the comparison as a discrepancy.
2. **0.9669**: not supported by any stored value; near-matches belong to
   different configurations/targets. Remain unresolved.
3. **Docs/18 coverage vs docs/21 coverage**: docs/18 conditioned on `a>=3` in
   several rows and reported conditional values; docs/21 complete-data-space
   coverage supersedes it (docs/19 says so). Use docs/21 marginal values; report
   `P(a<3)` and improper states. My audit reproduced both numbers.
4. **BMC-014 (docs/06) vs BMC-016 (docs/08)**: "the code uses a disjoint split"
   was true only of the frequentist benchmark module; the Bayesian pipeline uses
   an independent validation frame. D-C remains unstudied, D-B is the Gate 7/8
   model, D-A the old toy.
5. **Track B cut** (docs/08/09 vs docs/11): coded H0 posterior is joint-type,
   not cut (BMC-024). Do not run "cut" comparisons against the old code without
   fixing the code or using a separate cut implementation.
6. **Gate 7 "superpop" rows**: uninformative (fixed pbar); use `superpop_arm.py`
   instead (docs/16 s7, stored).
7. **Flat prior on N**: joint/naive improper at a=0; docs/18 table conditioned on
   a>=3, docs/21 complete-space. Any simulation must pre-specify proper prior
   or improper handling.

## 5. Implications for the other workstreams

- **For Kilo (math)**: the computational pipeline is ready to test only after
  the missing theorem statements, target/design choices, and derivations above
  are supplied. In particular, exact K=1/D-A anchors work now; K≥2, expected
  target, logistic/sieve, disjoint split and outcome-dependent arms cannot be
  claimed as tests of theorems that do not exist. Confirm or reject 0.9669 and
  the 0.6745/0.8342 provenance.
- **For Claude (literature/originality)**: the strongest remaining empirical
  novelty questions are (i) cut vs joint under same-frame SRSWOR overlap with
  estimated inclusion probabilities and finite-population target; (ii)
  allocation-B non-ancillarity of stratum counts; (iii) exact finite-sample
  coverage tables vs existing capture-recapture literature (Rivest & Yauck,
  Darroch, Chapman, Huggins, Alho); (iv) flat-prior heterogeneity invariance.
  Please say which of these is already established. If all are corollaries, the
  honest paper type is an exact benchmark/method note at best, and NO-GO for an
  original-theory paper remains.
- **For owner**: decisions D1–D7/C1–C9 are on the critical path. No Monte Carlo
  run is authorised. Tier 0 deterministic exact computations (1–3 CPU-hours)
  can start after decisions; Tier 1 (3–6 CPU-hours) needs explicit approval.

## 6. Decisions required

1. Owner: primary validation design; primary target; prior; improper/undefined
   rule; allocation B vs ablations; Case I vs II; scope of outcome-dependent and
   disjoint-split arms; tier authorisation; BMC-047 repair.
2. Kilo: theorem statements/assumptions for "Theorems 18.1/18.2" and files
   17–25; derivations of U2–U6, U8; confirm/withdraw numbers; answer on
   validation design equivalence.
3. Claude: full-text prior-art verdict on the four candidate contributions and
   on the new design elements; update publication strategy for current NO-GO.

**End of handoff.** No agreement from other agents is assumed; this document is
a request for evidence and decisions, not a report of consensus.
