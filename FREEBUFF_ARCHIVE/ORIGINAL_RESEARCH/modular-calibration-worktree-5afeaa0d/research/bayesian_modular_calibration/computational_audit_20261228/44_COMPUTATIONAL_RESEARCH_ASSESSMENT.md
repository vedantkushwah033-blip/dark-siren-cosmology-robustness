# 44. Computational research assessment (Agent C / Freebuff, 2026-12-28)

## 1. Executive verdict

**Computational workstream verdict: NOT READY for confirmatory simulation or a
methods paper. CONDITIONAL GO only for deterministic exact-enumeration work
after the mathematical/literature gates close, and NO-GO for Monte Carlo until
the owner explicitly authorises it.**

Reasons, in order of severity:
1. The mission's assigned deliverables 35–44 (and the named Agent A/B
   deliverables 17–25, 29–33, 55–56) **do not exist** in the repository,
   workspace or Git objects inspected. This audit created 35–44 as new files.
2. The existing computational corpus is a **narrow, well-executed deterministic
   core** (Gate 7 known-size K=3 MC; Gate 8 K=1/K=2 exact enumeration; old
   independent-validation toy checks) — not a complete experimental programme.
   Most factors required by the mission (covariate-dependent selection at
   scale, outcome-dependent selection, positivity design, disjoint split,
   K≥3 unknown sizes, expected target, proper-prior heterogeneity, expected
   coverage) are **absent or only partially covered**.
3. The reported coverage discrepancy (0.6745 vs 0.8342) is **resolved as a
   model/design mismatch**, not as a failure of the Gate 7/8 limit. The
   reported cut value 0.9669 is not present in any stored file and its
   provenance remains unresolved.
4. No theorem from Kilo's named deliverables is available to trace; existing
   programme documents themselves report **NO-GO on originality** (docs/12,
   docs/22) and **NO-GO for confirmatory MC** (docs/19).

## 2. Classification of computational work

### 2.1 Independently verified in this audit (AUDITED-VERIFIED)

| Item | Evidence | Result |
|---|---|---|
| All 34 selected historical evidence files exist and parse | `results/audit_stored_outputs.json` | 34/34 exist; all JSON parse |
| Gate 7 stored table vs docs/16 | same | All 24 quoted coverage values match stored within <0.001 (rounding only) |
| Gate 7 MC settings | `posterior_coverage.py`; JSON | N=1500, K=3, 3000 reps × 6 rows, D=1000 posterior draws |
| Gate 7 first-order plug-in limit 0.8342 | `prediction_vs_simulation.json` | Reproduces `2Φ(1.96√0.5)−1` to 16 digits; simulated 0.8407 (MCSE 0.00668, z=0.96) |
| Gate 8 stored exact coverage vs docs/18, 21 | audit JSON | Four anchor rows match to ≤5e-5 |
| Independent recomputation of Gate 8 K=1 plug-in and cut coverage | `results/diagnose_coverage_discrepancy.json` | Plug-in at 7 configs matches stored to ≤4.3e-5; cut at (300,60,0.5) 0.953347 vs 0.9533; cut at (300,75,0.5) 0.950945 |
| Gate 8 exact identities | audit JSON | V1 all exact; V2 all exact; 3,393 factorisation identities exact; V4 Corr² exact |
| Gate 8 independent grid-vs-closed-form and Bayes identity | `g8_ws_independent_checks_results.json` | max rel diff 5.16e-6; Bayes coverage 0.98055 ≥ 0.95; prior-predictive mass 0.97966 (truncated Nmax=80) |
| `fp_modular` automated tests | rerun this audit | 14 passed in 15.08 s |
| `verify_independent.py` | rerun this audit | all V1–V10 checks pass; errors ~1e-15/1e-16 |
| Provenance of plug-in 0.6745 | audit + diagnostic | It is `verification/exact_calibration_results.json` `frequentist_coverage[2].plugin` = 0.6744786 at `N=60, pi=0.6, v=10`, prior Beta(2,3), model D-A (independent validation) |
| 0.9669 absence | audit JSON | No exact or rounded occurrence in any stored JSON/text; nearest stored: 0.9668 (Gate 8 cut at N=100,n=90,theta=0.5) and 0.967 (cut at N=300,n=60,theta=0.1 conditional a≥3) |
| Seed formula issue | code read + audit | `int(1e4 f)+len(spec)*7+len(mode)` gives same seed 2054/5054 for correct and misspec: paired common random numbers, undocumented |
| Track B DGP and validation design | code read | Independent validation frame; retention logistic floor; events sampled with replacement from parent, detected if d≥threshold; conditional independence given U |

### 2.2 Stored but not independently re-executed (STORED-UNCHECKED)

- Gate 7 MC table itself (3000 reps; single implementation; only 2 borderline
  cells replicated by author, z=−1.61 and +1.68). **Not independently replicated
  here.**
- Gate 8 K=2 exact coverage table (N=18) — read only; not recomputed here.
- Gate 8 prior sensitivity and Bayes-coverage checks beyond the audited rows.
- Old `exact_calibration_exploratory.py` run (wall 431 s) — JSON inspected;
  not rerun.
- Track B one-dataset diagnostic (TV of theta weights 0.117) and 20-replicate
  engineering pilot — not rerun; the pilot has SE≈0.10 and is not calibration
  evidence.
- Full repository test suite (1089 passed, 1 failed at 1065.9 s, stopped) —
  not rerun; BMC-047 open.

### 2.3 Refuted or corrected by this audit

1. **"Plug-in 0.6745 differs from its theoretical limit 0.8342."** As a
   same-experiment discrepancy this is REFUTED: 0.6745 belongs to DGP-A
   (independent Bernoulli validation, N=60, pi=0.6, v=10, Beta(2,3) prior);
   0.8342 belongs to DGP-B Gate 7 (same-frame SRSWOR, K=3, f=0.5, plug-in for
   Rbar). Under the first-order formula, 0.6745 implies f=0.2517 and 0.8342
   implies f=0.49994. At f=0.25, N=300, theta=0.5 the exact D-B values are
   plug-in 0.6841 and cut 0.9509 — neither is 0.6745 nor 0.9669. The old D-A
   row's own first-order ratio is W/V=0.1749 (predicted 0.588), close in order
   to its exact finite-sample 0.6745 and far from 0.8342. The comparison is a
   DGP mismatch.
2. **"Cut 0.9669 accompanies plug-in 0.6745."** Not found in any single stored
   configuration. In the same D-A row as 0.6745 the cut is 0.9628. The nearest
   cut values 0.9668 and 0.967 belong to different D-B configurations whose
   plug-in coverages are 0.9565 and 0.6317. So any table pairing those numbers
   is internally inconsistent or from an unarchived run.
3. **"The Gate 8 conditional-on-a≥3 coverage is overall coverage."** Corrected
   already in docs/19/docs/21; this audit confirms stored marginal values
   (e.g. cut 0.9531 vs conditional 0.967 at N=300,n=60,theta=0.1).
4. **"Existing simulation design satisfies C1."** REFUTED by the audit table in
   35 §2: ten required factors are absent/partial.
5. **"Track B implements a cut posterior."** Corrected by docs/11 (BMC-024):
   the coded marginal is joint-type; true cut needs per-node normalisation.
   This audit read docs/11 and does not reinstate the old claim.

### 2.4 Unresolved (no sufficient evidence)

| ID | Unresolved item | Why it matters | What would resolve it |
|---|---|---|---|
| U1 | Source/meaning of 0.9669 | It is quoted as a cut coverage but absent from all stored outputs | Supply the original run/code, or withdraw the value |
| U2 | Expected-target `N(1−θ)` posterior/interval/coverage | Gate 8 lists it as secondary target; no formula or coverage exists | Kilo derivation + exact check |
| U3 | Unconditional random-`n_k` variance for K≥2 | No asymptotic variance/coverage for stratified random sample sizes | Kilo derivation; MC check E3.2 |
| U4 | General-K non-degeneracy and allocation spread inequality | K=2 example only; general K unproved | Kilo proof or bounded counterexample |
| U5 | Proper-prior behaviour under heterogeneity; boundary a≈n | Flat-prior invariance not transferable; boundary untested | Exact checks (E4.1, E2.3) + theory |
| U6 | Disjoint split D-C target and likelihood | `validation_design.py` exists but has no calibration theory; target ambiguous | Kilo definition/derivation; E9 |
| U7 | Logistic sieve under same-frame overlap | Main mission question (estimated π, finite-population calibration) lacks a coverage study | DGP-E design; theorems; MC after approval |
| U8 | Outcome-dependent selection identifiability | No DGP or result; likely non-identified with `(x,R)`-only validation | Constructive witness (E6.2) + Kilo theorem |
| U9 | Dark-siren three-source variance conjecture | CONJECTURE only; unrun; BMC-024 correction changes the method | Proof + Pompes assumption audit; pre-registration E10.2 |
| U10 | Other agents' theorem statements ("Theorems 18.1/18.2") | Cannot trace or test unnamed theorems | Kilo supplies files 17–25; Claude supplies 29–33 |
| U11 | BMC-047 full test suite | One environment-dependent test stops full run | Owner authorisation to patch test or install package; rerun |
| U12 | Numeric error in Gate 8 grid-vs-closed-form 5.2e-6 | Larger than machine precision; probably grid discretisation (4000 midpoints) but not proven | Higher-order grid check; tolerance confirmation |

## 3. Gate readiness assessment (computational view)

| Gate / condition | Status | Evidence |
|---|---|---|
| G2 exact statistical model fixed | **NO** — three designs (D-A, D-B, D-C) plus D-D; target, prior, allocation still open | docs/15 s10; docs/17 s7; docs/18 s11 |
| G3 literature closure | **NO** — Rivest–Yauck/Darroch/Chapman unread in full; BMC-046 | docs/22; audit search |
| G4 mathematical validity | **NO** — Kilo files absent; expected-target/random-n_k/boundary unresolved | 42 §3; docs/19 s3 |
| G5 originality established | **NO** — current programme docs say NO-GO | docs/12, docs/22 |
| G6 experimental readiness | **PARTIAL** — this audit supplies design, matrix, DGPs, protocols, stress design, accuracy, budget, traceability, validation plan, assessment | 35–44 |
| G7 computational validation | **NO-GO for MC**; exact deterministic only with owner awareness | docs/19 s5; 41 |

The design work itself reached a defensible state for deterministic work:
the matrix has 33 arm rows covering all required design factors, each with a
falsification condition (36, 42; 37 trace rows).

## 4. Required from the other agents

### 4.1 Required from Kilo (mathematics)

1. **Supply the missing deliverables** `17_IDENTIFICATION_AND_IMPOSSIBILITY_RESULTS.md`,
   `18_ORIGINAL_THEOREMS_AND_PROOFS.md`, `19`–`25`, and state exactly what
   "Theorems 18.1 and 18.2" are, with assumptions and proof status. Until then,
   the computational traceability matrix marks them UNAVAILABLE.
2. **Resolve BMC-014/BMC-016 and BMC-024 in the actual model**: state which
   validation design (D-A independent, D-B same-frame overlap, D-C disjoint
   split, or D-D independent frame) each theorem covers; give the exact joint
   law for D-C and a target definition. Do not transfer cut=joint or coverage
   results across designs without derivation.
3. **Derive or declare missing mathematical objects** before MC: expected-target
   posterior/interval, unconditional random-`n_k` variance for K≥2, proper-prior
   heterogeneity coverage, boundary `a≈n`, general-K non-degeneracy/inequality,
   and whether allocation B is the approved cut for K≥2.
4. **Explain or withdraw 0.9669 / 0.6745 / 0.8342** if they came from his
   notes. This audit resolved 0.6745→D-A stored row and 0.8342→Gate 7 D-B
   formula; 0.9669 is unattributed.
5. **Define the outcome-dependent selection model and what validation reveals.**
   If validation observes only `(x,R)`, state the non-identifiability result; if
   `(x,Y,R)`, give the identification conditions and target.
6. **Confirm the interval rules and improper-data rules** for any theorem that
   claims coverage; otherwise experiments cannot be matched to claims.

### 4.2 Required from Claude (literature/originality)

1. **Full-text primary-source audit**: Rivest & Yauck (arXiv:2307.11705),
   Darroch (1961), Chapman (1951), Huggins (1989), Alho (1990), Castledine
   (1981), George & Robert (1992), plus Pompe–Kasprzak–Jacob Theorem 1 /
   assumptions A.1–A.7 and posterior-bootstrap theorem. State which of the
   programme's Gate 8/20/21 results (cut vs joint in capture-recapture,
   allocation-B stratum proportion factor, exact coverage tables,
   flat-prior heterogeneity invariance) are already known or elementary.
2. **Compare against the nearest modern work**: Bayesian hypergeometric
   capture-recapture, stratified two-sample estimation, modular/cut
   capture-recapture, and FPC/modular calibration literature (Beaumont–Haziza,
   Särndal, Ericson, Rubin, Kleijn–van der Vaart). Confirm or refute the
   candidate contributions in docs/22 §2(a)–(d).
3. **Novelty verdict on the new design elements**: same-frame SRSWOR overlap
   with estimated inclusion probabilities and finite-population target; D-C
   disjoint split; allocation-B non-ancillarity. Determine whether any is new
   enough to support an original-theory paper, or whether the honest route is a
   methodological/exact-benchmark note or a NO-GO.
4. **Literature support for experiment choices**: confirm which comparators and
   asymptotic regimes are standard (e.g. Pompe alpha→0, Wang–Kim–Yang BvM,
   Chen–Li–Wu propensity variance), and whether the logistic-sieve design E5
   has prior art that makes it redundant.

### 4.3 Required from the project owner

1. **Authorisation decision**: confirm the MC restriction (not granted) or
   authorise Tier 1 (3–6 CPU-hours) after G2–G5 close; Tier 2/3 require pilot
   cost measurement and separate approval.
2. **Fix the design decisions**: primary validation design (D-A/B/C/D),
   primary target (realised `U`, expected `N(1−θ)`, finite-population mean),
   prior on N and improper-data rule (D1/D5), module allocation B (D3), Case I
   vs II (D4), and whether D-C/outcome-dependent arms are in scope.
3. **Allow BMC-047 repair** (environment-dependent manifest test) and a full
   no-stop test run if the full suite is required (≈18 min).
4. **Supply missing PDFs** (Pompe et al., Rivest & Yauck, Darroch, etc.) if
   Claude cannot download them, and provide the source of 0.9669 if it exists.
5. **Scope decision**: if Kilo and Claude confirm NO-GO on originality, decide
   whether to keep the exact-enumeration programme as an honest benchmark note
   or close it. Do not proceed to manuscript preparation now.

## 5. Recommended sequence (dependency-ordered)

1. Owner fixes D1–D7 / C1–C9 / target / design (no compute).
2. Kilo supplies theorems and resolves BMC-014/016/024; Claude completes
   full-text prior-art closure.
3. Re-map `42_THEOREM_TO_EXPERIMENT_TRACEABILITY` to Kilo's actual theorems.
4. Re-run deterministic Tier 0 only (exact K=1 grid, K=2 small, D-A full grid,
   D-C exact if Kilo derives it); all anchors checked.
5. If (and only if) G2–G5 pass, submit pre-registration of selected Tier 1 arms
   to owner for approval; then run with independent replication.
6. Decide on Tier 2 only after a measured cost pilot and after checking that
   the logistic design answers a live theorem question.
7. Track B / dark-siren E10 remains closed until Pompe assumptions are checked
   and BMC-024 is resolved.

## 6. What would change this verdict to GO

- Kilo proves at least one genuinely new theorem (e.g. exact finite-sample
  calibration for cut under the same-frame overlap design, or a proper
  finite-population modular correction) and supplies the proofs.
- Claude confirms that no existing result covers that theorem and that the
  contribution is not a corollary of Pompe/Rivest–Yauck/Darroch.
- The deterministic exact anchors reproduce the relevant claims; owner
  authorises pre-registered Tier 1 MC; results are independently replicated with
  pre-specified MCSE ≤0.003 and reported without exclusions.
- Even then, a "methods paper" claim would require the main theorem and not just
  coverage tables. Currently the programme documents themselves say NO-GO.

## 7. Limitations of this assessment

- I am one agent (Freebuff, Agent C); I did not inspect files held by other
  agents unless they are in this workspace. No coordination or messages with
  the other agents occurred during this audit; the handoff is a written file
  only, not evidence of agreement.
- No external human checked these conclusions.
- Only deterministic computations were run. Gate 7 MC was not re-executed; the
  full test suite was not rerun.
- The exact diagnostic covers the K=1/D-A/D-B cases; it cannot speak for
  logistic, sieve, outcome-dependent, or dark-siren models.
- The search for 0.9669 was limited to the local workspace/worktrees and Git
  objects in the clone; a remote branch not fetched or another agent's local
  file could contain it.
- All numeric claims here are traceable to files listed in
  `results/MANIFEST_SHA256.csv` (new) and the 34 hashed historical evidence
  files in `results/audit_stored_outputs.json`.
- Running `verification/verify_independent.py` in place rewrites its tracked
  `verification_results.json` (environment fields). That file was restored from
  Git HEAD after inspection; the audit contains no tracked-file modification.
  Future verification runs should use a copied directory to preserve history.
