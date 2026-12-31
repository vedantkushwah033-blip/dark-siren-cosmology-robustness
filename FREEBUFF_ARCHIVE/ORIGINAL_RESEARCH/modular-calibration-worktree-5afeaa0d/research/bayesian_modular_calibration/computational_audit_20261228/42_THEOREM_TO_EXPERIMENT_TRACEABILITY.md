# 42. Theorem-to-experiment traceability

**Important limitation.** The mission names Kilo deliverables
`17_IDENTIFICATION_AND_IMPOSSIBILITY_RESULTS.md`, `18_ORIGINAL_THEOREMS_AND_PROOFS.md`,
`25_INDEPENDENT_PROOF_VERIFICATION.md` and calls out "Theorems 18.1 and 18.2".
None of these files exists in the repository, the workspace, or any inspected
branch/Git object (see `results/audit_stored_outputs.json`,
`other_agent_named_deliverables_found`). Therefore this matrix traces the
**actual mathematical results available in the programme branch** (docs/02,
docs/09, docs/12, docs/16–21) and marks the mission-named theorems as
**UNAVAILABLE**. When Kilo supplies his files, every row containing
`UNAVAILABLE` must be re-mapped.

Machine-readable version: `42_THEOREM_TO_EXPERIMENT_TRACEABILITY.csv`.

## 1. Status legend

`PROVED` = proof in the cited programme document; `VERIFIED-EXACT` = rational
arithmetic or complete enumeration; `EXACT-NUMERIC` = complete data-space sum in
floating point; `FIRST-ORDER` = delta-method/asymptotic approximation;
`CLASSICAL` = textbook fact used without a fresh proof; `CONJECTURE` = no proof;
`COROLLARY` = follows from cited general theory if regularity holds; `UNAVAILABLE`
= source deliverable not found. These labels are those of the source documents,
not upgraded by this audit.

## 2. Existing results and their experimental tests

### 2.1 Track A conjugate count model (docs/02)

| Result | Status | Experiment | DGP | Procedure / target | Metric and falsification | Existing evidence | Gap |
|---|---|---|---|---|---|---|---|
| Prop 1: `u|c,pi ~ NegBin(s+c, p)` | PROVED | E8.1, E11.1 | DGP-A | pmf of U | max error vs adaptive quadrature ≤1e-12; V1 1.69e-15 | V1 PASS | none |
| Thm 1: closed-form joint pmf | PROVED | E8.2, V2 | DGP-A | pmf of U | relative error ≤1e-10; V2 3.0e-15 | V2 PASS | none |
| Thm 2: cut=joint if s=rho=0; feedback otherwise | PROVED | E8.2, V6 | DGP-A | posterior equality | max abs diff ≤1e-12; V6 5.9e-16 | V6 PASS | does not cover D-B/D-C |
| Thm 3: cut moments, finiteness iff alpha>1/2, Jensen ordering | PROVED | E8.1, V4/V5/V10 | DGP-A | moments | closed-form sum vs BNB, ≤1e-8; Jensen holds | V4/V5/V10 PASS | only DGP-A; no coverage theorem |
| Thm 4: FPC for frame proportion, `(1−n/M)(1+(a+b)/M)` | PROVED | E8.3, V8 | D-A frame | Var(pi_F|r) | exact rational equality | V8 PASS 5 cases | not connected to count posterior |
| Prop 5: ratio of count posterior variance to superpopulation variance = 1−pi | PROVED | E8.3, V9 | D-A | variance ratio | numeric identity; V9 prints `{}` (no mismatch) | stored PASS | label is weak (empty dict), needs unit test |
| Prop 6: Bayesian tower calibration | PROVED | E8.2, V7b | DGP-A | Bayes coverage | table total 1, E[E[u|data]]=E[u]=2.4 | PASS | exploratory only (8 points); needs exact full grid |

### 2.2 Gate 7 known-size baseline (docs/16)

| Result | Status | Experiment | DGP | Procedure / target | Metric and falsification | Existing evidence | Gap |
|---|---|---|---|---|---|---|---|
| L1–L5: exact moments of A, B, A−B; stratified version | PROVED + VERIFIED-EXACT | E1, E0.1; `gate7/exact_enumeration.py` | D-B K=3 | moments | exact rational equality for N=5/6; MC moments within ~1% | exact enumeration PASS; MC moment files stored | no independent MC replication; Gate 7 seed pairing undocumented |
| Corr(A,B)=sqrt(f m/(m+(1−f)S_p^2)) | PROVED | E1/A1 | D-B | correlation | exact rational Corr²=n/N for tiny N (docs/18 R3) | exact PASS | only constant-theta/single-stratum exact; K≥2 exact absent |
| Degeneracy if N and M known | PROVED | — (analytic; E1 uses it as baseline) | D-B | linear estimators | Var(B+a(A−B)) minimised at a=0 | algebra | known baseline is degenerate; gate 8 needed |
| Gaussian coverage predictions `2Φ(1.96√(Vpost/Verr))−1` | APPROX (not theorem) | E1.1, E1.4 | D-B K=3 | pbar, Rbar | predicted vs simulated within 3.5 MCSE; borderline replicated | 24 comparisons stored; 2 borderline re-run z=−1.61,+1.68 | first-order only; no asymptotics |
| Superpopulation arm | VERIFIED-MC | E1.3 | D-B K=3 | pbar_N, mu | coverage of mu ~0.94–0.95; pbar_N conservative | `superpop_arm_results.json` | single N, 3000 reps; must not use mode=superpop rows of posterior_coverage.py |

### 2.3 Gate 8 unknown sizes (docs/17–21)

| Result | Status | Experiment | DGP | Procedure / target | Metric and falsification | Existing evidence | Gap |
|---|---|---|---|---|---|---|---|
| P1: `P(M|N)=1/(N+1)` under uniform theta | PROVED + VERIFIED-EXACT | E2.1, E4 | DGP-G | law of M | exact identity for N=5,12,30 | stored exact | none (analytic); needs use in identification tests |
| P2: hypergeometric factorisation `Hyp(a;N,M,n)` | PROVED + VERIFIED-EXACT | E2.1, E3.1, E9.1 | DGP-G/D-B | factorisation | difference 0; 3,393 identities | PASS | D-C version absent |
| P3: validation strictly reduces posterior variance; `E[u|M,a]` decreasing in a | PROVED + VERIFIED-EXACT | E2.1 (extend grid) | DGP-G | posterior mean/variance | law-of-total-variance gap 0; reported reductions 80→47.9 etc. | 3 configs stored | only 3 prior/sample configs; proper-prior arm missing |
| P4: Case I K=2 allocation, `u_2` non-degenerate | VERIFIED-EXACT, one example | E3.1 | D-B K=2 | U_2 | K=2 N=62 example; general K UNRESOLVED | stored | general-K non-degeneracy unproved |
| P5: Poisson splitting intuition | CLASSICAL, not used for inference | none planned (unless informative Poisson prior arm) | DGP-G | counts | no test required | — | not a basis for claims |
| R1: exact likelihood `D·G1·G2` | PROVED + VERIFIED-EXACT | E2.1, E3.1 | D-B K≥1 | likelihood | difference 0, total prob 1 | PASS | none |
| R2/R3: overlap dependence Cov(a,M)=Var(a), Corr²=n/N | PROVED + VERIFIED-EXACT | E1/A1, E3.1 | D-B | dependence | exact rational equality for tiny N | PASS | no MC check at K=3 for unknown sizes |
| E1–E3: Chapman bias (conditional, unconditional, heterogeneous p) | PROVED + VERIFIED-EXACT | E3.2, E4 | D-B K≥1 | point bias | exact rational vs formula; n+M≥N bias zero | exact PASS | Seber unbiasedness only one case (V2); interval coverage absent |
| V1: first-order variance of Chapman | FIRST-ORDER | E2.2, E3.2 | D-B | variance | exact vs formula; fails at θ=0.1 (15189 vs 10800) | exact failure case stored | no coverage interval; threshold unspecified |
| V2: Seber variance estimator | one exact case only | E3.2 | D-B | variance estimator | exactly unbiased when n+M≥N in one case | stored | general unbiasedness NOT proved (docs/18 s3) |
| V3: expected-target decomposition `Var = Var(realised) + Nθ(1−θ)` | EXACT-NUMERIC, 3 cases | E2.4, E4.1 | D-B | variance | gap 0 in 3 cases | stored | expected-target posterior and coverage absent |
| Feedback identity `theta^{-1}` under flat prior | PROVED | E2.1 | DGP-G | posterior shape | joint theta shape `(α+a−1,β+n−a)`; cut = joint with one pseudo-success difference | brute-force check stored | proper-prior feedback not tested for coverage |
| K=2 exact allocation coverage/width (N=18) | EXACT-NUMERIC, 3 rows | E3.1 | D-B K=2 | U_2 | coverage and mean sd; coherent<B<C<A observed | stored; audit summarised | ranking at N=18 only; not a theorem |
| Heterogeneity invariance (flat prior, realised target) | PROVED + EXACT-NUMERIC | E4.1 | D-B K=1 | U | coverage change <0.0025 in 4 configs | stored | proper priors and expected target UNRESOLVED |
| Tail exponents and propriety (flat prior on N) | PROVED + EXACT-NUMERIC | E2.1/B | DGP-G | propriety | joint/naive proper iff a≥1; cut all a; mean iff a≥2, var iff a≥3 | slopes match | boundary a≈n (a close to n) UNRESOLVED |
| Whole-data-space K=1 coverage tables | EXACT-NUMERIC | E2.1 | DGP-G | coverage | reproduced in audit to ≤4.3e-5 for plug-in; cut 0.9533 | stored; audit PASS | only 5 configs × 5 priors; a<3 states handled in JSON; docs/18 conditional superseded by docs/21 |
| Bayes-average coverage identity (proper prior) | PROVED + EXACT-NUMERIC | E8.2/V7b | DGP-G | Bayes coverage | 0.98055 ≥0.95; mass 0.97966 truncated at Nmax=80 | stored | truncation must be declared; no full-space check |

### 2.4 General-K results (docs/20)

| Result | Status | Experiment | DGP | Procedure / target | Metric and falsification | Existing evidence | Gap |
|---|---|---|---|---|---|---|---|
| Exact likelihood and D/G1/G2 factorisation for arbitrary K | PROVED | E3.1, E3.2 | D-B K≥2 | likelihood | exact identities (3,393) | PASS | no MC/exact K≥3 |
| R-A1: cut theta-marginal is validation-only under A/B/C | PROVED | E3.1 | D-B K=2 | posterior | exact identity | analytic | general K coverage missing |
| R-A2: cut_B = coherent with validation-only theta-marginal | PROVED | E3.1, E3.2 | D-B K≥2 | posterior | equality iff m2(theta) constant | analytic | no test against numeric K≥3 |
| R-A3: stratum counts not ancillary for N_k when K≥2 | PROVED | E3.1 | D-B K≥2 | likelihood/information | exact | analytic | no large-K check |
| R-A4: decision vanishes under stratified design (n_k fixed) | PROVED | — | D-B variant | conditioning | algebraic | analytic | not simulated |
| K=2 Chapman conditional bias via enumeration | PROVED + VERIFIED-EXACT | E3.1 | D-B K=2 | bias | exact rational equality | stored | only one config; no conditional variance |
| Unconditional random-n_k variance for K≥2 | UNRESOLVED | E3.2 | D-B K≥2 | variance | no formula | none | derivation needed (docs/19 s3) |
| Rank ordering of allocation sd (coherent<B<C<A) | OBSERVED at N=18 only | E3.1 | D-B K=2 | sd | not proved; check larger N | 3 rows stored | no general inequality |

### 2.5 Other mathematical statements in the programme

| Result | Status | Experiment | DGP | Procedure / target | Metric and falsification | Existing evidence | Gap |
|---|---|---|---|---|---|---|---|
| Gaussian caricature, coverage `2Φ(1.96√(W/V))−1` | PROVED (textbook) | E0.2, E10.1 | three-sample Gaussian | coverage | exact formula vs MC 400,000 draws; 20-seed rerun z≈0–0.3 | `trackb_toy` stored | properties of caricature only; no novelty |
| Proposition P, coverage `2Φ(1.96/√(1+rho))−1` | COROLLARY (unverified regularity) | E0.2, E10 (after proofs) | Track B | coverage | theorem needs assumptions A.1–A.7 checked | docs/12 s2 | regularity of weighted catalogue unverified; not a theorem |
| Three-source variance conjecture (cut spread omits b-term) | CONJECTURE | E10.2 | Track B | coverage vs b | pre-registered monotone decline; 2000 reps/cell | docs/09 proposal only; unrun | no proof; Track B implementation issue BMC-024; no execution authorised |
| BMC-014 validation-design mismatch | RECORDED ISSUE (partly corrected BMC-016) | E9, E5 | D-A/D-B/D-C | design equivalence | code inspection | docs/06, docs/08 | D-C vs D-B equivalence unproved; target definition missing |
| BMC-024 coded posterior is joint, not cut | RECORDED ISSUE | E10.1 | Track B | posterior | code inspection + one dataset TV=0.117 | docs/11 | no multi-dataset diagnostic; needs correction or documented choice |
| Mission Theorems 18.1 and 18.2, other Agent B deliverables | UNAVAILABLE | cannot map | unknown | unknown | unknown | not found | request from Kilo |
| Mission discrepancy: cut 0.9669 / plug-in 0.6745 / limit 0.8342 | REFUTED as one-experiment pair; provenance partly resolved | E0.2 (done), E0 future rerun | D-A vs D-B | coverage | 0.6745 = D-A stored row; 0.8342 = D-B f=0.5 formula; 0.9669 not found | audit JSONs | source of 0.9669 unresolved |

## 3. Theory-to-experiment gaps (highest priority)

1. **No theorem predicts the Gate 8 cut coverage analytically.** Docs/16's
   Gaussian formula is an approximation; docs/18/21 coverage is exact numeric at
   selected points. An experiment grid without a corresponding theorem may
   produce tables, not a paper unless a pattern is proved.
2. **Expected target `N(1−θ)`**: no posterior/interval formula or coverage rule
   (blocked on Kilo).
3. **Random `n_k` variance for K≥2**: unproved.
4. **Boundary `a≈n`** and proper-prior heterogeneity: unproved.
5. **Logistic/sieve models**: no existing theorem or exact computation for
   coverage under same-frame overlap; only Track B pseudo-model diagnostics.
6. **Disjoint D-C**: no likelihood/coverage theory.
7. **Outcome-dependent DGP-F**: no identifiability theorem in the programme.
8. **Missing Agent B deliverables**: any theorem named "18.1/18.2" cannot be
   traced or tested until supplied.

## 4. Traceability rules for the next revision

- Each row in `42_…csv` has one `trace_id`; experiments cite it; results cite it.
- A theorem can be marked "supported computationally" only if an experiment
  tests all its stated assumptions and reports falsification conditions; a
  simulation of a special case is not a proof of a general theorem.
- A conjecture is never listed as proved because a simulation agrees with it.
- When Kilo supplies the missing theorem files, add rows and change statuses,
  preserving this file's original rows in a dated copy.
