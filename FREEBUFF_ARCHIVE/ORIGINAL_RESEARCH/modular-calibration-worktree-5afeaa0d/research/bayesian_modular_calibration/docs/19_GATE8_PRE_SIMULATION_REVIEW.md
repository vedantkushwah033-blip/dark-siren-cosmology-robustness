# 19. Gate 8 pre-simulation review (integrated)

Date 2026-12-15. Integrates docs/18 (derivations), 20 (general K), 21 (priors, coverage), 22 (literature), 23 (software). No Monte Carlo was run. Labels as in docs/20.

## 1. What is established
PROVED (finite model, K≥1): exact likelihood D·G1·G2 and the hypergeometric factorisation valid under any retention probabilities (docs/20 s2); Chapman conditional/unconditional bias incl. heterogeneous p (docs/18); cut = coherent joint with the theta-marginal replaced by the validation-only marginal, and the allocation relations R-A1..R-A4 (docs/20 s4); tail exponents and propriety/moment conditions (docs/21 s1).
VERIFIED-EXACT/EXACT-NUMERIC: factorisation identities (3,393 in Fractions); K=2 Chapman bias; K=1 coverage tables over the complete data space for flat, Poisson, NB priors; K=2 allocation coverage (small N); quadrature, theta-grid and Bayes-average checks (docs/21 s5).
Independently re-implemented: closed-form joint/cut pmfs; K=1 coverage at the a≥3 point (matches docs/18 to 4 decimals); K=2 enumeration (new code).
Only checked by their generating implementation: the K=1 whole-data-space coverage numbers outside that point; the K=2 coverage tables.
## 2. Corrections and limits found
 - docs/18 coverage at θ≤.1 was conditional on a≥3; overall coverage is lower for the joint (docs/21 s3). 
 - The flat-N joint/naive posteriors are improper at a=0; the exclusion of such data is not innocuous (P(a=0)=0.0018 at θ=.1, 0.046 at θ=.05).
 - Poisson priors are informative enough that coverage measures prior accuracy (coverage ≈0 or 1).
 - The K=2 ranking of allocations is observed at N=18 only.
## 3. Unresolved derivations (blockers stated)
Unconditional variance with random n_k for K≥2; expected-target N(1-theta) posterior and coverage; stratum-specific totals under proper priors; proper-prior behaviour under heterogeneous p; boundary a≈n; general-K inequality between allocation posterior spreads (none proved); anything asymptotic.
## 4. Proposed simulation / exact-computation design (nothing started)
Estimands: primary U=N-M (realised); secondary N(1-θ) (separate analysis, separate tables); tertiary U_k.
Questions answered EXACTLY (no simulation): K=1 coverage for any (N,n,θ,prior) over the full data space (feasible to N≈500); K=2 with small/moderate N via complete enumeration with θ-quadrature; bias/variance of Chapman; propriety. Questions needing SIMULATION: K≥3 or N≳1000 with strata; random-n_k unconditional behaviour at scale; within-stratum heterogeneity correlated with covariates and a sieve selection model; growing dimension; expected-target intervals (if no closed form); sensitivity to model misspecification beyond constant-θ-per-stratum.
Factors: priors on N {flat (a<3 rule fixed in advance), NB(r=2,m∈{0.5,1,2}×N_true), Poisson only as an explicit informative-prior arm}; θ configurations {0.05,0.1,0.3,0.5,0.9}; K∈{1,2,3,5}; f=n/N∈{.05,.1,.2,.5,.9}; homogeneous and two-point/uniform-spread heterogeneity; misspecification: wrong prior location, within-stratum heterogeneity, stratum-size prior misspecification.
Procedures: cut (allocation B, with A/C as ablations), coherent joint, naive joint, plug-in, Chapman interval (frequentist comparator).
Metrics: exact coverage (marginal over the complete data space), conditional coverage given a-bins, interval width, bias of the posterior mean, probability of improper/degenerate data, posterior sd vs exact sampling sd.
Stopping/failure rules to fix in advance: any improper posterior is reported as its own category and as both bounds (miss/cover); no data exclusion; Monte-Carlo (if used) replicates chosen so MC s.e. of coverage ≤0.003 (≈5,000 replicates at p≈.95), seeds logged per cell, deterministic RNG streams, manifest with code hash and package versions (note docs/23 on manifest fallback), independent second implementation for any new coverage table.
Compute: exact tables above are minutes per cell (K=1 flat prior N=300 ≈ tens of seconds to minutes in this environment); K=2 N=18 seconds; scaling to larger K is not tested.
## 5. Decision for confirmatory simulation
NO-GO for confirmatory Monte Carlo at this time. CONDITIONAL GO for the exact-enumeration programme (K=1 and small K=2) and for small diagnostic computations. Conditions to turn the Monte Carlo into GO: (1) choose the prior on N from external considerations (D1) and the rule for improper data; (2) read Rivest-Yauck and Darroch in full and settle what is new (docs/22); (3) approve module allocation B or define the comparison as an ablation (D3); (4) resolve at least the unconditional-variance and expected-target derivations or drop those targets; (5) the full test suite must be run without early stopping and the manifest test repaired (docs/23).
## 6. Ranked next tasks
1. Authorise the test fix and a complete test run (docs/23). 2. Read Rivest-Yauck / Darroch (user can supply PDFs; the shell cannot fetch them). 3. Decide D1-D3. 4. Derive expected-target posterior and unconditional K≥2 variance. 5. Exact proper-prior heterogeneity check. 6. Unit tests for gate8 scripts. 7. Then design the Monte Carlo.
