# T0-04 — Likelihood Reconstruction and Independent Check

Date: 2026-12-28. Tier 0 (deterministic; no Monte Carlo, no random numbers).
Worktree: `modular-calibration-worktree-5afeaa0d`, detached HEAD `5afeaa0d`.
Directory: `research/bayesian_modular_calibration/tier0_exact_verification_20261228/`.

## 1. Mathematical specifications

Notation: `C(n,k)` is a binomial coefficient, `Bin(k;n,p)=C(n,k)p^k(1-p)^(n-k)`,
`Hyp(a;N,M,n)=C(M,a)C(N-M,n-a)/C(N,n)`.

### Mechanism A — Independent validation (D-A)
- Population/frame: fixed `N`. Catalogue count `c | N,pi ~ Bin(N,pi)`.
- Validation sample: separate sample of size `v`, independent of the catalogue:
  `r | pi ~ Bin(v,pi)` and `r` is independent of `c` given `pi`.
- Joint likelihood for `(c,r)`:
  `L_A(c,r; N,pi) = Bin(c;N,pi) Bin(r;v,pi)`.
- Estimand: unseen total `u = N - c`.
- Used by: Track A model (docs/02; `code/fp_modular/model.py`;
  `verification/exact_calibration_exploratory.py`).

### Mechanism B — Disjoint SRSWOR validation split (D-C)
- Parent frame of size `N`. Validation set `S` is SRSWOR of size `n` from the
  parent. The analysis catalogue is the retained set **after removing all units
  in S**.
- Let `a` be the retained count inside `S`, and `b` the retained count in
  `U_N \ S`. Conditional on S and retention probabilities `theta`:
  `a | theta ~ Bin(n,theta)`, `b | theta ~ Bin(N-n,theta)`, and `a, b` are
  independent given `theta`.
- Likelihood (conditional on design S):
  `L_C(a,b; theta) = Bin(a;n,theta) Bin(b;N-n,theta)`.
- There is **no overlap** between validation objects and the analysis
  catalogue: the overlap is structurally zero, not zero in expectation.
- Estimand in the repository split: analysis-catalogue / analysis-frame
  quantity on the `N-n` non-validation units (e.g. count `b` or the unseen
  count among those units if labels were not observed). This is not the same
  estimand as D-B.
- Used by: `src/dark_siren_robustness/validation_design.py`
  (`split_disjoint_validation`, asserts disjoint IDs; docs/06 BMC-014 and its
  erratum).

### Mechanism C — Conditional hypergeometric sampling (D-B, same-frame SRSWOR)
- One finite frame of size `N`. Retention indicators `R_i ~ Bern(theta)`
  independent; catalogue `C={i:R_i=1}`, `M=|C|`.
- Validation `S` is SRSWOR of size `n`, independent of `R`.
- Observed: `a=|S∩C|`, `b=|C\S|`, `M=a+b`; stratum counts `n_k` for K strata.
- Exact likelihood:
  `P(a,b | N,n,theta) = C(n,a) C(N-n,b) theta^(a+b)(1-theta)^(N-a-b)`
  `= Bin(M;N,theta) * Hyp(a;N,M,n)`.
- Conditional hypergeometric factor:
  `P(a | N,M,n) = C(M,a) C(N-M,n-a) / C(N,n)`, independent of `theta`.
- K-strata version (docs/17 L, docs/20 §2):
  `P(n,a,b | N,theta) = D(N) G1(theta;a) G2(N,theta;b)`,
  `D(N)=prod_k C(N_k,n_k)/C(N,n)`,
  `G1=prod_k Bin(a_k;n_k,theta_k)`,
  `G2=prod_k Bin(b_k;N_k-n_k,theta_k)`.
- Used by: Gate 7 baseline (docs/16; fixed `N_k` known) and Gate 8 K=1/K=2
  exact work (docs/17–21; unknown `N` or unknown `N_k`).

### Mechanism D-D — Track B separately seeded validation frame (not one of A/B/C)
- `src/dark_siren_robustness/generative_selection.py` and docs/11: validation
  frame is generated with a separate seed and the same law; SRSWOR of size
  `n_val` from its own frame. It is **not** the same frame as the catalogue
  (so not D-B) and it is **not** the disjoint parent-frame split of
  `validation_design.py` (so not D-C).
- Likelihood in the code is a validation-only Bernoulli logistic likelihood;
  the analysis catalogue is a plug-in; one selected-event module uses
  catalogue weights. docs/11 records that the coded marginal likelihood is
  joint-type in a pseudo-model (BMC-024), not a cut posterior.

## 2. Exact input configurations and checks

Command (run from `tier0_exact_verification_20261228/`):
```
python scripts/t0_likelihoods.py
```
Script: `scripts/t0_likelihoods.py`. Output:
`results/t0_likelihood_verification.json`, `results/t0_likelihoods_stdout.txt`.

| Block | Input configuration | Exact enumeration / check | Result |
|---|---|---|---|
| A independent validation | N=6, v=3, pi=2/5 | All (c,r), exact `Fraction` binomial pmfs; total; marginals; product; Cov=0; E[c]=N pi; E[r]=v pi; conditional c\|r | All true; Cov=0 exactly |
| B disjoint SRSWOR | N=5, n=2, theta=2/5 | All C(5,2)=10 subsets S × 2^5=32 retention vectors; 12 data keys (a,b) | Brute force = Bin(a;n,theta)Bin(b;N−n,theta) exactly (max difference 0); total=1; marginals binomial; a,b independent |
| C same-frame conditional hypergeometric | N=5, n=2, theta=2/5 | Same exhaustive enumeration (S,R); 12 keys | Brute force = product formula = Bin(M;N,theta)Hyp(a;N,M,n) exactly (difference 0); P(a\|M) hypergeometric; Cov(a,M)=Var(a)=n theta(1−theta)=12/25 |
| K-strata likelihood | Ns=(2,2,1), n=3, theta=(2/5,3/5,1/2) | All C(5,3)=10 subsets × 2^5 retention vectors; 116 data keys (n_k,a_k,b_k) | Brute force = D(N)G1G2 exactly (difference 0); total probability 1 |

All rational comparisons are integer-fraction equalities; floating-point
rounding is not involved. `all_pass = true`.

## 3. Applicability to existing project tracks

| Project track / code | Mechanism that applies | Exact statement |
|---|---|---|
| Track A count model (docs/02; `code/fp_modular/model.py`; old FPC-BMC-EXACT-001) | **A** (D-A) | `c~Bin(N,pi)` and validation `r~Bin(v,pi)` are independent. The scale-invariant prior makes joint = cut (Theorem 2), and plug-in coverage 0.6745 belongs to this model at N=60, pi=0.6, v=10. |
| Gate 7 baseline (docs/16; `gate7/`) | **C** (D-B), known `N_k` | Same finite population for validation and catalogue. Overlap makes `Cov(a,M)=Var(a)=n theta(1-theta)`; the naive joint double counts validated units. Gate 7 coverage results are Monte Carlo, not exact coverage. |
| Gate 8 exact K=1/K=2 (docs/17–21; `gate8/`) | **C** (D-B), unknown N/N_k | Same-frame SRSWOR, conditional hypergeometric factor `Hyp(a;N,M,n)`; K=1 exact table and K=2 allocation table use this likelihood. With `N` unknown and target `U=N−M`, the problem is capture-recapture-like and non-degenerate. |
| `src/dark_siren_robustness/validation_design.py` and its frequentist benchmark | **B** (D-C) | Disjoint SRSWOR split from the same parent; validation objects are excluded from the analysis catalogue. Conditional on S, validation labels and the remaining analysis labels are independent binomial counts. |
| Track B Bayesian inclusion pipeline (docs/11; separately seeded validation frame; `trackb_diagnostic/`) | **D-D**, not A/B/C | Separately generated validation frame; SRSWOR from its own frame. Its validation likelihood is logistic Bernoulli; the analysis catalogue is plug-in. The code computes a joint-type pseudo-marginal, not the cut posterior (BMC-024). It must not be described with D-B or D-C likelihood formulas without a new derivation. |

## 4. Error assessment and interpretation

- Error in all exact likelihood checks: **0** in rational arithmetic.
- The K=3 likelihood identity independently confirms the Gate 8 `D·G1·G2`
  factorisation on a fresh enumeration (116 keys), in addition to the stored
  3,393 identity count.
- The conditional hypergeometric factor `Hyp(a;N,M,n)` is valid whenever S is
  an independent SRS and the retained set C is fixed (any retention
  probabilities). It is **not** a justification for treating `validation_design.py`
  as the same design: in D-C the validation units are removed from the
  analysis catalogue and the estimand changes.
- Limitation: these are small finite examples plus symbolic derivation. They
  verify algebra and applicability; they are not empirical evidence on a real
  application.

## 5. Verdict

**PASS** for T0-04. All three requested likelihoods and the K-strata
factorisation are verified independently in exact arithmetic. The track
mapping above states which mechanism applies to each project track.

## 6. Per-run record

- Mathematical specification: §1 above.
- Exact input configuration: §2 table.
- Script and command: `scripts/t0_likelihoods.py`; `python scripts/t0_likelihoods.py`.
- Numerical output: `results/t0_likelihood_verification.json` (all checks true).
- Independent reproduction: exhaustive enumeration with `Fraction` vs closed
  product/hypergeometric formulas, both implemented in the same script through
  independent code paths (enumeration loop and formula).
- Error assessment: exact equality; no numerical tolerance needed.
- Interpretation: §3–4.
- Pass/fail verdict: **PASS**.
