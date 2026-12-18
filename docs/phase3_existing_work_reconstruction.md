# Phase 3: existing-work reconstruction (read-only reconciliation)

Date: 2026-12-18 (IST). Author: Claude (session https://claude.ai/code/session_01UVZH9zzmJTxqqhyYQhk888), for the project owner.
Status: **conditional reopening** of the ISBA investigation, authorised by the owner on 2026-12-18 15:49 IST. This is NOT approval to write a manuscript.
Scope of this document: reconcile the earlier modular-calibration branches with the audited strict-inclusion branch; record what exists, where, and at what evidence level. No simulation was run, no source file was modified, no branch was changed, nothing was merged.

## 0. Preservation statement (Gate A)

The Gate A decision of 2026-12-14 (`research/bayesian_modular_calibration/docs/12_ORIGINALITY_AND_THEOREM_FEASIBILITY_GATE_A.md`, section 4: **NO-GO** for an ISBA paper on the then-current direction) and the owner's acceptance of it (research log, docs/13, row "Researcher decision (01:41 IST)") are **preserved unchanged** and are not rewritten here. The 2026-12-18 reopening is recorded as a *new decision* that supersedes nothing: its purpose is to test whether Proposition P and the cut-versus-joint distinction give a methodological contribution large enough to justify more work. If not, the recommendation is to stop or redirect (see `phase3_evidence_based_assessment.md`).

## 1. Repository facts (verified with git on 2026-12-18)

| Item | Value |
|---|---|
| Repository | `vedantkushwah033-blip/dark-siren-cosmology-robustness` (clone is **shallow**: `git rev-parse --is-shallow-repository` = true) |
| Audited branch | `origin/research/strict-inclusion-posterior-mode-20261120`, tip `4c512e03` (2026-11-21 01:25 IST), 665 files. Not modified. |
| Most advanced earlier modular-calibration branch | `research/bayesian-modular-calibration-phaseI-pagelevel-20261214`, tip `5afeaa0d` (839 files) |
| Other earlier branches (all preserved) | `...-gateA-20261214` 3859ec0c; `...-phase1-3-20261212` 61e97a54; `...-phase1-audit-gate1-20261213` 97c6ab83; `...-phase7-literature-20261213` bb3e0e65; `...-trackb-feasibility-20261213` 13c73a02; `...-trackb-formalisation-20261213` 6ec4aad5 |
| **This work** | new branch `research/isba-cut-reopening-reconstruction-20261218`, created from `5afeaa0d`; documents only |
| Common ancestry | `git merge-base` returns nothing between the audited branch and `5afeaa0d`. Because the clone is shallow this does **not** show unrelated histories; ancestry is UNVERIFIED. |

### Relationship between the two lines (verified by blob comparison)
* Every file path in the audited branch also exists in `5afeaa0d` (0 paths only in the audited branch). `5afeaa0d` adds 174 paths (workflows, 2026-11-21 docs, `research/bayesian_modular_calibration/**`, `research/project_completion/**`).
* Identical blobs on both lines: `shared_inclusion_likelihood.py` (acac9bb5), `five_arm_likelihood.py` (7c052a27), `inclusion_posterior.py` (0cbb9db2), `five_arm_comparison.py` (e8cd211d), `five_arm_kde_likelihood.py` (82ba9c64).
* Different: `generative_selection.py` (audited b7bcacde vs 826f0099). The only differences seen in the diff head are an **optional `event_seed` argument** (default `None`, which keeps the single-RNG behaviour) and an optional `validation_sample_seed`. `git diff --stat` over `src scripts tests` reports 32 files changed, 8,925 insertions, 76 deletions; I examined only the generator diff. Whether default behaviour is bit-identical for every caller is UNVERIFIED.
* Consequence: all findings of the Phase II audit that rest on the likelihood/posterior files (arm E is a joint marginal, no cut arm) hold on both lines. Findings that rest on `generative_selection.py` hold for the default path (`event_seed=None`).

## 2. Inventory of recovered research material (branch `5afeaa0d`, directory `research/bayesian_modular_calibration/`)

| File | Content | Evidence level recorded by its author |
|---|---|---|
| docs/01 | inventory, Phase 1 verification | verification against code |
| docs/02_MODEL_AND_THEOREMS | Track A count model, Propositions 1-6 (Prop 5: FPC `(1-pi)`; Prop 6: exact Bayesian calibration of the joint posterior) | `[P]` proved, `[N]`/`[E]` numeric/exact |
| docs/04 ISSUES_REGISTER.csv | BMC-001..BMC-049 | register |
| docs/05, 06 | Phase 1-3 completion; audit deliverables | |
| docs/07, 08, 09 | Phase 7 literature; Track B originality/feasibility; formalisation | summary-level reads; **docs/07-09 contain the imprecise "BvM for cut (Thm 1)" wording corrected in BMC-021** |
| docs/10 | Gate 1: assumptions and theorem audit; **Proposition P (section 4)** | conditional proof; H1 and independence unverified |
| docs/11 | Track B model specification verified from code; **cut-vs-joint finding (BMC-024)** | code-verified; one-dataset diagnostic |
| docs/12 | **Gate A: NO-GO** | |
| docs/13 | research log | |
| docs/14, 15 | access limits; page-level literature audit of 7 supplied PDFs | page-level for pp. listed; Pompe proofs B/C not read |
| docs/15_GATE6, 16 | Gate 6 finite-population selection specification; Gate 7 exact variance/dependence baseline | exact/MC moment checks |
| docs/17-23 | Gate 8: unknown stratum sizes (K=1 is classical capture-recapture), derivations, exact coverage, literature/novelty audit, software audit | proved for the finite model; exact numerics; literature unverified |
| `trackb_diagnostic/` | `cut_vs_repo_posterior.py`, `cut_vs_repo_single_dataset.json` | one dataset (n_parent 1200, n_det 30, n_val 300, degree 1, quadrature order 15, ESS about 20) |
| `trackb_toy/`, `verification/`, `gate7/`, `gate8/` | toy Gaussian three-sample model; independent verifier; exact enumeration and some Monte Carlo moment checks (Gate 7: `mc_moments*.json`, `posterior_coverage_SMOKE_mild_misspec_400reps.json`) | see each doc |
| `code/fp_modular/model.py`, `tests/` | Track A model code | tests recorded as passing in the log |

Note: Gate 7 *did* run limited Monte Carlo on the Track A model (my earlier statement that no simulation was ever run in this project line applies only to Gate 8 and to Track B; Track B simulation is unrun, BMC-020).

## 3. Reconstructed chronology (from docs/13 and git log)
2026-11-08 design doc (`docs/inclusion_coefficient_posterior_modular_h0_design_2026-11-08.md`) calls arm E "modular/cut" -> 2026-11-20/21 audited branch tip -> 2026-12-12/13 Phases 1-3, Gate 1 (Proposition P stated; theory direction "must be abandoned or substantially changed") -> 12-14 code inspection finds the implemented posterior is joint, not cut (BMC-024); Gate A NO-GO; owner accepts; PDFs supplied; page-level literature audit (docs/15); Gates 6-8 on a finite capture-recapture-type model -> 12-15 Gate 8 pre-simulation review: NO-GO for confirmatory Monte Carlo, conditional GO for exact enumeration -> 12-17/18 Phase II audit by this session (read-only, report in `docs/phase2_implementation_consistency_report.md`) -> **12-18 conditional reopening.**

## 4. Reconciliation of findings (two independent audits)
| Finding | docs/11 (2026-12-14) | Phase II report (2026-12-18) | Agreement |
|---|---|---|---|
| Implemented H0 posterior = `sum_k w_k L_k(h)` normalised once over h; no per-node normalisation | yes (`shared_inclusion_likelihood.py`) | yes (`inclusion_posterior.py:310-312`, `five_arm_kde_likelihood.py:192`, `five_arm_likelihood.py:146-158`) | **Agree** |
| Design doc mislabels it modular/cut | yes | yes | **Agree** |
| Events and retention independent given the frame; hosts with replacement; catalogue fixed within replicate | yes | yes | **Agree** |
| Validation independent of analysis population | yes | yes (seed separation enforced) | **Agree** |
| No cut arm; no propagation of catalogue-generation noise | cut arm absent; catalogue noise discussed in Prop P | absent in all five arms (even C) | **Agree** |
Neither audit ran the full pipeline; the only numerical cut-vs-joint evidence is the single-dataset diagnostic.

## 5. What is NOT yet reconciled
1. Whether the earlier branches' later scripts (docs 15-23) use the same Track B pipeline or only the finite capture-recapture model: the Gate 8 documents concern a different, small finite model, not the redshift pipeline.
2. Ancestry (shallow clone).
3. Whether `event_seed` changes defaults for existing scripts.
4. The ~215 other docs and ~130 scripts on the audited branch (not read).
5. The title of the Pompe paper: docs/15 lists it as "Bernstein-von Mises for cut posteriors", whereas the v4 text extract used in this session is titled "Asymptotics of cut distributions and robust modular inference using Posterior Bootstrap" (Pompe, Kasprzak, Jacob; arXiv 2110.11149v4, 12 Mar 2026). Same arXiv number and v4 date; the title/author mismatch is recorded, cause unknown (earlier file name vs published title).
