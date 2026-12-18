# Phase 3: evidence-based assessment (answers to the owner's six questions)

Date: 2026-12-18 (IST). Conditional reopening of the ISBA investigation. Gate A NO-GO (2026-12-14) is preserved and not rewritten. Basis: `phase3_existing_work_reconstruction.md`, `phase3_proposition_and_theory_audit.md`, `phase4_inferential_framework_decision.md`, `phase2_implementation_consistency_report.md`. No simulations were run for this assessment. Literature coverage is incomplete (see section 7); every novelty statement is provisional.

## 1. What has genuinely been established?
* **Code facts (verified by two independent readings):** the implemented H0 posterior in all five arms is the `h`-marginal of a joint (feedback) pseudo-posterior, `sum_k w_k L_k(h)` normalised once; it is not a cut; the design document's "modular/cut" label is inaccurate. Catalogue-generation noise is propagated in no arm. Generator: events and retention are conditionally independent given the realised frame `U`; validation is independent.
* **Exact relation:** cut and joint differ only through `theta`-weights `w_k` versus `w_k Z_k`; equal iff `Z(theta)` is constant on the support of `p(theta|V)` (algebra).
* **One-dataset numerical difference** between cut and joint (mean 73.27 vs 73.79, TV of `theta` weights 0.117): shows non-equivalence, not importance.
* **Proposition P's algebra** (coverage formula) is correct; the three-term decomposition is correct; its conclusion follows given H1-H3.
* **Statement-level problems in P** found by reading (not by simulation): `phi0` must be the frame functional and the statement conditional on `U`; `b > 0` is inconsistent with `n_e/N -> 0` when retention is bounded below; H1 implicitly requires information equalities (correct specification of both modules); H2 fails for the floor DGP and for misspecified degree-1 fits.
* **Pompe et al.:** statements of Theorem 1 and A.1-A.7 and Section 2.4 read from the full text; no assumption was shown to fail; the project model is outside the literal i.i.d.-pair setting (module 2 depends on the whole catalogue).
* **Track A/Gate 7-8 finite-model results** (exact formulas, exact coverage tables, cut vs joint in a two-sample capture-recapture-type model) are exact for that finite model but are known-type or elementary and tied to a different, simplified model than the redshift pipeline.

## 2. What remains mathematically unproved?
1. H1 for the catalogue-conditional cut posterior: BvM/Laplace for a module-2 likelihood indexed by the realised catalogue, uniformly over catalogues; ULLN for that family.
2. Hadamard differentiability of `phi -> h*(theta0, phi)` and a CLT for the thinned plug-in host-law functional (infinite-dimensional), with `Sigma_c` as the design variance given `U`.
3. `beta(h;theta)` bounded away from zero over the relevant parameter region (A.4/A.6/A.7).
4. Coverage of the cut posterior in the realised-catalogue conditional setting for `h0` (shown only to be bias-dominated when `b > 0`) and for `h*(theta0, C)`.
5. Any statement outside correct specification (misspecified selection family), which P excludes.
6. Finite-sample behaviour (n_det 30-250, n_val up to 1000): everything above is asymptotic.
7. Whether the cut is calibrated, over-covers or under-covers in the project's actual regimes (no cut arm has ever been run on the full pipeline).

## 3. Does Proposition P provide a new contribution or mainly restate existing theory?
**Mainly restates existing theory.** It composes Pompe et al.'s independent-sample cut variance (Section 2.4, eq. (14)) with the delta method for an estimated nuisance and the omitted-variance coverage formula, the same structure as the estimated-propensity variance term `b'Db` in Chen-Li-Wu's Theorem 1. docs/10, docs/12 and docs/15 reached the same verdict; my reading agrees on the sources read (Pompe's proofs, Chen-Li-Wu's appendix, Wang-Kim-Yang, and Tan-Nott-Frazier are unread, so this is a defensible-on-evidence, not a closed, judgment). The audit adds sharper conditions (section 3 issues 1, 2, 4, 8 of the theory audit) but these tighten a corollary; they are not a new theorem.

## 4. Strongest defensible research question
Not "does P hold" but a modular-inference question that P motivates and the repo can answer:

> **In a validation-sample-corrected incomplete-catalogue model with a plug-in catalogue host law, how does the cut posterior for `H0` compare, in finite samples and under realistic selection-model misspecification, with the joint and plug-in posteriors, and does propagating catalogue-generation uncertainty (a third modular stage, for example a catalogue-resampling or Poisson-bootstrap step in the spirit of PBMI) restore nominal coverage of `H0` when the catalogue-noise variance share `rho` is not negligible?**

Why this and not P: (i) it requires the cut arm that does not exist; (ii) it separates the two failure sources (feedback versus unmodelled catalogue noise); (iii) it tests the regime where theory is silent (misspecified selection family, finite samples); (iv) the correction step is a method, so a result could be a methodological contribution even though P itself is a corollary. Candidate sub-questions: the size of `rho` for the project's DGP (a delta-method calculation); whether a catalogue-resampling stage is needed or `rho` is negligible; whether cut versus joint matters at `a = n_e/n_v` of practical size.
Risk: the third-stage correction is close to existing nuisance-propagation ideas (Liao-Zigler; Morikawa et al. flag it as their own next step), so novelty must be established by literature search *before* investment.

## 5. Is the project worth continuing toward a paper?
**Not yet established; conditional.** Evidence against: Gate A found no original theorem; P is a corollary; the exact finite-model results are classical-type; the only demonstrated defect is an implementation labelling issue; and the observed effect size (one dataset) is modest (mean shift 0.5 on an sd of 4.6). Evidence for: a real, narrow, unanswered *empirical-methodological* question (is the cut or joint better calibrated here, and is catalogue noise material) that is cheap to answer partially by exact/numerical calculation before any heavy simulation. My assessment: **a methods paper in a Bayesian-methodology journal is not currently supported; a benchmark/expository note or a negative-result study is supported; a methodological contribution is possible only if the minimum work below shows an effect that existing theory does not already explain.** If it does not, recommend stopping or redirecting.

## 6. Minimum additional work that would justify proceeding (ordered; each needs owner approval where it runs code)
1. **Read Pompe's proofs and Appendix B/C from the owner-supplied PDF** and finish the assumption table (no code). Decides whether an extension to catalogue-indexed module 2 is routine.
2. **Targeted literature search** specific to: cut/modular posteriors with estimated/plug-in selection or propensity stages; propagating design-stage uncertainty (Liao-Zigler, Morikawa et al.); finite-population/validation-sample nuisance propagation; dark-siren catalogue-incompleteness treatments (to know what the astrophysics literature already does). Without this, no novelty claim can be made.
3. **Numerical (non-simulation) computation of `rho`** for the repo's DGP via the delta method, plus restating P conditional on `U` (analytic, small compute). If `rho` is negligible, the catalogue-noise question collapses and the project should be redirected.
4. **A cut arm on a new branch, with unit/analytic/normalisation tests** (reduces to joint when `Z` is constant; reduces to plug-in at one node; integrates to 1; matches the closed-form Gaussian toy in `trackb_toy/`), then the existing diagnostic reproduced on the cut arm with fixed seeds.
5. **A small, pre-specified, cost-estimated pilot** (replicated-catalogue design, separate from fixed-catalogue designs) comparing plug-in/cut/joint, only after steps 1-4 and explicit approval and cost estimate.
Stop rule: if step 2 finds the cut-with-nuisance-propagation question already answered, or step 3 shows negligible `rho` and the cut-joint gap is negligible, stop and write the benchmark/negative-result note.

## 7. Limits of this assessment
Literature was not searched systematically in this session; Chen-Li-Wu's appendix, Wang-Kim-Yang, Tan-Nott-Frazier, Rivest-Yauck and classical capture-recapture citations are unread or unverified (docs/22). Pompe's proofs were not read. The clone is shallow. The Phase II code reading did not run the pipeline. No claim here should be quoted as a result.
