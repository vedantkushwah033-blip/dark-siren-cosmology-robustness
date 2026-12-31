# 14 — Final GO / NO-GO Decision

**Date:** 2026-12-26.  
**Decision scale:** A = Strong GO; B = Conditional GO with finite requirements; C = NO-GO with precise mathematical/originality reason.

---

## Final decision: **C — NO-GO**

**Precise reason (mathematical and originality):**

1. **The central variance correction is not novel.** The formula
   \[
   \widehat V_{\rm cat}
   =\frac{1}{\hat I^2}\sum_{i:R_i=1}(1-\pi_i)\frac{b_i^2}{\pi_i^2}\left(\frac{\partial S}{\partial W_i}\right)^2
   \]
   is the diagonal Horvitz–Thompson estimator of the Taylor-linearised design variance (Horvitz–Thompson 1952; Binder 1983; Särndal, Swensson and Wretman 1992; Demnati–Rao 2004). Its exact unbiasedness requires independent Bernoulli sampling with known \(\pi_i\) and a fixed influence function; with estimated influence/weights it is consistent, not exactly unbiased. It is not a new identity.
2. **The persistence and decomposition results are standard.** "Thinning noise does not average out" is the empirical-measure plug-in phenomenon: with a fixed finite catalogue, \(\hat H\to H^*(\hat P_N)\) and \(\operatorname{Var}(H^*(\hat P_N))>0\) when \(\pi<1\) and the influence is non-constant. The variance decomposition is the law of total variance plus standard two-sample Z-estimation; the joint rates follow from a design CLT combined with a conditional \(M\)-estimator CLT. This is closely related to existing two-phase weighted-likelihood theory (Saegusa–Wellner 2013; Isaki–Fuller 1982; van der Vaart 1998) and contains no new theorem for JASA.
3. **The stated formula fails outside its hidden conditions.** It fails first-order under one-stage cluster sampling (diagonal/true variance ratio \(0.249\approx1/4\) for cluster size 4; coverage \(0.848\) instead of \(0.952\)); it is biased for fixed-size SRS by \((N-1)/N\) and conservative by \(3.53\times\) under stratified fixed-size sampling; it is wrong under unequal \(\pi\) if a constant \(\pi\) is assumed; it does not apply with estimated \(\pi\) without an additional validation term; and it gives the wrong target under a superpopulation parent, where the FPC must be dropped (coverage \(0.934\) with FPC vs \(0.951\) without; empirical variance 2.428 matches \(1.395+1.061=2.456\), not the FPC sum 2.032). There is no design-unbiasedness theorem in the generality claimed.
4. **No observational validation exists.** The workspace contains no manuscript, no dark-siren code and no data (`00`). The only "realistic" validation is a synthetic mock. In that mock, naive and bright-cut catalogues fail badly (bias \(-24.7\) and \(-46.7\)), and even the design-weighted Hájek estimator has coverage \(0.698\) (MCSE \(0.023\)) because the mass-weight effective sample size is about \(47\); misspecification bias cannot be fixed by any variance correction. No observed \(H_0\) is measured or claimed.
5. **No JASA-level contribution remains after the audit.** The valid parts are a correct application/tutorial of known survey-sampling theory and a synthetic illustration of known failure modes. The claimed novel method is not new; the corrected procedure does not achieve nominal coverage in the realistic mock; and the theory lacks new theorems for dependent designs, estimated selection probabilities or weak identification.

---

## Summary of the claims and their audit status

| Claim | Status | Evidence |
|---|---|---|
| Fixed catalogue, \(n_e\to\infty\): random limit \(H^*(\hat P)\) persists | **True under stated conditions** (standard mechanism) | Theorems 1, Corollary 1.1; Experiments A, C |
| Variance = event + catalogue with rate-dependent dominance | **True** (standard decomposition) | Theorems 2, 3; Experiments B, C |
| Diagonal correction is design-unbiased | **Only for independent Bernoulli known-\(\pi\) fixed-parent designs**; false generally | Theorem 4; Prop. 5.1; Experiments D, E, B2 |
| Correction is novel | **Not supported** | `03`, `04` |
| Improved/inference procedure needed beyond diagonal correction | **True for dependent designs/estimated \(\pi\)**, but standard methods suffice | `07`, `08`; Experiment E |
| Correction works under realistic conditions | **Not supported**: synthetic mock coverage 0.698; no real validation | `11`, Experiment H |
| Real observed \(H_0\) measurement | **None** | All documents |

---

## What would change the verdict

A **GO** would require at least one of:

- a **new methodological theorem** beyond Binder (1983)/Saegusa–Wellner (2013), for example a design-robust estimator with inference under dependent selection without joint inclusion probabilities, or a new efficiency/identification result;
- **real-data validation** with a published dark-siren pipeline, real catalogue selection function and real GW events, showing the correction changes or calibrates an actual inference;
- **resolution of the negative realistic finding**: an inference procedure that achieves nominal coverage with heavy weights/low effective sample size, validated by simulation-based calibration and real data.

Absent these, the programme is a correct but non-original application of known statistics. The honest decision is **C — NO-GO for JASA**.

---

## Disposition of the research artefacts

- All new work is preserved in `finite-catalogue-research/` (deliverables `00`–`14`, code, results, hashes).
- No existing HAMILTON file, branch, commit or stash was modified, created, deleted or merged (`12`).
- The research may be reused as an applied case study after real-data validation and explicit reframing as a translation of standard survey-sampling theory, with no novelty claim.

**Final decision: C — NO-GO.**
