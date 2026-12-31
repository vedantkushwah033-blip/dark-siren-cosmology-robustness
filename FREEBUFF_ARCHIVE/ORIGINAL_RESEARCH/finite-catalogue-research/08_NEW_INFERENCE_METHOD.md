# 08 — Recommended Inference Method

**Date:** 2026-12-26.  
**Status:** This is a **recommended synthesis and decision procedure**, not a new method. Every component is standard survey-sampling or two-phase estimation theory (Horvitz–Thompson 1952; Binder 1983; Särndal et al. 1992; Demnati–Rao 2004; Rao–Wu 1988; Sitter 1997; Saegusa–Wellner 2013). No novelty is claimed; see `04`.

---

## 1. What the procedure must handle

Given a dark-siren-style estimator \(\hat H\) that solves
\[
\frac1{n_e}\sum_{e=1}^{n_e}\psi(D_e;H,\hat q)=0,
\]
where \(\hat q\) is built from a galaxy catalogue with inclusion indicators \(R_i\) and event data \(D_e\), the analyst must decide:

1. the target: fixed finite parent \(P_N\) (design-based) or superpopulation \(P_0\) (model-based);
2. how the catalogue represents the parent: raw, Hájek, mass-weighted, or smoothed;
3. whether inclusion probabilities \(\pi_i\) are known, design-given, or estimated from a validation sample;
4. the dependence structure of selection: independent Bernoulli, fixed-size, stratified, clustered or spatially dependent;
5. how to combine catalogue uncertainty with event uncertainty and any validation/misspecification uncertainty.

The method below answers these in order.

---

## 2. Step-by-step procedure

### Step 0 — Declare the target and the design

State explicitly whether the inferential target is:

- **(a) Fixed-parent design-based:** the finite galaxy population actually present; the finite-population correction \((1-\pi)\) is required. The bootstrap must condition on the parent.
- **(b) Superpopulation/model-based:** the population is a draw from a larger process; the FPC must be omitted because parent variability is part of the variance. The bootstrap must resample the parent.

Do not mix (a) and (b). Experiment B2 shows that using (a)'s FPC for (b) understates the catalogue variance by about 16% and reduces coverage to 0.934.

### Step 1 — Build the catalogue measure correctly

- If inclusion probabilities \(\pi_i\) are known by design, use the **Hájek** (ratio) estimator
  \[
  \hat q_k=\frac{\sum_{i\in s\cap k}\pi_i^{-1}}{\sum_{i\in s}\pi_i^{-1}}
  \]
  or, if host probabilities are mass/luminosity-weighted,
  \[
  \hat q_k=\frac{\sum_{i\in s\cap k}m_i\pi_i^{-1}}{\sum_{i\in s}m_i\pi_i^{-1}}.
  \]
- Never use the raw histogram when selection depends on redshift, magnitude, sky or mass: Experiment D gives a bias of \(+9.66\) and Experiment H a bias of \(-24.70\).
- If \(\pi_i\) is unknown, estimate \(\hat\pi_i=\pi(W_i;\hat\theta_V)\) from a validation sample. Report the working selection model, its goodness of fit, and the validation-sample size. A wrong selection model gives bias even with the right variance (Experiment D: bias \(0.65\) from a working logistic fit; Experiment H: bright cut bias \(-46.68\)).
- Aggregate bins so that every bin has enough selected units; empty bins break smoothness and inflate the linearisation error (see `07` §8).

### Step 2 — Estimate \(H\), the event variance and the influence

1. Solve the score equation for \(\hat H\).
2. Evaluate \(J=\partial_H\bar S_{n_e}(\hat H,\hat q)\) (must be negative and bounded away from zero; if near zero, report weak identification and use profile likelihood or a weak-identification interval).
3. Event variance (conditional on the catalogue):
   \[
   \widehat V_{\rm event}=\frac{1}{n_e\,J^2}\cdot\frac{1}{n_e-1}\sum_{e=1}^{n_e}\big(\psi_e-\bar\psi\big)^2.
   \]
4. Influence vector on bins:
   \[
   \phi_k=-\frac{1}{J}\cdot\frac{1}{n_e}\sum_{e=1}^{n_e}\frac1{\hat H}\frac{w_{ek}}{\hat q_k}(g_{ek}-m_e),
   \qquad\text{centred so that }\sum_k\hat q_k\phi_k=0.
   \]
   The exact expressions are in `06` §6.4 and implemented in `sim_core.py`.

### Step 3 — Estimate the catalogue variance according to the design

Let \(\hat N\) denote the estimated parent size (or total mass, for mass-weighted catalogues).

| Design | Recommended \(\widehat V_{\rm cat}\) | Do **not** use |
|---|---|---|
| Independent Bernoulli, known \(\pi_i\), fixed parent | Diagonal HT with FPC: \(\hat N^{-2}\sum_{i\in s}(1-\pi_i)\phi_i^2/\pi_i^2\) | — |
| Independent Bernoulli, superpopulation | Same formula **without** \((1-\pi_i)\): \(\hat N^{-2}\sum_{i\in s}\phi_i^2/\pi_i^2\) | FPC version |
| Unequal \(\pi_i\), Bernoulli, known | Diagonal with \(\pi_i\) and centring at the Hájek measure; add validation term if \(\pi\) estimated | Constant-\(\pi\) version; raw catalogue |
| Fixed-size SRS | Usual unbiased SRS formula on \(\phi_i\), or jackknife | Diagonal Bernoulli formula (off by \((N-1)/N\)) |
| Stratified fixed-size | \(\sum_h N_h^2(1-f_h)s_h^2/n_h\), divided by \(N^2\) | Pooled diagonal (overestimates by 3.5× in Experiment E) |
| One-stage cluster | Cluster-total formula \(\hat N^{-2}\sum_c\) or cluster bootstrap | Diagonal (underestimates by the cluster size; ratio \(0.249\) for \(m=4\) in Experiment E) |
| General dependent design | Joint inclusion estimator
\[
\widehat V_{\rm cat}=\hat N^{-2}\sum_{i,j\in s}\frac{\hat\Delta_{ij}}{\hat\pi_{ij}}\frac{\hat\phi_i}{\hat\pi_i}\frac{\hat\phi_j}{\hat\pi_j}
\]
or design-consistent bootstrap | Diagonal formula |
| Spatial dependence | Block bootstrap or spatial design bootstrap; report block size and sensitivity | Independent-unit formulas |

Use \(\hat\Delta_{ij}=\hat\pi_{ij}-\hat\pi_i\hat\pi_j\), with \(\hat\pi_{ii}=\hat\pi_i\).

### Step 4 — Add validation-sample uncertainty

If \(\hat\pi_i=\pi(W_i;\hat\theta_V)\) with validation sample size \(n_v\), compute
\[
\widehat V_{\rm val}
=\hat g_V^\top\widehat{\operatorname{Var}}(\hat\theta_V)\hat g_V,
\qquad
\hat g_V=\frac{\partial H^*}{\partial\theta}(\hat\theta_V),
\]
and include \(2\widehat{\operatorname{Cov}}(\Delta_{\rm cat},\Delta_{\rm val})\) when the validation sample overlaps the catalogue or shares units. With independent validation and large \(n_v\), the covariance is zero and \(V_{\rm val}=O(1/n_v)\). If \(\hat\theta_V\) is obtained from a non-probability or small validation sample, report the bias sensitivity \(\partial H^*/\partial\theta\cdot(\theta-\hat\theta_V)\) over a plausible range of \(\theta\).

### Step 5 — Combine and test

\[
\widehat V_{\rm total}
=\widehat V_{\rm event}+\widehat V_{\rm cat}+\widehat V_{\rm val},
\qquad
\text{interval: }\hat H\pm z_{1-\alpha/2}\sqrt{\widehat V_{\rm total}}.
\]
Check:

- the sandwich event variance is finite and not dominated by one event;
- \(J<0\) is stable under perturbation of the catalogue weights;
- the weight effective sample size \(n_{\rm eff}=(\sum w_i)^2/\sum w_i^2\) is adequate; if \(n_{\rm eff}\lesssim50\), do not trust the first-order normal interval (Experiment H: coverage 0.70 at \(n_{\rm eff}\approx47\));
- bin counts are all non-zero; merge bins if not;
- report a sensitivity analysis under plausible selection misspecification (e.g. changing the magnitude limit or host weighting).

### Step 6 — Bootstrap alternative (two-level bootstrap)

For dependent designs, mass weighting, or nonlinear functionals, use a two-level bootstrap:

1. **Fixed-parent design-based:** keep the parent units fixed. Resample catalogue inclusion according to the design (for Bernoulli, generate \(R_i^*\sim\mathrm{Bernoulli}(\hat\pi_i)\); for stratified/cluster, resample within strata/clusters; for complex surveys use the survey bootstrap or Rao–Wu rescaled weights). Draw \(n_e\) events with replacement from the observed events (or from the fitted event model). For each replicate, recompute \(\hat q^*\) and \(\hat H^*\). Use the bootstrap variance of \(\hat H^*\).
2. **Superpopulation:** first resample the parent galaxies (cluster/block resampling if spatially dependent), then resample the catalogue within the resampled parent, then resample the events. This includes parent, catalogue and event variability.
3. Use \(B\ge999\) replicates; report bootstrap percentile or normal intervals; check that the bootstrap distribution is not dominated by a few extreme weights.
4. Do not bootstrap the event data alone: that estimates only \(\tau_e^2/n_e\) and reproduces the coverage failures in Experiments A and B.

The bootstrap is a check and fallback; for the designs where closed forms exist (independent Bernoulli, stratified, cluster SRS), the analytic formulas above are simpler and consistent with the bootstrap.

---

## 3. Decision guide

```
Is the target superpopulation?
  yes -> no FPC; resample parent in bootstrap
  no  -> fixed parent; use FPC (if Bernoulli) or design formulas

Are pi_i known by design?
  no  -> validate/estimate pi; add validation variance; check selection-model fit
  yes -> continue

What is the design?
  independent Bernoulli -> diagonal HT (with/without FPC by target)
  unequal pi, Bernoulli  -> diagonal HT with pi_i + Hajek; no constant-pi shortcut
  fixed-size             -> stratum/SRS formula or jackknife
  clustered/spatial      -> cluster-total formula, joint pi_ij, or block bootstrap
  complex                -> survey bootstrap or joint-pi linearisation

Is the weight ESS low or are bins empty?
  yes -> aggregate bins, smooth the catalogue, or report non-regular uncertainty
  no  -> Wald interval; report all assumptions
```

---

## 4. What not to do

1. Do not call the diagonal formula design-unbiased without naming independent Bernoulli sampling and known inclusion probabilities.
2. Do not add the FPC under a superpopulation target.
3. Do not use the raw catalogue under informative selection.
4. Do not treat estimated \(\hat\pi_i\) as known when \(n_v\) is small or the selection model is wrong.
5. Do not apply the diagonal formula to clustered, fixed-size or spatially dependent designs.
6. Do not expect a variance correction to remove the bias from a wrong host prior, wrong noise model or magnitude cut.
7. Do not report a Wald interval with \(J\approx0\), empty bins, or a weight ESS of order tens without a warning and a sensitivity analysis.

---

## 5. Relation to the mission's stated correction

The mission's formula
\[
\widehat V_{\rm cat}
=\hat I^{-2}\sum_{i:R_i=1}(1-\pi_i)\frac{b_i^2}{\pi_i^2}\left(\frac{\partial S}{\partial W_i}\right)^2
\]
is the diagonal Bernoulli HT estimator (5.15) after matching \(b_i,\partial S/\partial W_i\) to the influence \(\phi_i\) and the normalisation \(\hat N^2\). It is valid **only** under the conditions in row 1 of the Step 3 table. The method above keeps the formula for that case and replaces it elsewhere. The recommendation is not new; it is the standard survey-sampling toolkit applied to the dark-siren plug-in estimator.

---

## 6. What would be a genuinely new method (not delivered here)

If the goal were a JASA-level methodological contribution, one would need, for example: a new estimator that remains valid under a class of dependent selection designs without joint inclusion probabilities; a new minimax or efficiency result for finite-catalogue plug-in estimation; or a new identification-robust inference procedure when \(J\) is near zero. None of these is present in the mission's stated material, and none was invented here.
