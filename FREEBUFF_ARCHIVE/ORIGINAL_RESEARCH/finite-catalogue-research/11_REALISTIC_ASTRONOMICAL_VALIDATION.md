# 11 — "Realistic" Astronomical Validation

**Date:** 2026-12-26.  
**Status:** **SYNTHETIC MOCK ONLY.** No real galaxy catalogue, no real gravitational-wave event data, no real likelihood or posterior pipeline was available in the workspace or downloaded. This document does **not** report an observed \(H_0\) measurement and makes no empirical claim about the real Universe.

---

## 1. Why this is a mock and not observational validation

An observational validation of the mission's claims would require at least:

1. a real galaxy catalogue with positions, redshifts (photometric or spectroscopic), magnitudes and stellar masses, plus a documented selection function or completeness map;
2. real gravitational-wave events with distance/redshift information and a real dark-siren likelihood;
3. the actual analysis pipeline (host-galaxy weighting, catalogue marginalisation, cosmological model) used to infer \(H_0\);
4. a comparison of the design-based catalogue variance with repeated analyses under resampled or simulated catalogues.

None of these exists in the workspace. The existing `hamilton-astronomy` repository explicitly contains no astronomical model, likelihood, simulation or result (`00_EXISTING_WORK_AUDIT.md`). This programme therefore cannot make an observational validation. Building a synthetic mock is the closest available check of whether the mechanism can matter under qualitatively realistic conditions. It tests code and orders of magnitude, not the real data-generating process.

The mock is deliberately labelled "synthetic realistic" and is not a surrogate for GWTC-3/DES analyses.

---

## 2. Construction of the synthetic mock

Implemented in `build_realistic_parent` and `exp_H` in `run_experiments.py`.

**Parent population (fixed, \(N=4000\)).**

- Redshift bins: same 32 equal-probability quadrile bins as the main model, \(Z\sim0.5\,\mathrm{Beta}(2,5)\), so each bin has 125 galaxies.
- Absolute magnitude: \(M_{\rm abs}\sim N(-18.0,1.2^2)\).
- Stellar-mass proxy: \(m\propto\exp(2.3(M_{\rm abs}+18)+\varepsilon)\), \(\varepsilon\sim N(0,0.35^2)\), normalised to sum to 1 over the parent. This creates a broad, heavy-tailed mass distribution correlated with luminosity.
- Distance modulus: \(\mu=5\log_{10}d(z;H_0)+25\) with \(H_0=70\).
- Apparent magnitude: \(m_{\rm app}=M_{\rm abs}+\mu\).
- Sky clustering: 200 cluster centres uniform on a \(10\times10\) degree patch; each galaxy assigned to a random centre plus \(N(0,0.35^2)\) degree scatter in each coordinate.
- Sky completeness: \(s(x,y)=0.62+0.20\sin(2\pi x/10+0.5)+0.18\cos(2\pi y/10-0.3)\), clipped to \([0.15,1]\).
- Magnitude completeness: \(p_{\rm mag}=\mathrm{expit}((22.4-m_{\rm app})/0.55)\).
- Inclusion probability: \(\pi_i=\mathrm{clip}(p_{\rm mag}\,s(x_i,y_i),\,0.02,\,0.95)\). Bernoulli selection \(R_i\sim\mathrm{Bernoulli}(\pi_i)\), independent across galaxies conditional on the galaxy attributes. (The sky clustering induces spatial correlation in the attributes and inclusion probabilities, but the selection indicators themselves are conditionally independent; this is **not** a dependent-design simulation.)

**Events.**

- Host probability proportional to galaxy mass: bin-level host probability \(h_k=\sum_{i\in k}m_i/\sum_i m_i\). This differs from the unweighted parent bin histogram \(p_k=1/32\), so host selection is mass-weighted.
- \(n_e=600\) events; for each event, host bin \(j\sim h\), distance \(D=d_j(H_0)(1+0.2\,\varepsilon)\), \(\varepsilon\sim N(0,1)\) (\(s_{\rm rel}=0.2\)).

**Analyst variants.**

1. **naive_raw:** raw mass-weighted bin histogram from selected galaxies, event-only variance (no catalogue term).
2. **design_hajek:** Hájek-weighted mass histogram \(\hat q_k\propto\sum_{i\in s\cap k}m_i/\pi_i\), with diagonal catalogue variance \( \sum_{i\in s}(1-\pi_i)(m_i/\pi_i)^2\phi_i^2/\hat M^2\) using the true \(\pi_i\) and mass-weighted HT normalisation \(\hat M=\sum_{i\in s}m_i/\pi_i\).
3. **bright_cut_naive:** raw mass-weighted histogram restricted to \(m_{\rm app}<20.5\), event-only variance. This mimics a common practice of cutting the faint end instead of weighting.

**Replicates:** \(R=400\), seed 8808. True \(H_0=70\) used only to generate data and compute coverage; not known to the analyst in a real analysis.

---

## 3. Results

From `results/H_realistic_mock.csv` (400 reps; coverage MCSE in parentheses):

| Variant | mean \(\hat H\) | bias | RMSE | empirical Var | mean SE event | mean SE total | coverage event | coverage total (MCSE) |
|---|---|---|---|---|---|---|---|---|
| naive_raw | 45.30 | \(-24.70\) | 25.12 | 20.89 | 1.698 | 1.698 | 0.0025 | 0.0025 (0.0025) |
| design_hajek | 67.24 | \(-2.76\) | 10.70 | 107.15 | 2.221 | 6.414 | 0.295 | 0.6975 (0.0230) |
| bright_cut_naive | 23.32 | \(-46.68\) | 46.73 | 5.176 | 1.003 | 1.003 | 0.000 | 0.000 (0.000) |

**Diagnostics (`code/diag_H.py`, seed 8808).**

- Selection probability quantiles: \(q_{1\%}=0.020\), \(q_{25\%}=0.326\), median \(0.502\), \(q_{75\%}=0.663\), \(q_{95\%}=0.867\).
- Mass quantiles show a very broad distribution: \(q_{1\%}\approx1.0\times10^{-8}\), median \(\approx6.4\times10^{-6}\), \(q_{99\%}\approx4.8\times10^{-3}\), max \(\approx0.105\).
- Effective sample size of the mass weights \(m_i/\pi_i\): \((\sum w_i)^2/\sum w_i^2\approx47.3\) out of \(N=4000\). A small number of massive/bright galaxies dominates.
- Pseudo-true of the true mass histogram: \(H^*(h)=70.002\) (confirms the event and catalogue targets agree).
- Oracle linearised catalogue variance at the true mass histogram (using true \(\phi\) and full parent): \(V_{\rm cat}^{\rm oracle}\approx17.81\) (SE 4.22). Mean plug-in \(V_{\rm cat}\) over reps \(\approx34.96\); mean event variance \(\approx4.83\) for 200 diagnostic reps. Thus the plug-in variance is not small and is unstable across replicates.

---

## 4. Interpretation

1. **Naive raw catalogue fails catastrophically.** Magnitude and sky selection make the selected catalogue much shallower than the parent; using it as the host distribution biases \(H_0\) low by 24.7 (about 35% of the true value). The event-only interval has essentially zero coverage. The phenomenon is not a subtle variance issue; selection bias dominates if the catalogue representation is wrong.
2. **Design weighting removes most of the bias.** Hájek weights with true \(\pi_i\) reduce bias to \(-2.76\) (about 4% of \(H_0\)), much smaller than the naive bias. This confirms the first-order design argument qualitatively.
3. **But the first-order correction does not give nominal coverage at this sample size.** Empirical variance \(107.15\) versus mean estimated total variance \(41.1\) (ratio 2.6); coverage \(0.698\) (MCSE \(0.023\)). The effective weight sample size is only about 47, the mass distribution is heavy-tailed, and the design CLT/normal approximation is not reliable. The plug-in catalogue variance \(34.96\) is above the oracle \(17.81\) and still far below the true empirical variance, reflecting nonlinearity and heavy-tail effects in the ratio estimator at low ESS.
4. **Misspecification cannot be fixed by variance.** The bright-cut variant has a bias of \(-46.68\) and coverage 0. This is a host-distribution misspecification: cutting faint galaxies changes the effective host weights. No variance correction (diagonal or bootstrap) can repair it. It stands as a concrete illustration of the misspecification component defined in `02` §6.
5. **What this says about the mission's claim.** The synthetic mock supports the qualitative warning that catalogue uncertainty matters greatly in realistic conditions. It does **not** support the claim that the mission's design-based correction solves the problem: at a realistic-ish finite sample with mass weighting and magnitude selection, coverage remains far below nominal. The result also does not contradict Theorem 4, which assumes a design CLT and known \(\pi_i\) (here \(\pi_i\) are known, but the CLT fails at ESS 47).

---

## 5. Limits and what a real validation would need

**Limits of this mock.**

- It is entirely synthetic; the numbers (e.g. the \(-24.7\) bias) are properties of the chosen mock parameters, not estimates from data.
- The parent has only \(N=4000\) galaxies; real dark-siren catalogues have \(10^5\)–\(10^7\) galaxies, though effective host-weighted samples can still be much smaller.
- The sky clustering is in galaxy attributes, not in selection indicators; spatially dependent selection (tiling, fibre collisions, weather) is not modelled.
- The selection function is a simple product of sigmoid and sinusoid; real completeness maps are more complex.
- The event data are Gaussian distance noise around a single host; real GW events have broad, correlated distance–inclination posteriors and catalogues with photometric redshift uncertainties.
- No posterior sampling/hierarchical inference; a single score-root estimator is used.
- \(s_{\rm rel}=0.2\) is a simple Gaussian proxy for GW distance uncertainty, not a real GW likelihood.

**Minimum for an observational validation.**

1. Choose a real catalogue (e.g. GLADE+, DES Y3, Pan-STARRS, DELVE) with documented selection/completeness and a real mass/luminosity estimate.
2. Use real GW events from a public catalogue (e.g. GWTC-3) with public posterior samples or a publicly documented dark-siren likelihood.
3. Implement the actual host-weighting and \(H_0\) inference pipeline used in the field.
4. Estimate inclusion probabilities from the survey selection function or a validation sample; report the selection model and its uncertainty.
5. Compare naive, Hájek/diagonal, design-correct (joint-\(\pi\)/bootstrap) and model-based intervals by simulation-based calibration using realistic mock catalogues built from the real survey selection.
6. Report the sensitivity of the inferred \(H_0\) to catalogue weighting and host-prior choices; never present a mock result as a measurement.

Until such a validation is done, any claim that the phenomenon or its correction has been validated "under realistic astronomical conditions" is unsupported. This programme performed only a synthetic check.

---

## 6. Statement on \(H_0\)

No observed value of the Hubble constant is reported or inferred. All appearances of \(H_0=70\) in this programme are simulation inputs, used to generate synthetic data and to compute coverage. They are not measurements and must not be quoted as such.
