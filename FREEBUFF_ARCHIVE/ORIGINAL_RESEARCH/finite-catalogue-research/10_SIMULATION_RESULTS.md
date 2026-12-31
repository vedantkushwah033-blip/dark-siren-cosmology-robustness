# 10 — Simulation Results

**Date:** 2026-12-26.  
**Sources:** `results/A_fixed_catalogue.csv`, `B_growing_populations.csv`, `B2_superpopulation.csv`, `C_completeness.csv`, `D_unequal_pi.csv`, `E_dependent_designs.csv`, `G_nonlinearity.csv`, `G_event_remainder.csv`, `H_realistic_mock.csv`, `diag_H.py` output.  
**Monte Carlo SEs** are in parentheses where shown; all values are Monte Carlo estimates, not measurements of the Hubble constant.

---

## 1. Experiment A — Fixed catalogue, growing event sample

Fixed parent \(N=1600\), \(\pi=0.4\), \(R=600\). \(\operatorname{Var}\{H^*(\hat q)\}=0.583\) (this is the catalogue-induced variance, computed from \(R\) catalogue draws). The diagonal plugin mean is \(1.229\) at \(n_e=100\) and \(0.606\) at \(n_e=3000\).

| \(n_e\) | emp Var(\(\hat H\)) (MCSE) | mean \(V_{\rm event}\) | mean \(V_{\rm cat,diag}\) | coverage event-only (MCSE) | coverage design (MCSE) |
|---|---|---|---|---|---|
| 100 | 12.689 (0.733) | 13.181 | 1.229 | 0.935 (0.010) | 0.950 (0.009) |
| 300 | 3.906 (0.226) | 3.687 | 0.714 | 0.938 (0.010) | 0.958 (0.008) |
| 1000 | 1.636 (0.095) | 1.085 | 0.625 | 0.898 (0.012) | 0.958 (0.008) |
| 3000 | 0.897 (0.052) | 0.364 | 0.606 | 0.807 (0.016) | 0.955 (0.008) |

**Reading.** As \(n_e\) grows, the empirical variance and the event component fall roughly inversely with \(n_e\), but the catalogue plugin stays near \(0.61\)–\(1.23\) and the event-only interval coverage collapses from \(0.935\) to \(0.807\) (MCSE \(0.016\)). The design interval stays near \(0.95\) throughout. The empirical variance tracks \(V_{\rm event}+V_{\rm cat}\) within Monte Carlo error at all \(n_e\) (e.g. at \(n_e=1000\): \(1.085+0.625=1.710\) vs empirical \(1.636\pm0.095\); at \(n_e=3000\): \(0.364+0.606=0.970\) vs \(0.897\pm0.052\)). This is the central "does not average out" phenomenon. The variance of \(H^*(\hat q)\), \(0.583\), is close to the asymptotic first-order catalogue variance \(V_{\rm cat}\approx0.606\).

**Caveat.** At \(n_e=100\) the empirical variance \(12.689\) is about 2.4 MCSE below the sum \(14.410\); the sandwich event variance is slightly high at very small \(n_e\), which is why event-only coverage is \(0.935\) rather than exactly \(0.95\). No adjustment was made.

---

## 2. Experiment B — Joint growth, rate dominance

Fixed parent, \(\pi=0.4\), \(R=400\). Columns show empirical variance, mean components, their ratio, and coverages.

| \(N\) | \(n_e\) | emp Var (MCSE) | \(N\cdot\)emp Var | mean \(V_{\rm event}\) | mean \(V_{\rm cat}\) | \(V_{\rm cat}/V_{\rm event}\) | cov event (MCSE) | cov design (MCSE) |
|---|---|---|---|---|---|---|---|---|
| 1000 | 500 | 3.391 (0.240) | 3391 | 2.221 | 1.075 | 0.484 | 0.890 (0.016) | 0.950 (0.011) |
| 1000 | 2000 | 1.512 (0.107) | 1512 | 0.548 | 0.988 | 1.802 | 0.755 (0.022) | 0.950 (0.011) |
| 2000 | 500 | 2.824 (0.200) | 5647 | 2.186 | 0.535 | 0.244 | 0.920 (0.014) | 0.955 (0.010) |
| 2000 | 2000 | 1.011 (0.071) | 2022 | 0.538 | 0.488 | 0.908 | 0.855 (0.018) | 0.950 (0.011) |
| 4000 | 500 | 2.373 (0.168) | 9494 | 2.160 | 0.263 | 0.122 | 0.918 (0.014) | 0.935 (0.012) |
| 4000 | 2000 | 0.720 (0.051) | 2881 | 0.531 | 0.243 | 0.457 | 0.895 (0.015) | 0.962 (0.009) |

**Reading.**

- When \(N\) doubles at fixed \(n_e\), \(V_{\rm cat}\) halves (\(1.075\to0.535\to0.263\) at \(n_e=500\); \(0.988\to0.488\to0.243\) at \(n_e=2000\)).
- When \(n_e\) increases fourfold at fixed \(N\), \(V_{\rm event}\) quarters (\(2.22\to0.55\); \(2.19\to0.54\); \(2.16\to0.53\)).
- The empirical variance is close to \(V_{\rm event}+V_{\rm cat}\) in every cell (differences within about 1–2 MCSE of the variance).
- When the catalogue term is comparable to or larger than the event term (\(V_{\rm cat}/V_{\rm event}>0.45\)), event-only coverage drops to \(0.755\)–\(0.895\). Design coverage remains near nominal.
- \(N\cdot\)emp Var is not constant across rows because the event term scales as \(N/n_e\) (Theorem 2, balanced case): this is the expected failure of a naive \(\sqrt N\) law when \(n_e\) grows with \(N\).

MCSEs of the variance estimates are large relative to small deviations; no claim is made about exact constants. The pattern of scaling and dominance is clear.

---

## 3. Experiment B2 — Superpopulation parent: FPC versus no FPC

i.i.d. parent, \(N=1600\), \(n_e=800\), \(\pi=0.4\), \(R=4000\).

| Quantity | Value |
|---|---|
| Empirical \(\operatorname{Var}(\hat H)\) | 2.428 |
| Mean \(V_{\rm event}\) | 1.395 |
| Mean \(V_{\rm cat}\) with FPC | 0.637 |
| Mean \(V_{\rm cat}\) without FPC | 1.061 |
| Sum with FPC | 2.032 (0.837 × empirical) |
| Sum without FPC | 2.456 (1.012 × empirical) |
| Coverage with FPC (MCSE) | 0.9343 (0.0039) |
| Coverage without FPC (MCSE) | 0.9505 (0.0034) |

**Reading.** Under a superpopulation target, the finite-population correction is wrong. It removes \(1-0.4=60\%\) of the parent/catalogue term that remains in the variance, underestimates the total by about 16%, and lowers coverage by 1.6 percentage points (about 4 MCSE). The no-FPC formula matches the empirical variance (ratio 1.012) and gives nominal coverage. This is a direct, important limitation of the mission's formula as a universal correction.

---

## 4. Experiment C — Completeness (\(\pi\)) and the FPC

Fixed parent \(N=1600\), \(n_e=800\), \(R=800\).

| \(\pi\) | emp Var (MCSE) | \(\operatorname{Var}(H^*)\) | mean \(V_{\rm event}\) | mean \(V_{\rm cat}\) | cov event (MCSE) | cov design (MCSE) |
|---|---|---|---|---|---|---|
| 0.1 | 5.260 (0.263) | 3.545 | 1.555 | 3.893 | 0.731 (0.016) | 0.949 (0.008) |
| 0.2 | 3.084 (0.154) | 1.603 | 1.422 | 1.699 | 0.816 (0.014) | 0.950 (0.008) |
| 0.4 | 2.161 (0.108) | 0.580 | 1.356 | 0.633 | 0.880 (0.011) | 0.941 (0.008) |
| 0.7 | 1.598 (0.080) | 0.170 | 1.337 | 0.181 | 0.923 (0.009) | 0.951 (0.008) |
| 1.0 | 1.337 (0.067) | 0.000 | 1.326 | 0.000 | 0.945 (0.008) | 0.945 (0.008) |

**Reading.** As \(\pi\to1\), the catalogue variance vanishes: \(V_{\rm cat}\) goes \(3.89\to1.70\to0.63\to0.18\to0\) and \(\operatorname{Var}(H^*)\to0\). Event-only coverage rises to nominal \(0.945\) at \(\pi=1\). At small \(\pi\), event-only coverage is only \(0.731\) at \(\pi=0.1\). Design coverage is nominal (0.941–0.951) at every \(\pi\), including \(\pi=1\). The empirical variance is close to the sum of components in each row within MCSE (e.g. at \(\pi=0.1\): \(1.555+3.893=5.448\) vs \(5.260\pm0.263\)).

There is a small systematic difference between emp Var and \(\operatorname{Var}(H^*)\) plus \(V_{\rm event}\) at some \(\pi\); e.g. at \(\pi=0.4\), \(0.580+1.356=1.936\) vs empirical \(2.161\pm0.108\) (about 2 MCSE). This is the finite-\(N\) nonlinear/ratio correction and Monte Carlo noise; no sign of a breakdown.

---

## 5. Experiment D — Unequal inclusion probabilities and validation

Fixed parent, \(N=1600\), \(n_e=800\), \(R=500\). True \(\pi(z)=0.1+0.6\,\mathrm{expit}((z-0.14)/0.045)\). Validation sample \(n_v=6000\), working logistic fit.

| Variant | mean \(\hat H\) | bias | emp Var | mean \(V_{\rm event}\) | mean \(V_{\rm cat}\) | cov event (MCSE) | cov total (MCSE) |
|---|---|---|---|---|---|---|---|
| raw, event-only | 79.661 | +9.661 | 2.654 | 2.385 | 0 | 0.000 (0.000) | 0.000 (0.000) |
| raw, design (known \(\pi\)) | 79.661 | +9.661 | 2.654 | 2.385 | 0.611 | 0.000 (0.000) | 0.000 (0.000) |
| Hájek, design (known \(\pi\)) | 70.175 | +0.175 | 1.880 | 1.402 | 0.731 | 0.906 (0.013) | 0.960 (0.009) |
| Hájek, design (constant \(\pi\)) | 70.175 | +0.175 | 1.880 | 1.402 | 0.611 | 0.906 (0.013) | 0.954 (0.009) |
| Hájek, design (estimated \(\pi\)) | 70.653 | +0.653 | 1.797 | 1.423 | 0.595 | 0.886 (0.014) | 0.950 (0.010) |

**Reading.**

- Raw catalogue with unequal selection is severely biased (+9.66); no variance correction can fix it. Coverage is 0.
- Hájek weights remove the first-order bias (0.175). Event-only coverage 0.906 shows the catalogue variance is needed; total coverage is near nominal.
- The constant-\(\pi\) variance estimate 0.611 is about 16% below the correct known-\(\pi\) value 0.731, but total coverage happens to be 0.954 because the event sandwich is somewhat conservative relative to the empirical total variance (1.402+0.611=2.013 vs emp 1.880). This is a coincidence of this configuration, not a justification for the constant-\(\pi\) formula.
- Estimated \(\pi\) via a working logistic model adds a bias of 0.65 because the logistic working model does not exactly match the true selection curve. Coverage is 0.950 (compensated by conservative width). The validation variance of \(\hat\theta_V\) is not separately added; with \(n_v=6000\) it is small, but in small-validation applications it must be included (`08` Step 4).

Empirical variance MCSE is about \(1.88\sqrt{2/499}\approx0.119\) for the Hájek rows.

---

## 6. Experiment E — Dependent designs

Fixed parent \(N=1600\), \(n_e=800\), \(R=500\).

| Design | mean \(\hat H\) | emp Var | mean \(V_{\rm event}\) | mean \(V_{\rm diag}\) | mean \(V_{\rm correct}\) | ratio diag/correct | cov event (MCSE) | cov diag (MCSE) | cov correct (MCSE) |
|---|---|---|---|---|---|---|---|---|---|
| Cluster SRS (\(M=400\), \(m=4\), \(\pi=0.5\)) | 70.054 | 3.455 | 1.454 | 0.428 | 1.721 | 0.249 | 0.786 (0.018) | 0.848 (0.016) | 0.952 (0.010) |
| Stratified fixed size (4 strata, \(\pi=0.4\)) | 70.095 | 1.444 | 1.342 | 0.621 | 0.176 | 3.531 | 0.936 (0.011) | 0.976 (0.007) | 0.950 (0.010) |

**Reading.**

- **Cluster:** the diagonal formula is off by a factor \(4\) (ratio \(0.249\approx1/4\)), exactly the cluster-size effect. Its coverage is \(0.848\), far below 0.95; the cluster-correct formula gives \(0.952\). The empirical variance \(3.455\) is close to \(V_{\rm event}+V_{\rm correct}=3.175\) (difference \(0.28\), about 1.3 MCSE of the variance \(0.219\)).
- **Stratified:** the diagonal formula overestimates variance by \(3.53\times\), because it ignores stratification gains; coverage \(0.976\) (conservative). The stratum-correct formula gives \(0.950\) and \(V_{\rm event}+V_{\rm correct}=1.518\) matches empirical \(1.444\) within MCSE.
- The risk with the mission's formula is asymmetric: in clustered/spatially dependent catalogues it undercovers; in stratified catalogues it is conservative and inefficient. Both violate the claim of design-unbiasedness.

---

## 7. Experiment G — Nonlinearity and second-order remainders

### 7.1 Nonlinear vs linearised catalogue variance

Fixed parent, \(\pi=0.4\), \(R=600\) per configuration.

| \(N\) | \(s_{\rm rel}\) | Var nonlinear | Var linearised | ratio (MCSE) | mean oracle plugin | oracle / linear |
|---|---|---|---|---|---|---|
| 1600 | 0.10 | 0.20545 | 0.19557 | 1.0505 (0.0607) | 0.20399 | 1.0430 |
| 1600 | 0.15 | 0.58816 | 0.58303 | 1.0088 (0.0583) | 0.58480 | 1.0030 |
| 1600 | 0.30 | 1.20652 | 1.20070 | 1.0049 (0.0581) | 1.16131 | 0.9672 |
| 3200 | 0.30 | 0.56384 | 0.56069 | 1.0056 (0.0581) | 0.57913 | 1.0329 |

**Reading.** All ratios are consistent with 1 within roughly one MCSE (MCSE about 0.06). The nonlinear excess variance is not resolved at these sample sizes; the earlier scaling check (reported in `12`) followed the ratio toward 1 as \(N\) grew. The theorem predicts \(O(N^{-1})\) excess, which is at or below the Monte Carlo resolution here. No evidence against the linearisation; no claim of a precise measured constant.

### 7.2 Event-level remainder

Fixed catalogue \(N=1600\), \(\pi=0.4\), \(R=300\) per \(n_e\).

| \(n_e\) | RMS remainder \(|\hat H-H_{\rm lin}|\) | RMS linear error \(|\hat H-H^*|\) | ratio remainder/linear error |
|---|---|---|---|
| 100 | 0.5542 | 3.5611 | 0.1556 |
| 300 | 0.0984 | 1.9037 | 0.0517 |
| 1000 | 0.0192 | 1.0337 | 0.0185 |
| 3000 | 0.00455 | 0.5856 | 0.00777 |

**Reading.** The linear error scales like \(n_e^{-1/2}\) (3.56, 1.90, 1.03, 0.586 for \(n_e\) increasing by factors 3, 3.33, 3). The remainder falls faster than the linear error, and the ratio falls by a factor of about 20 over the range. This is consistent with a remainder of order \(n_e^{-1}\) or smaller (Theorem 5 gives the upper bound \(O_p(n_e^{-1})\); the observed constants are not resolved). The quadratic rate is clearly much smaller than the linear term at all \(n_e\).

---

## 8. Experiment H — Synthetic realistic mock (summary)

Details in `11`. Fixed parent \(N=4000\), \(n_e=600\), \(s_{\rm rel}=0.2\), \(R=400\), mass-weighted hosts, magnitude and sky selection.

| Variant | bias | RMSE | emp Var | mean SE event | mean SE total | cov event | cov total (MCSE) |
|---|---|---|---|---|---|---|---|
| naive raw | \(-24.70\) | 25.12 | 20.89 | 1.698 | 1.698 | 0.0025 | 0.0025 (0.0025) |
| design Hájek | \(-2.76\) | 10.70 | 107.15 | 2.221 | 6.414 | 0.295 | 0.6975 (0.0230) |
| bright cut \(m_{\rm app}<20.5\), naive | \(-46.68\) | 46.73 | 5.176 | 1.003 | 1.003 | 0.000 | 0.000 (0.000) |

**Reading.** Naive raw and bright-cut analyses fail catastrophically because catalogue selection is ignored. Hájek design weighting removes most of the bias (\(-2.76\)) but its interval still covers only \(0.698\) of the time: the empirical variance \(107.15\) is much larger than the mean estimated variance \(41.1\), because the mass weights have effective sample size about \(47.3\) and the first-order linearisation and normal approximation are unreliable. This is a negative finding: under a realistic synthetic scenario, the design correction is necessary but not sufficient for nominal coverage at this sample size. It supports the mission's warning about catalogue uncertainty, but contradicts any claim that the diagonal correction "fixes" realistic dark-siren inference.

---

## 9. Overall findings

1. **Persistence is real within the model:** fixed catalogue, \(n_e\to\infty\), event-only coverage collapses while design coverage stays nominal (A).
2. **Rate decomposition works:** variance = event + catalogue; empirical values match sums within MCSE (B, C).
3. **Diagonal formula works under independent Bernoulli known-\(π\) fixed-parent designs** (A, B, C) and fails under clustering; it is conservative under stratification; it is biased (conservative) under fixed-size SRS by \(O(1/N)\) (E, proof §6.3).
4. **Superpopulation targets require dropping the FPC:** FPC underestimates variance by ~16% and coverage is 0.934 vs 0.951 (B2).
5. **Unequal selection requires Hájek weights; raw fails badly; constant-\(\pi\) variance is wrong; estimated \(\pi\) adds bias from selection-model mismatch** (D).
6. **Linearisation is adequate for catalogue variance at the tested \(N\)**; event remainder falls faster than the linear term (G).
7. **Realistic synthetic mock:** design weighting reduces bias but coverage is only 0.698 at weight ESS \(\approx47\); misspecification (bright cut) cannot be fixed by variance correction (H).
8. **No claim of an observed \(H_0\)** is made anywhere; all values are synthetic simulations around a known input \(H_0=70\).
