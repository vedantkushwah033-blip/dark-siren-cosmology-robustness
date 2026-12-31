# 09 — Simulation Protocol

**Date:** 2026-12-26.  
**Code:** `code/sim_core.py`, `code/run_experiments.py`; outputs in `results/`.  
**Honest note on timing:** No simulation protocol file existed before this programme (see `00`). All experiment definitions, estimators, seeds and metrics were fixed in `run_experiments.py` before the reported runs. This document was written after the runs. Changes made after intermediate runs are listed in §5; all experiments, including failed or negative ones, are reported.

---

## 1. Environment

| Item | Value |
|---|---|
| Python | 3.15.2 |
| NumPy | 2.5.4 |
| SciPy | 1.18.1 |
| pandas | 3.1.0 |
| Matplotlib | 3.11.2 (not used for reported tables) |
| Operating system | Windows, Git Bash; deterministic seeds via `numpy.random.default_rng` |
| Working directory for runs | `finite-catalogue-research/code/` |
| Output directory | `finite-catalogue-research/results/` |

---

## 2. Core model and deterministic population quantities

- Parent redshift bin grid: \(Z=0.5\cdot\mathrm{Beta}(2,5)\), truncated to \(K=32\) equal-probability quantile bins with centres \(z_k\) and \(p_k=1/32\).
- Hubble constant \(H_0=70\ \mathrm{km\,s^{-1}\,Mpc^{-1}}\); \(c=299\,792.458\ \mathrm{km\,s^{-1}}\); \(d_k(H)=cz_k/H\).
- Noise scale \(s_{\rm rel}=0.15\) except Experiment G (varied) and Experiment H (\(s_{\rm rel}=0.2\)).
- Event data: host bin \(j\sim p\) (or mass-weighted in H); \(D_e\sim N(d_j(H_0),(s_{\rm rel}d_j(H_0))^2)\).
- Analyst likelihood as in `02` Eq. (2.3); score root found by Newton with Brent fallback (`estimate_H`).
- Fixed parent populations use equal counts \(N/K\) per bin (with remainder assigned to the first bins) so that \(\pi=1\) gives the exact parent histogram.
- Superpopulation populations draw parent bins i.i.d. from \(p\).
- Event-level population score and pseudo-true \(H^*(q)\) are computed by 32-point Gauss–Hermite quadrature over the event distribution (`population_event_arrays`, `pseudo_true`).

---

## 3. Experiments

All experiments use \(R\) Monte Carlo replicates. Seed values are in `run_experiments.py` and summarised in `12`.

| Exp. | Purpose | Design / parameters | Replicates | Metrics saved |
|---|---|---|---|---|
| **A** | Fixed-catalogue persistence and design correction | Fixed parent \(N=1600\), constant-\(\pi\) Bernoulli \(\pi=0.4\); \(n_e\in\{100,300,1000,3000\}\) | 600 | mean \(\hat H\), empirical variance, \(\operatorname{Var}(H^*(\hat q))\), mean event variance, mean diagonal catalogue variance, coverage of event-only and design intervals, MCSE |
| **B** | Joint growth and rate dominance | Fixed parent; \(N\in\{1000,2000,4000\}\); \(n_e\in\{500,2000\}\); \(\pi=0.4\) | 400 per cell | empirical variance, \(N\cdot\operatorname{Var}\), mean variance components, ratio \(V_{\rm cat}/V_{\rm event}\), coverages, MCSE |
| **B2** | Superpopulation parent and FPC | i.i.d. parent \(N=1600\); \(n_e=800\); \(\pi=0.4\); compare FPC vs no-FPC catalogue variance | 4000 | empirical variance, mean variance components, coverage with and without FPC, MCSE |
| **C** | Completeness (\(\pi\)) effect | Fixed parent \(N=1600\); \(n_e=800\); \(\pi\in\{0.1,0.2,0.4,0.7,1.0\}\) | 800 | empirical variance, \(\operatorname{Var}(H^*)\), mean components, event/design coverage, MCSE |
| **D** | Unequal \(\pi\), estimator variants, validation | Fixed parent \(N=1600\); \(n_e=800\); true \(\pi(z)=0.1+0.6\,\mathrm{expit}((z-0.14)/0.045)\); validation sample \(n_v=6000\) with working logistic fit | 500 | bias, empirical variance, mean components, event/total coverage for 5 variants, MCSE |
| **E (strata)** | Stratified fixed-size design | Fixed parent \(N=1600\), 4 strata by redshift quartile, \(n_h=160\) fixed per stratum (\(\pi=0.4\)) | 500 | empirical variance, event variance, diagonal vs stratum-correct catalogue variance, coverages, MCSE |
| **E (cluster)** | One-stage cluster SRS | \(M=400\) clusters of size \(m=4\), labels balanced over 32 bins; SRS of \(m_c=200\) clusters (\(\pi=0.5\)); events generated from the cluster-parent bin histogram | 500 | empirical variance, event variance, diagonal vs cluster-correct catalogue variance, coverages, MCSE |
| **G (nonlinearity)** | Nonlinear vs linearised catalogue variance | Configurations \((N,s_{\rm rel})=(1600,0.10),(1600,0.15),(1600,0.30),(3200,0.30)\); \(\pi=0.4\) | 600 each | empirical nonlinear variance, linearised variance, ratio, oracle plugin variance, MCSE of ratio |
| **G (event remainder)** | Second-order event remainder | Fixed catalogue \(N=1600,\pi=0.4\); \(n_e\in\{100,300,1000,3000\}\) | 300 each | RMS remainder \(|\hat H-H_{\rm lin}|\), RMS linear error, ratio |
| **H** | Synthetic realistic mock | Fixed parent \(N=4000\); magnitude+sky selection; mass-weighted hosts; \(n_e=600\); \(s_{\rm rel}=0.2\) | 400 | bias, RMSE, empirical variance, mean SE, event/total coverage for 3 variants, MCSE |

### 3.1 Metric definitions

- **Empirical variance:** sample variance of \(\hat H\) over replicates with \(n_{\rm rep}-1\) denominator.
- **Mean component variances:** mean over replicates of the per-replicate analytic values.
- **Coverage:** fraction of replicates with \(\hat H-z_{0.975}\widehat{\rm SE}\le H_0\le \hat H+z_{0.975}\widehat{\rm SE}\), using event-only SE or \(\sqrt{\widehat V_{\rm event}+\widehat V_{\rm cat}}\), as labelled.
- **Monte Carlo SE (proportion):** \(\sqrt{\hat p(1-\hat p)/n_{\rm rep}}\).
- **Monte Carlo SE (variance):** \(\hat v\sqrt{2/(n_{\rm rep}-1)}\).
- **Ratio MCSE:** delta-method approximation \((\hat\rho)\sqrt{2/(n_{\rm rep}-1)}\) when comparing two empirical variances; for coverage differences the two-proportion SE is used.
- **Effective sample size (H diagnostic):** \(n_{\rm eff}=(\sum w_i)^2/\sum w_i^2\) for the mass-weighted HT weights \(w_i=m_i/\pi_i\).

### 3.2 Decision criteria (stated in advance of interpretation)

An experiment is read as **supporting** an analytic prediction if:

1. the empirical variance is within about 2 Monte Carlo SE of the predicted sum of components, or the coverage is within about 2 MCSE of 0.95; and
2. the sign and order of magnitude of the difference match the theorem (e.g. event-only coverage falls as \(n_e\) grows; diagonal coverage falls under clustering).

A result that disagrees is reported as a disagreement; no reweighting, selection of favourable replicates, or post-hoc change of nominal level is made. No significance tests are used to decide "success".

---

## 4. Validation of the core implementation (before experiments)

Four scripts were run before the main experiments:

1. `check_core.py` — checks \(H^*(p)\approx70.0001\), finite-difference agreement with the analytic influence, event-sandwich variance and coverage at \(\pi=1\).
2. `check_core2.py` — checks score derivative and influence centring; checks numerical stability across \(H\).
3. `check_core3.py` — checks the quadrature pseudo-true solver and variance components.
4. `check_scaling.py` — checks that the nonlinear minus linearised variance ratio tends to 1 as \(N\) grows.

Outputs of the latest reruns are saved as `results/check_core*.txt` and `results/check_scaling.txt` and reported in `12`. These checks test the code, not the scientific claims.

A bug found and fixed during implementation: the first version used heteroscedastic component standard deviations that depended on the true host bin (leaking host information into the likelihood), which produced \(H^*(p)=70.92\). The corrected likelihood uses \(s_{\rm rel}\tilde d_k(H)\) for each mixture component, giving \(H^*(p)=70.0001\) and correct likelihood specification, as reported in `02` Eq. (2.3).

---

## 5. Changes and deviations after intermediate runs

All main results come from the final code and seeds. The following changes were made after inspecting earlier runs, and are disclosed here so that the reader can judge their effect:

1. **Experiment C, replicates increased from 400 to 800.** At \(R=400\), the \(\pi=1\) event-only cell had coverage 0.928 and noisy empirical variance; the diagnostic with 1200 replicates and the analytic check agreed with nominal coverage. Replicates were increased for all \(\pi\) cells, not just the noisy one. The qualitative pattern did not change.
2. **Experiment B2, replicates increased from 800 to 4000.** At \(R=800\), the difference between FPC (0.941) and no-FPC (0.955) coverage was about one MCSE. Replicates were increased to resolve the predicted direction. All cells/quantities are reported; the final result is coverage 0.934 vs 0.951 and variance sums 2.032 vs 2.456 against empirical 2.428.
3. **Experiment E, cluster design changed.** The first cluster design used \(M=50\) clusters of size \(m=32\), \(\pi=0.4\). With only 50 clusters and 32 bins, most sampled catalogues had many empty bins (simplex boundary), \(H^*(q)\) was non-smooth, and the analytic cluster formula did not match the empirical variance (empirical 31.8 vs predicted 18.2, mean \(\hat H=66.6\)); the correct-formula coverage was 0.744. That design was replaced with a balanced 400-cluster design \(m=4\), \(\pi=0.5\) with events generated from the cluster-parent histogram, which respects the theorem's interior assumption. The final design gives ratio 0.249≈1/4, correct coverage 0.952, and empirical variance close to predicted. The failed design is reported in `07` §8 as a boundary warning; it is not used to support the theorem. **Provenance note:** the preliminary values quoted here (mean 66.6, empirical variance 31.8, coverage 0.744) come from the run log of the earlier version before it was overwritten; they are not archived as a result CSV and are not independently reproducible from the current code (see `12`).
4. **Experiment H:** no change after running; the low coverage of the design-corrected variant is reported as a negative finding, not tuned away.

No experiment was dropped, no variant was removed after seeing results, and no seed was changed to improve agreement. The high-replicate reruns of B2 and C are the only precision changes.

---

## 6. What the simulations do not cover

- Real galaxy catalogues or real GW data (all synthetic).
- Joint estimation of a validation-sample selection function with a full two-phase CLT.
- Spatial dependence beyond one-stage clustering.
- Non-smooth scores, empty-bin aggregation strategies, or weak-identification interval methods.
- Alternative dark-siren pipelines (hierarchical population inference, full posterior sampling); the simulation uses a simplified Gaussian-mixture score.
- Any statement about the actual value of the Hubble constant.

---

## 7. Reproducibility commands

From `finite-catalogue-research/code/`:

```bash
python check_core.py > ../results/check_core.txt
python check_core2.py > ../results/check_core2.txt
python check_core3.py > ../results/check_core3.txt
python check_scaling.py > ../results/check_scaling.txt
python run_experiments.py A > ../results/log_A.txt 2>&1
python run_experiments.py B > ../results/log_B.txt 2>&1
python run_experiments.py C > ../results/log_C.txt 2>&1   # R=800 (default)
python run_experiments.py D > ../results/log_D.txt 2>&1
python run_experiments.py E > ../results/log_E.txt 2>&1
python run_experiments.py G > ../results/log_G.txt 2>&1
python run_experiments.py H > ../results/log_H.txt 2>&1
python run_experiments.py B2 > ../results/log_B2.txt 2>&1   # R=4000 (default)
```

**Note:** the defaults in `run_experiments.py` are `exp_C(R=800)` and `exp_B2(R=4000)`, matching the reported tables. `python run_experiments.py all` therefore matches the reported replicate counts (it does not run the check scripts or `diag_H.py`). Earlier runs used smaller defaults (C: 400; B2: 800); those were replaced by the reported higher-replicate runs (see §5).
