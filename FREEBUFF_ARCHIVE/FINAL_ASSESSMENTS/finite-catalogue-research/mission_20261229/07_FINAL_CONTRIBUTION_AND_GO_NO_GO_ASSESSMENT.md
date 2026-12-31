# 07 — Final contribution assessment and publication decision

Date: 2026-12-29. Evidence base: reports 00–06, independent code and results in this mission directory. All new evidence is synthetic; no observational validation was possible.

## 1. Six questions, answered explicitly

### Q1. Is the mathematical contribution genuinely new?

**No.** The weighted dark-siren likelihood and inverse-inclusion weighting are established (Farr 2019; Fishbach et al. 2019; Gair et al. 2023). The score-root estimator, influence function, delta-method catalogue variance and event variance are applications of standard estimating-equation and survey-sampling linearisation (Horvitz–Thompson 1952; Isaki–Fuller 1982; Binder 1983, 1996; Demnati–Rao 2004). Cluster jackknife and bootstrap are established replication methods (Rao–Wu 1988; survey-bootstrap literature). The Stage II reconstruction verifies the algebra and gives first-order approximations, not new theorems. Direct prior art on catalogue realisations exists (Kalomenopoulos et al. 2026, MNRAS 552(1), arXiv:2511.12334; abstract/metadata inspection only). The only defensible new element is a careful independent numerical verification and applied scaling/crossover evidence for this particular estimator; that is incremental.

### Q2. Does the method solve a practical problem in dark-siren cosmology?

**Not demonstrated.** Under ideal independent Bernoulli thinning the design correction works in synthetic tests: across N_p=400–6400 and n_e=100–10000 the design coverage is 0.93–0.97, while event-only coverage falls to 0.31–0.55 at large event counts (Stage IV). This is useful diagnostics. However, the correction fails under clustered selection (Stage V: diagonal coverage 0.775 at m=4; whole-block 0.900; best jackknife 0.925 but variance 8% low; no method validated), and degrades under realistic misspecification: spatial tile dependence (coverage 0.808 diagonal, 0.884 tile-block), magnitude-selection weight misspecification (bias +0.51), photo-z error (coverage 0.724 at σ_z=0.04), and combined misspecification (worst cell coverage 0.740, bias +1.91). No real catalogue or GW event data were analysed. Thus the practical case is not established.

### Q3. Is the contribution more than a routine application of established survey-sampling theory?

**No.** The linearisation identity, influence function, variance decomposition, and cluster formulas follow from standard theory. The comparison of cluster estimators on a nonlinear pipeline is a useful negative application study, but it finds the failures that cluster-sampling theory predicts and does not produce a new estimator or theorem. The old dossier's broader program (including FPC proposals and cluster corrections) did not yield a validated new method either.

### Q4. Does the method work under more than independent Bernoulli catalogue inclusion?

**No.** Stage V: diagonal Bernoulli variance collapses by ~1/m under cluster sampling (variance ratio 0.124 at m=4; coverage 0.775); whole-block linearisation understates variance by about half (ratio 0.503, coverage 0.900); cluster jackknife gives ratio 0.916 and coverage 0.925; FPC bootstrap ratio 0.750 and coverage 0.940; raw bootstrap ratio 1.499. None is reliable. Stage VI: tile-dependent inclusion raises empirical variance from 2.88 to 7.22 while diagonal stays ~0.5 (coverage 0.808); tile-block improves to 0.884 but still fails; combined magnitude+spatial misspecification gives bias up to +1.91 and coverage 0.740. The only positive non-Bernoulli result is that the tile-block estimator is valid under the correct tile-dependent design asymptotically but even there the nonlinear pipeline leaves it low in finite samples.

### Q5. Are the uncertainty estimates and intervals reliable under the tested conditions?

**Conditionally, only in the simplest synthetic regime; not generally.** Under independent Bernoulli thinning with known constant π, 32-bin equal-probability quadrature and synthetic Gaussian distance errors, design coverage is 0.93–0.97 across the main grid and 0.92–0.97 across completeness/distribution sensitivity. But: event-only coverage collapses as n_e grows; at N_p=400 the H*(q) mean has bias −0.81 (MCSE 0.09); at π=1 in Stage VI D coverage was 0.870 (3 MCSE low); cluster and misspecified designs fail as above. Conditional coverage must not be quoted as unconditional; failure rates were zero in these runs, so unconditional equals conditional here only by observation, not by assumption.

### Q6. Is the contribution sufficiently substantial for a serious statistical methodology journal?

**No.** There is no new statistical method, no new theorem, no rigorous remainder result, no real-data validation, no validated method for non-Bernoulli designs, and the key broad claims are anticipated by existing dark-siren simulation work and standard survey theory. A negative study can be publishable when it corrects a widely used practice, but here the failure of independent-unit variance under cluster sampling is textbook and the nonlinear pipeline is synthetic. It does not meet the bar for JASA/Biometrika-style methodology. A narrow applied cautionary note in an astronomy methods journal might be possible after full prior-art reading and real-data validation, but that is a different, smaller paper.

## 2. Decision

# NO-GO

for Paper 1 as proposed ("Finite-catalogue uncertainty does not average out: thinning noise in dark-siren H₀ inference and a design-based correction") as a serious statistical methodology manuscript.

Reasons, in order of weight:

1. **Lack of novelty.** Broad claims about finite-catalogue realisation effects and scaling are anticipated by dark-siren simulation literature (notably Kalomenopoulos et al. 2026, full text not yet inspected) and the mathematics is established survey-sampling linearisation. The full-text check is still required before any final external novelty statement, but the burden is not met.
2. **Mathematical contribution is standard and approximate.** The first-order perturbation is proved only under regularity assumptions; nonlinear bias at N_p=400 and under clustered/resampling estimators is visible and not controlled by a theorem.
3. **No reliable correction under non-Bernoulli designs.** Stage V finds no reliable estimator among diagonal, whole-block, jackknife and bootstrap; Stage VI finds large degradation under realistic synthetic misspecification.
4. **Insufficient practical contribution / no observational validation.** All evidence is synthetic; no real catalogue was analysed; practical utility in actual dark-siren analyses is unproven.

This is **not** a computational failure: the independent implementation is exact on identical data, the scaling slopes match theory (−0.989±0.034 for variance; −0.495±0.017 for SD), and the design intervals work under ideal Bernoulli thinning. It is a novelty and scope failure, compounded by failure of the method beyond the ideal design.

## 3. What would be needed for a future, narrower paper

- Read full texts of the direct prior art (especially Kalomenopoulos et al. 2026, Gray et al. 2022, Gair et al. 2023, Essick & Farr 2022, 2025/2026 completeness and weighting papers) and restate the contribution only if a gap remains.
- Replace the synthetic catalogue with a real galaxy catalogue and selection function (e.g., DES/Y6-like mocks and real data), with pre-registered metrics.
- Obtain a genuinely reliable cluster variance estimator on the nonlinear pipeline (larger R, e.g., R>500, to resolve 0.95 coverage; consider bootstrap variants calibrated for nonlinearity) or honestly frame the paper as a cautionary negative result.
- Resolve the small-N nonlinear bias and the π=1 event-only coverage anomaly with dedicated replications and a second-order/remainder analysis.
- Do not claim observational validation, new general theory, or novelty without those steps.

## 4. Stage VIII decision

Stage VIII (full manuscript production) is **not justified** by this NO-GO. No manuscript was produced, and no journal was contacted. The independent code, data outputs, reports and reproducibility ledger in this mission directory form the traceable package for the decision.
