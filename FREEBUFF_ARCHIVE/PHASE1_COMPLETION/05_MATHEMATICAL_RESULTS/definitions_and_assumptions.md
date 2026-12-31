# Definitions and Assumptions

Date: 2026-12-31.

## 1. Finite-catalogue dark-siren model

- Parent galaxy population of size N with attributes W_i (redshift bin, sky position, luminosity).
- Catalogue inclusion indicators R_i in {0,1}, with inclusion probabilities pi_i = P(R_i = 1 | W); second-order probabilities pi_ij.
- Catalogue measure: raw histogram q_hat, Hájek-weighted q_hat, or estimated-pi Hájek.
- Events D_1,...,D_{n_e} drawn conditionally i.i.d. given the parent, with score psi(D; H, P).
- Estimator H_hat solves the mean score equation S_{n_e}(H, q_hat) = 0.
- Catalogue-dependent limit H*(P) solves the population score equation; the catalogue plug-in limit H*(q_hat) is random.

## 2. Standing assumptions (S1-S5)

- (S1) Compact parameter space Theta, H0 in its interior.
- (S2) Local identification and C^2 smoothness of P -> H*(P).
- (S3) Score regularity: continuity, integrable envelope, J = d E[psi]/dH < 0 uniformly.
- (S4) Design regularity: pi_i > 0 and a design CLT with ||q_hat - q|| = O_p(N^-1/2).
- (S5) Event sampling: conditional i.i.d., finite score variance, n_e >= 2.

## 3. Low-z H0 estimator used in the real-data pilot

- Distance model: H0 = c z / dL (Euclidean low-redshift).
- Host distribution q(z) on a finite grid or with bounded support.
- Pair-weighting posterior: pairs (i,j) of PE sample i and host j weighted by sky weight times optional factor H0/dL^3 for a flat H0 prior.
- Event-level likelihood: L(H; q) = integral p(dL | data) q(H dL / c) (H/c) / p0(dL) ddL with p0(dL) proportional to dL^2.

## 4. Contamination model for unknown completeness

- Observed catalogue redshifts follow q_obs.
- True host distribution q satisfies q = (1 - delta) q_obs + delta r, where r is an arbitrary probability distribution on the support [a, b] = [z_min, z_max], and 0 <= delta <= delta_max < 1.
- Interpretation: at most a fraction delta_max of the host mass is missing or misrepresented relative to the observed distribution, and the missing mass can sit anywhere in the allowed redshift support.
- This is the standard Horowitz-Manski contamination model.

## 5. Classification of existing mathematical results

| Result | Status |
|---|---|
| Theorem 1 (fixed-catalogue convergence and event CLT) | PROVED / KNOWN (Z-estimator theory) |
| Corollary 1.1 (persistence of catalogue variance) | PROVED / KNOWN (delta method) |
| Theorem 2 (joint rates) | PROVED / KNOWN (triangular-array CLT) |
| Theorem 3 (variance decomposition) | PROVED, exact identity (law of total variance) |
| Theorem 4 (design-based variance estimator) | PROVED / KNOWN (Horvitz-Thompson / Binder) |
| Proposition 5.1 (cluster failure) | PROVED (standard finite-population sampling) |
| Theorem 5 (second-order remainder) | PROVED under C^2 (delta method) |
| Proposition 6 (sharp contamination bounds) | PROVED here; special case of Manski bounds |
