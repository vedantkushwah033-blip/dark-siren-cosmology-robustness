# 02 — Independent mathematical reconstruction

This reconstruction is written from the statistical model, independently of the earlier `sim_core.py`. It separates exact identities, first-order approximations, asymptotic results and numerical observations. No simulation claim is presented as a theorem.

## 1. Population, catalogue, and observation model

Let the parent galaxy population be a finite set \(U=\{1,\ldots,N_p\}\), with galaxy \(i\) having true redshift bin \(k_i\in\{1,\ldots,K\}\) and attributes \(x_i\). The parent bin proportions are
\[
p_k = \frac1{N_p}\sum_{i\in U}\mathbf 1\{k_i=k\},\qquad \sum_k p_k=1.
\]
This is the **parent-population estimand** for the host-redshift distribution.

A catalogue is a random subset \(s\subseteq U\). Let \(R_i=\mathbf 1\{i\in s\}\) and let \(\pi_i=P(R_i=1\mid U)\) be the inclusion probability. Under independent Bernoulli thinning \(\pi_i=\pi\in(0,1]\) and \(R_i\) are independent. Under cluster/tile sampling, units in the same cluster share a selection indicator; \(\pi_i\) is then only the marginal inclusion probability and independence fails. Define the **realised-catalogue host distribution** as
\[
\widehat q_k=\frac{\sum_{i\in U}R_i w_i\mathbf 1\{k_i=k\}}{\sum_{i\in U}R_i w_i},\qquad w_i=\frac1{\pi_i}
\]
(Hájek form; the HT form replaces the denominator by \(N_p\)). The realised-catalogue estimand is \(H^*(\widehat q)\) defined below, or equivalently the estimator formed from the realised catalogue. This distinction is essential: the target is \(H_0\) under \(p\), while the catalogue contributes a random \(\widehat q\).

Each GW event \(e=1,\ldots,n_e\) has a distance datum \(D_e\) (here a GW luminosity-distance/redshift proxy). Conditional on host bin \(k\), the event likelihood is
\[
\ell_{ek}(H)=L(D_e\mid k,H),
\]
and with host distribution \(q\),
\[
L_e(H;q)=\sum_{k=1}^K q_k\ell_{ek}(H).
\]
The event score is \(\psi_e(H;q)=\partial_H\log L_e(H;q)\), and the **weighted dark-siren likelihood** is \(\prod_e L_e(H;\widehat q)\). The estimator \(\widehat H\) solves the score equation
\[
\bar\psi(H;\widehat q)=\frac1{n_e}\sum_{e=1}^{n_e}\psi_e(H;\widehat q)=0.
\]
The **pseudo-true value** \(H^*(q)\) is the root of the corresponding population score
\[
S(H;q)=\mathbb E_{\text{event law}}[\psi_e(H;q)]=0.
\]
In the synthetic model \(D_e = d_k(1+\epsilon_e)\), \(d_k=c z_k/H\), \(\epsilon_e\sim N(0,\sigma_{\rm rel}^2)\); the event law is exactly a finite mixture once generated. \(H^*(p)=H_0\) in the synthetic population (up to quadrature error).

## 2. Score derivative, information and influence

Fix \(q\). Let
\[
J(H;q)=\partial_H S(H;q)=\mathbb E[\partial_H\psi_e(H;q)].
\]
At a regular isolated root \(H=H^*(q)\), \(J(H^*;q)<0\) is the negative Fisher-type sensitivity of the mean score. For the event average, if \(\psi_e\) are independent conditional on \(q\),
\[
\operatorname{Var}(\widehat H\mid\widehat q \text{ fixed}) \approx \frac{\operatorname{Var}\{\psi_e(H^*(\widehat q);\widehat q)\}}{n_e J^2}.
\]
This is a first-order (delta-method) result; it is an asymptotic approximation as \(n_e\to\infty\), not an exact distributional identity.

For the catalogue distribution, define the component scaled derivatives
\[
g_{ek}(H)=H\,\partial_H\log\ell_{ek}(H),\qquad
m_e(H;q)=\sum_k w_{ek}g_{ek}=H\psi_e(H;q),\qquad w_{ek}=\frac{q_k\ell_{ek}(H)}{L_e(H;q)}.
\]
Because \(\partial_{q_k}L_e=\ell_{ek}\) and \(\partial_{q_k}w_{el}=\delta_{kl}w_{el}/q_k-w_{el}w_{ek}/q_k\),
\[
H\,\partial_{q_k}\psi_e
=\partial_{q_k}m_e
=\frac{\ell_{ek}(H)}{L_e(H;q)}\,g_{ek}-m_e\,\frac{\ell_{ek}(H)}{L_e(H;q)}
=\frac{\ell_{ek}(H)}{L_e(H;q)}\big(g_{ek}-m_e\big).
\]
Therefore
\[
D_k(H;q)=\partial_{q_k}S(H;q)
=\mathbb E\!\left[\frac{1}{H}\frac{\ell_{ek}(H)}{L_e(H;q)}\big(g_{ek}-m_e\big)\right]
=\mathbb E\!\left[\frac{w_{ek}}{q_k}\frac{g_{ek}-m_e}{H}\right]
=\mathbb E\!\left[\frac{\ell_{ek}}{L_e}\frac{g_{ek}-m_e}{H}\right].
\]
This matches the implementation factor `fac = (K_scaled/Z)*(g-m)/H` in `core.py`. Then the **centred influence of bin \(k\) on \(H^*(q)\)** is
\[
\phi_k(q)=-\frac{D_k(H^*(q);q)}{J(H^*(q);q)}-\sum_{l}p_l\left[-\frac{D_l(H^*(q);q)}{J(H^*(q);q)}\right],
\]
which satisfies \(\sum_kp_k\phi_k=0\). The centring removes the component in the direction of a constant shift of all \(q_k\), because \(\sum_k\delta q_k=0\). The first-order catalogue perturbation is
\[
H^*(\widehat q)-H^*(p)\approx\sum_k\phi_k(p)(\widehat q_k-p_k).
\]
**Sign and scaling:** \(J<0\), so the sign of \(\phi\) is the sign of \(D_k\); a bin whose likelihood component raises the score increases \(H^*\) if its influence is positive. The approximation scales linearly in the bin perturbation \(\widehat q-p\); for fixed-parent Bernoulli sampling with constant \(N_p,\pi\),
\[
\widehat q_k-p_k=\frac{1}{N_p}\sum_{i\in U}\left(\frac{R_i}{\pi}-1\right)\mathbf 1\{k_i=k\}+O_p(N_p^{-1})
\]
(up to ratio-normalisation terms; exact for the HT form), and therefore
\[
H^*(\widehat q)-H^*(p)\approx \frac{1}{N_p}\sum_{i\in U}\left(\frac{R_i}{\pi}-1\right)\phi_{k_i}(p).
\]
This is the discrete analogue of the requested expression \(\widehat H-\widetilde H\approx I^{-1}\sum_i \partial S/\partial W_i (W_i-b_i)\), with \(I^{-1}=(-J)^{-1}\) and the bin/unit influence \(\partial S/\partial W_i\) combining \(D_k\) and normalisation terms. The sign in the requested display depends on how \(\partial S/\partial W_i\) is defined; for our score \(S\) with \(J<0\), \(\phi=-D/J\), so the negative sign is mandatory.

**Exact identity vs approximation.** For a finite population, the expectation over Bernoulli \(R_i\) of the linear expression is zero and its variance is exactly
\[
\operatorname{Var}\!\left[\frac{1}{N_p}\sum_{i\in U}\left(\frac{R_i}{\pi}-1\right)\phi_{k_i}\right]
=\frac{1-\pi}{\pi N_p}\sum_k p_k\phi_k^2
=\frac{1-\pi}{\pi N_p}\,\mathbb E_p[\phi^2].
\]
This identity is exact for the linear functional. Its use for \(H^*(\widehat q)\) is a first-order approximation with a remainder.

## 3. Second-order remainder

Let \(\delta=\widehat q-p\) with \(\sum_k\delta_k=0\). A second-order Taylor expansion gives
\[
H^*(q+\delta)-H^*(q)=\sum_k\phi_k(q)\delta_k+\frac12\delta^\top B(q)\delta+O(\|\delta\|^3),
\]
where \(B\) contains second derivatives of \(S\) and \(J\). Under standard sampling with \(N_p\to\infty\), \(\delta=O_p(N_p^{-1/2})\), so the linear term is \(O_p(N_p^{-1/2})\) and the quadratic remainder is \(O_p(N_p^{-1})\). The variance of the quadratic term contributes at order \(N_p^{-2}\), which is smaller than \(N_p^{-1}\), but its mean (a curvature bias) is order \(N_p^{-1}\) and can bias \(H\) and the variance when \(\phi\) is large or the grid is coarse. Similarly, expanding the event estimator around \(\widehat q\) gives
\[
\widehat H-H^*(\widehat q)=-\frac{\bar\psi(H^*;\widehat q)}{J(H^*;\widehat q)}+O_p(n_e^{-1}),
\]
and cross terms between event and catalogue randomness are order \(n_e^{-1/2}N_p^{-1/2}\). A rigorous control of the quadratic remainder requires uniform bounds on \(B\), \(J^{-1}\) and a compact root interval; these are **assumed regularity conditions**, not proved here for arbitrary dark-siren likelihoods. The simulations show that the linearised variance ratio is close to one in the tested regimes but that nonlinear and small-\(n_e\) failures can occur (Stage V/VI are designed to detect them).

## 4. Variance decomposition

Combining the two first-order errors,
\[
\widehat H-H_0
=\underbrace{\{H^*(\widehat q)-H^*(p)\}}_{\text{catalogue}}
+\underbrace{\{\widehat H-H^*(\widehat q)\}}_{\text{events}}
\approx \frac{1}{N_p}\sum_i \left(\frac{R_i}{\pi}-1\right)\phi_{k_i}
-\frac{1}{n_eJ}\sum_e\psi_e .
\]
For independent Bernoulli thinning and independent events,
\[
\operatorname{Var}(\widehat H)\approx
\frac{1-\pi}{\pi N_p}\,\mathbb E_p[\phi^2]
+\frac{1}{n_e}\frac{\operatorname{Var}(\psi)}{J^2}
=:V_{\mathrm{cat}}+V_{\mathrm{event}}.
\]
Thus \(V_{\mathrm{cat}}\propto N_p^{-1}\) and \(\mathrm{SD}_{\mathrm{cat}}\propto N_p^{-1/2}\), while \(V_{\mathrm{event}}\propto n_e^{-1}\). The crossover event count where the two terms are equal satisfies
\[
n_e^* \approx \frac{\operatorname{Var}(\psi)/J^2}{V_{\mathrm{cat}}} \approx \frac{N_p\pi}{1-\pi}\,\frac{\operatorname{Var}(\psi)/J^2}{\mathbb E_p[\phi^2]}.
\]
This prediction is an asymptotic first-order statement; the crossover in finite samples must be estimated with Monte Carlo uncertainty around it.

A practical plug-in catalogue variance uses \(\widehat q\) and \(\widehat\phi\) at \(\widehat H\):
\[
\widehat V_{\mathrm{cat,d}}
=\frac{1-\pi}{\pi N_p}\sum_k\widehat q_k\widehat\phi_k^2
\quad\text{or, in selected-unit form,}\quad
\sum_{i\in s}\frac{1-\pi}{\pi^2N_p^2}\widehat\phi_{k_i}^2 .
\]
The event variance is \(\widehat V_{\mathrm{event}}=\widehat{\operatorname{Var}}(\widehat\psi_e)/(n_e\widehat J^2)\) with \(\widehat J=\partial_H\bar\psi\). These are delta-method variance estimators, not exact finite-sample confidence distributions.

## 5. Cluster sampling and cluster variance

Suppose the population is partitioned into \(M\) clusters (here redshift bins are cluster attributes; clusters are the sampling units) and a simple random sample of \(m_c\) clusters is taken, with \(m\) galaxies per cluster. Let \(R_c\) be the cluster inclusion indicator with \(\pi=m_c/M\) and \(f=m_c/M\). For equal cluster size and \(q\) estimated from cluster-level bins, the linearised perturbation is, to first order,
\[
\widehat H-H^*\approx \frac{1}{m_c}\sum_{c\in s}\big(\phi_{k_c}-\bar\phi\big),
\]
where \(\phi_{k_c}\) is the bin influence of cluster \(c\)'s bin. Hence
\[
\operatorname{Var}(\widehat H) \approx (1-f)\frac{S_\phi^2}{m_c},
\qquad S_\phi^2=\frac{1}{M-1}\sum_{c=1}^M(\phi_{k_c}-\bar\phi)^2.
\]
The **whole-block** (cluster) variance estimator uses the standard SRS without-replacement form for the sample mean:
\[
\widehat V_{\mathrm{block}}=(1-f)\frac{s_{\phi,s}^2}{m_c},
\qquad s_{\phi,s}^2=\frac{1}{m_c-1}\sum_{c\in s}(\widehat\phi_{k_c}-\bar{\widehat\phi}_s)^2.
\]
(Dividing by \(m_c\), not \(m_c^2\), follows because the linearised \(H^*\) is an average over selected clusters; multiplying \(\phi\) by a cluster size would cancel through the same average.) The **cluster jackknife** deletes one cluster at a time and applies
\[
\widehat V_{\mathrm{JK}}=(1-f)\frac{m_c-1}{m_c}\sum_{c\in s}
(\widehat H^{*(-c)}-\overline{\widehat H^*})^{2}.
\]
The **cluster bootstrap** resamples clusters with replacement, recomputes \(\widehat H^{*(b)}\), and uses
\[
\widehat V_{\mathrm{boot}}=(1-f)\widehat{\operatorname{Var}}_b(\widehat H^{*(b)}).
\]
These formulas are designed for a linearised functional; applying them to the nonlinear score root adds a nonlinear remainder of the same status as in Section 3. The independent Bernoulli diagonal estimator instead treats all \(m_cm\) galaxies as independent and underestimates the cluster variance by roughly a factor \(1/m\) when within-cluster influence is perfectly correlated (here all galaxies in a cluster share a bin). That failure is a theoretical prediction of cluster sampling, not an empirical surprise.

## 6. Assumptions required by each result

1. **Regular likelihood:** \(L_e(H;q)>0\) in a compact \(H\) interval, twice differentiable in \(H\), \(q_k>0\) on the relevant support; \(\psi_e\) has finite second moment.
2. **Isolated root / non-vanishing information:** \(S(H;q)\) crosses zero with \(J(H^*;q)\le -c<0\) uniformly on the root neighbourhood and there is no other root used by the solver. Multiple roots or boundary roots invalidate the first-order variance and require detection (implemented in `core.py`).
3. **Sampling regularity:** \(\pi_i>0\); for Bernoulli thinning, independent \(R_i\); for cluster sampling, independent cluster indicators and known cluster inclusion; no unmodelled dependence between galaxy attributes and inclusion beyond the stated \(\pi_i\). If \(\pi_i\) is estimated, its own uncertainty is not included here (Paper 2).
4. **Quadrature/implementation:** population expectations are evaluated by adequate quadrature; finite-grid binning replaces continuous redshift; tolerances and convergence checks are recorded.
5. **Asymptotics:** first-order variance is asymptotic in \(n_e\) and \(N_p\); the identity for the linear functional is exact, the approximation for \(H^*(\widehat q)\) needs the remainder control above.

## 7. What is proved, derived, approximate, or observed

- **Exact algebra / identities:** score equation; definition of \(\psi_e\), \(J\), \(D_k\), \(\phi_k\), centring; exact linear-functional variance under independent Bernoulli sampling; decomposition of the linearised error.
- **First-order approximations (delta method):** \(H^*(\widehat q)-H^*(p)\approx\sum\phi_k\delta_k\); event variance; total variance \(V_{\mathrm{cat}}+V_{\mathrm{event}}\); plug-in variance estimators; cluster block/jackknife/bootstrap targeted at the linearisation.
- **Asymptotic statements:** orders \(O_p(N_p^{-1/2})\), \(O_p(n_e^{-1/2})\), quadratic remainder \(O_p(N_p^{-1})\); crossover scaling \(n_e^*\propto N_p\) under fixed \(\pi\) and fixed host distribution.
- **Numerical observations (to be reported in Stages III–VI):** quadrature convergence; finite-difference agreement with \(\phi\); direct agreement of the second implementation with the old code; empirical vs estimated variance ratios; coverage; failed-fit rates; crossover CIs; stress-test degradation. These are simulation-specific, not theorems.
