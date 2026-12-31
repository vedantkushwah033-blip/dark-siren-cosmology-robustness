# 02 — Formal Statistical Model

This document fixes the mathematical objects used in `05_THEOREM_STATEMENTS.md`, `06_COMPLETE_PROOFS.md`, the simulation protocol and the inference method. It is a **mission-derived reconstruction**, because no manuscript or code file exists (see `00_EXISTING_WORK_AUDIT.md`).

---

## 1. Probability space and sequences

Let \((\Omega,\mathcal F,\mathbb P)\) be a probability space carrying:

- a sequence of parent galaxy populations;
- sampling-design random variables;
- scientific event data.

We use a triangular-array convention indexed by the parent population size \(N\). The event count is \(n_e=n_e(N)\) or \(n_e\) held fixed in Regime A.

### 1.1 Parent population

Let \(\mathcal U_N=\{1,\ldots,N\}\). Each parent galaxy \(i\) has an attribute vector
\[
W_i\in\mathcal W\subseteq\mathbb R^d
\]
(for example: true redshift bin, sky position, apparent magnitude, stellar-mass proxy). Write
\[
P_N=\frac1N\sum_{i=1}^N\delta_{W_i},\qquad \mu_N(f)=\frac1N\sum_{i=1}^N f(W_i).
\]

Two parent models are distinguished throughout:

- **Fixed finite parent (design-based):** \(W_1,\dots,W_N\) are fixed numbers; randomness is only in the catalogue design \(R\) and the events. The target is a functional of \(P_N\).
- **Superpopulation parent (model-based):** \(W_1,\dots,W_N\stackrel{\text{i.i.d.}}{\sim}P_0\); the target is a functional of \(P_0\). Then \(P_N-P_0=O_p(N^{-1/2})\).

The parent-population variance component is defined only in the second model.

### 1.2 Catalogue and inclusion mechanism

Let \(R_i\in\{0,1\}\) indicate whether parent galaxy \(i\) enters the observed catalogue, and \(R=(R_1,\dots,R_N)\). The catalogue is
\[
\mathcal C_N=\{i\in\mathcal U_N:R_i=1\}.
\]
The design is the conditional law of \(R\) given \(P_N\). Define

- first-order inclusion probabilities \(\pi_i=\mathbb P(R_i=1\mid W)\), \(0<\pi_i\le1\);
- second-order inclusion probabilities \(\pi_{ij}=\mathbb P(R_i=1,R_j=1\mid W)\);
- design covariance \(\Delta_{ij}=\pi_{ij}-\pi_i\pi_j\) (with \(\pi_{ii}=\pi_i\)).

The observed catalogue measure is
\[
\hat P_N=\sum_{i=1}^N a_i\,\delta_{W_i},\qquad a_i\ge0,\ \sum_i a_i=1,
\]
where \(a_i\) is chosen by the analyst. Three leading choices are:

| Name | \(a_i\) | Target under design |
|---|---|---|
| Raw catalogue | \(R_i/\sum_j R_j\) | Selected-population law |
| Horvitz–Thompson (HT) | \(R_i/\pi_i \,/\, \sum_j R_j/\pi_j\) on support | \(P_N\) (ratio/Hájek form) |
| Estimated-\(\pi\) | \(R_i/\hat\pi_i \,/\, \sum_j R_j/\hat\pi_j\) | \(P_N\) only if \(\hat\pi_i\to\pi_i\) under design |

A **validation sample** is a separate sample \(V_N\) of size \(n_v\) drawn from the parent population with known (or observed) inclusion status, used to estimate the selection function \(\theta\mapsto\pi(\cdot;\theta)\). It induces an estimator \(\hat\pi_i=\pi(W_i;\hat\theta_V)\).

### 1.3 Scientific-event process

Scientific observations are \(D_1,\dots,D_{n_e}\), conditionally independent given the parent population (and given the catalogue for the analyst's likelihood). Their true conditional law is \(G_0\) (written \(G_0^{(N)}\) when it depends on \(P_N\)). We assume the event law does not depend on the design indicators \(R\) given the parent population and \(H_0\).

The analyst specifies a score function
\[
\psi(D;H,P),\qquad H\in\Theta\subseteq\mathbb R,\quad P\in\mathcal P(\mathcal W),
\]
where \(P\) is a catalogue measure. Let
\[
\bar\psi(H,P)=\int \psi(D;H,P)\,dG_0(D),\qquad
\bar S_{n_e}(H,P)=\frac1{n_e}\sum_{e=1}^{n_e}\psi(D_e;H,P).
\]
The estimator solves the estimating equation
\[
\hat H=\hat H(P_N)=\text{a solution in }\Theta\text{ of}\quad \bar S_{n_e}(H,\hat P_N)=0.
\]

### 1.4 True parameter and catalogue-dependent limit

The scientific parameter \(\theta_{\rm sci}\) is \(H_0\); in the dark-siren model \(H_0\) is the Hubble constant. Assume \(H_0\in\operatorname{int}\Theta\) is the unique solution of
\[
\bar\psi(H_0,P_0^{\rm true})=0,
\]
where \(P_0^{\rm true}\) is the parent measure that generated the events (the fixed \(P_N\) or the superpopulation law \(P_0\)).

For any probability measure \(P\), define the **catalogue-dependent pseudo-true value** \(H^*(P)\) as the unique solution of
\[
\bar\psi(H^*(P),P)=0.
\]
Then \(H^*(P_0^{\rm true})=H_0\). For a realised catalogue write \(H^*(\hat P_N)\).

### 1.5 Local quantities

Let \(H\) be a reference parameter (usually \(H^*(P)\)). Define the event score and derivative:
\[
\psi_e(H,P)=\psi(D_e;H,P),\qquad
J(H,P)=\partial_H\bar\psi(H,P),\qquad
I(H,P)=-J(H,P).
\]
At the truth \(J(H_0,P_0^{\rm true})=-I_0<0\).

The **catalogue influence function** of the functional \(P\mapsto H^*(P)\) at \(P\) is the Gateaux derivative: for a signed measure \(\nu\) with \(\nu(\mathcal W)=0\),
\[
\int \phi_P(w)\,d\nu(w)
=\left.\frac{d}{d\epsilon}H^*(P+\epsilon\nu)\right|_{\epsilon=0}.
\]
If \(P\mapsto H^*(P)\) is differentiable in \(L^2(P)\), then
\[
\phi_P(W)=-J(H^*(P),P)^{-1}
\left.\frac{d}{d\epsilon}\,\bar\psi(H^*(P),P+\epsilon(\delta_W-P))\right|_{\epsilon=0}.
\]
The centred function \(\phi_P\) satisfies \(\int\phi_P\,dP=0\).

When \(P\) is the fixed parent \(P_N\), the design variance of the linearised catalogue fluctuation is
\[
V_{\rm cat}^{\rm lin}(\phi)=\frac1{N^2}\sum_{i,j=1}^N
\Delta_{ij}\frac{\phi_i\phi_j}{\pi_i\pi_j},
\qquad \phi_i=\phi_{P_N}(W_i).
\tag{2.1}
\]
For independent Bernoulli sampling, \(\Delta_{ij}=0\) (\(i\ne j\)), so
\[
V_{\rm cat}^{\rm lin}(\phi)=\frac1{N^2}\sum_{i=1}^N
(1-\pi_i)\frac{\phi_i^2}{\pi_i}.
\tag{2.2}
\]
The number of catalogue units is \(n_{\rm cat}=\sum_iR_i\).

---

## 2. The five uncertainty components

The mission requires these to be defined separately and not conflated.

| Component | Formal definition | Typical order | Affected by \(n_e\to\infty\)? | Affected by \(N\to\infty\)? |
|---|---|---|---|---|
| **1. Parent-population** | Variability of \(P_N\) about superpopulation \(P_0\): \(\operatorname{Var}_0(W)\) enters \(H^*(P_N)-H^*(P_0)\) | \(O(N^{-1})\) | No | Yes, vanishes |
| **2. Catalogue-sampling** | Design covariance of \(R\) given fixed \(P_N\): Eq. (2.1)/(2.2) | \(O(N_{\rm eff}^{-1})\), with \(N_{\rm eff}=\pi N/(1-\pi)\) for constant \(\pi\) | **No** | Yes, vanishes |
| **3. Scientific-event** | Conditional variance of \(\hat H\) given catalogue: sandwich \(I^{-2}\operatorname{Var}(\psi)/n_e\) | \(O(n_e^{-1})\) | Yes | No |
| **4. Validation-sampling** | Variability from estimating selection/inclusion parameters \(\hat\theta_V\) using \(n_v\) units | \(O(n_v^{-1})\) plus covariance with components 2–3 | No | Only via \(n_v\) |
| **5. Model misspecification** | Bias \(H^\dagger-H_0\) where \(H^\dagger\) is the pseudo-true value under the analyst's wrong likelihood, host prior or inclusion model | Deterministic bias, not a variance | No | No (unless model becomes correct) |

Notes.

1. In the fixed-parent design-based model, component 1 is zero by conditioning.
2. In the superpopulation model, components 1 and 2 combine. Under independent Bernoulli sampling of i.i.d. units the total catalogue-plus-parent variance is
   \[
   \frac{1}{N}\operatorname{Var}_{P_0}(\phi)+\frac{1-\pi}{\pi N}\operatorname{Var}_{P_0}(\phi)
   =\frac{1}{\pi N}\operatorname{Var}_{P_0}(\phi).
   \]
   The factor \((1-\pi)\) is the finite-population correction; it is **not** present in the superpopulation variance. This distinction is tested in Experiment B2.
3. Component 4 is absent when \(\pi_i\) are known design probabilities; it cannot be ignored when \(\hat\pi_i\) are estimated.
4. Component 5 is a bias, not a variance. A design-based variance correction cannot remove it. The realistic bright-cut experiment illustrates this.

---

## 3. The dark-siren special case used in simulations

The general model is instantiated with a binned redshift catalogue and a Gaussian mixture likelihood with distance-dependent uncertainty.

### 3.1 Parent grid

Let \(0<z_1<\cdots<z_K\) be bin centres with parent probabilities \(p_k\) (\(\sum_k p_k=1\)) and bin width less than distance uncertainty. In the simulations \(z\sim 0.5\,\mathrm{Beta}(2,5)\) and bins are equal-probability quantile bins, so \(p_k=1/K\) and \(K=32\). A bin-\(k\) galaxy has true luminosity distance
\[
d_k(H_0)=\frac{c\,z_k}{H_0},\qquad c=299\,792.458\ \mathrm{km\,s^{-1}}.
\]

### 3.2 Scientific events

For event \(e\), a host bin \(j_e\sim h\) is drawn (for the correctly specified experiments \(h=p\); for the realistic mass-weighted mock \(h_k\propto\sum_{i\in k}m_i\)). The observed distance is
\[
D_e=d_{j_e}(H_0)\,\big(1+s_{\rm rel}\,\varepsilon_e\big),\qquad \varepsilon_e\sim N(0,1),
\]
with \(s_{\rm rel}=0.15\) unless stated. Equivalently \(D_e\sim N(d_{j_e},(s_{\rm rel}d_{j_e})^2)\).

### 3.3 Analyst likelihood and score

For catalogue weights \(q=(q_1,\dots,q_K)\), the analyst likelihood is
\[
L_e(H;q)=\sum_{k=1}^K q_k\,
\frac{1}{s_{\rm rel}\,\tilde d_k(H)\sqrt{2\pi}}
\exp\!\left[-\frac{(D_e-\tilde d_k(H))^2}{2s_{\rm rel}^2\tilde d_k(H)^2}\right],
\qquad \tilde d_k(H)=\frac{c z_k}{H}.
\tag{2.3}
\]
Each component is a proper Gaussian density with standard deviation \(s_{\rm rel}\tilde d_k(H)\). Hence \(L_e(\cdot;H,q)\) is a proper density for every \(H\) and every \(q\). If \(q=p\) and \(H=H_0\), then \(D_e\) has exactly the mixture law \(L_e(\cdot;H_0,p)\), so
\[
\bar\psi(H_0,p)=0.
\]
The score is \(\psi(D;H,q)=\partial_H\log L_e(H;q)\). Explicitly, with \(x_k=\tilde d_k(H)\), \(\tilde s_k=s_{\rm rel}x_k\),
\[
\psi(D;H,q)=\frac1H\,E_{w(H,q)}[g(D;x_k)],\qquad
g(D;x)=1-\frac{D(D-x)}{\tilde s^2},
\]
where \(E_{w}\) is expectation under the normalised mixture weights
\(w_k(H,q)\propto q_k\,\mathcal N(D;x_k,\tilde s_k^2)\). The derivative \(\partial_H\psi\) is analytic; its exact form is implemented in `code/sim_core.py` and derived in `06_COMPLETE_PROOFS.md` §6.

### 3.4 Catalogue representations

For selected parent bins \(\mathcal C_N\cap k\):

- **raw:** \(q_k=\#(\mathcal C_N\cap k)/n_{\rm cat}\);
- **Hájek:** \(q_k=\sum_{i\in\mathcal C_N\cap k}\pi_i^{-1}/\sum_{i\in\mathcal C_N}\pi_i^{-1}\);
- **mass-weighted Ĥajek (realistic mock):** \(q_k=\sum_{i\in\mathcal C_N\cap k}m_i\pi_i^{-1}/\sum_{i\in\mathcal C_N}m_i\pi_i^{-1}\).

The mapping from the general measure \(P\) to \(q\) is through the bin histogram. Theorems are stated for the general measure; the binned case is a finite-dimensional special case.

### 3.5 Mapping the stated design-based correction to the model

The mission's formula
\[
\widehat V_{\rm cat}
=\frac{1}{\hat I^{2}}\sum_{i:R_i=1}(1-\pi_i)\frac{b_i^2}{\pi_i^2}
\left(\frac{\partial S}{\partial W_i}\right)^2
\tag{2.4}
\]
is the diagonal Horvitz–Thompson estimator of the linearised design variance (2.2), with:

- \(\hat I=-\partial_H\bar S_{n_e}(\hat H,\hat P)\) the observed information;
- \(\partial S/\partial W_i\) the influence of catalogue unit \(i\) on the score (or on \(H^*\) after dividing by \(I\));
- \(b_i\) a residual weight (for a Hájek ratio, a centred residual; for the plain influence, \(b_i\) absorbs the normalisation \(\hat N=N\));
- \((1-\pi_i)/\pi_i^2\) the HT diagonal factor.

Precisely, if \(\phi_i=\partial H^*/\partial W_i\) is the influence on \(H^*\) and the denominator \(N^2\) is absorbed into \(S\), then matching (2.4) to (2.2) gives
\[
\widehat V_{\rm cat}
=\frac{1}{\hat N^2}\sum_{i:R_i=1}(1-\hat\pi_i)\frac{\phi_i^2}{\hat\pi_i^2}.
\tag{2.5}
\]
Equation (2.5) is the version implemented in simulations and analysed in Theorem 4. For a mass-weighted catalogue, \(\phi_i\) is replaced by \(m_i\phi_{k(i)}\) and \(\hat N\) by \(\sum_{i:R_i=1}m_i/\pi_i\).

---

## 4. Sampling designs covered

The theory distinguishes:

1. **Bernoulli (Poisson) sampling:** \(R_i\) independent, \(\pi_i\in(0,1]\). Here \(\Delta_{ij}=0\) for \(i\ne j\).
2. **Unequal-probability Bernoulli:** \(\pi_i=\pi(W_i)\) known. Raw catalogue is design-biased for \(P_N\); HT/Hájek is design-consistent.
3. **Fixed-size sampling:** \(\sum_iR_i=n\) fixed. Then \(\sum_{j\ne i}\Delta_{ij}\ne0\); the diagonal formula (2.5) is generally not exactly unbiased.
4. **Stratified fixed-size sampling:** fixed \(n_h\) per stratum, independent across strata. A stratum-specific variance estimator is consistent; the pooled diagonal formula can be conservative (or wrong if stratum weights are ignored).
5. **Cluster / sky-block sampling:** whole blocks sampled, units within a block correlated. \(\Delta_{ij}\ne0\) within blocks; the diagonal formula can be badly wrong by a factor growing with block size (counterexample in `07`).
6. **Spatially dependent selection:** a special case of cluster/block dependence or a random-field inclusion mechanism; requires design-aware variance (joint \(\pi_{ij}\) or block/cluster linearisation or a design-consistent bootstrap).

For all designs, the general target is (2.1). The widest class for which the main theorem survives is: **measurable designs with \(\pi_i>0\), \(\pi_{ij}>0\) on the support, and a design-consistent CLT for the linearised catalogue functional** (e.g., high-entropy designs; see `03`).

---

## 5. Asymptotic regimes

- **Regime A (fixed catalogue):** \(N\) fixed, \(n_e\to\infty\). Then \(\hat H\to H^*(P_N)\) (catalogue-dependent random limit), and the event component tends to zero. Persistence condition: \(\operatorname{Var}\{H^*(\hat P_N)\}>0\).
- **Regime B (growing catalogue and events):** \(N\to\infty\), \(n_e\to\infty\) with arbitrary relative rate. Then \(\hat H\to H_0\) in probability (under design consistency and identification). The leading variance is
  \[
  \operatorname{Var}(\hat H)\approx \frac{\tau_c^2}{N}+\frac{\tau_e^2}{n_e},
  \]
  where \(\tau_c^2\) is the design clt variance scale and \(\tau_e^2=\lim\operatorname{Var}(\psi)/J^2\). Which term dominates depends on \(N/n_e\).
- **Boundary:** \(\pi=1\) (complete catalogue) gives \(\tau_c^2=0\); no persistence. A fixed finite \(N\) with \(\pi\downarrow0\) gives variance diverging as \(1/(\pi N)\).

---

## 6. Validation-sample and misspecification extensions (definitions)

- If \(\hat\theta_V\) is used to form \(\hat\pi_i=\pi(W_i;\hat\theta_V)\) and \(\hat q\), then \(\hat H\) is a functional of both \(\hat P_N\) and \(\hat\theta_V\). The first-order effect of \(\hat\theta_V\) is
  \[
  \Delta_{\rm val}=\frac{\partial H^*}{\partial\theta}(\hat\theta_V-\theta_0),
  \]
  contributing \(V_{\rm val}=\operatorname{Var}(\Delta_{\rm val})\) (plus covariance with the catalogue term if \(V\) overlaps \(\mathcal U_N\)).
- Model misspecification is the limit \(\Delta_{\rm mis}=H^\dagger-H_0\), where \(H^\dagger\) solves the population estimating equation under the analyst's wrong model (wrong host prior, wrong noise law, wrong completeness model, or missing hosts). It is a bias and is not a variance.

These definitions are used in `08_NEW_INFERENCE_METHOD.md` and `07_COUNTEREXAMPLES_AND_LIMITATIONS.md`.
