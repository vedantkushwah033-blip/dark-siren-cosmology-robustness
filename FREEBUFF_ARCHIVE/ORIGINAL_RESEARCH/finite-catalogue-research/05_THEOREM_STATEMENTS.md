# 05 — Theorem Statements, Assumptions, Necessity and Boundary Cases

**Date:** 2026-12-26.  
**Companion files:** notation and model in `02_FORMAL_MODEL.md`; proofs in `06_COMPLETE_PROOFS.md`; counterexamples and limitations in `07_COUNTEREXAMPLES_AND_LIMITATIONS.md`.  
**Status legend:** each theorem is marked **PROVED** (analytic proof in `06`), **PROVED / KNOWN** (proved here but a known prior result), or **PARTIAL** (proved only under stated additional assumptions).

All statements are for the general event-score estimator of `02`, specialised where stated to the binned dark-siren model. This reconstruction starts from the mission's stated claims; no manuscript file exists (`00_EXISTING_WORK_AUDIT.md`).

---

## 0. Standing notation and assumptions

For a parent population of size \(N\):

- \(P_N=N^{-1}\sum_{i=1}^N\delta_{W_i}\) (fixed-parent model) or \(W_i\stackrel{\rm iid}{\sim}P_0\) (superpopulation model).
- \(R_i\in\{0,1\}\) catalogue inclusion, with \(\pi_i=\mathbb P(R_i=1\mid W)\), \(\pi_{ij}=\mathbb P(R_i=R_j=1\mid W)\), \(\Delta_{ij}=\pi_{ij}-\pi_i\pi_j\).
- \(\hat P_N\) is the observed catalogue measure with weights \(a_i\) (raw, Hájek, or estimated-\(\pi\) Hájek; §2.1 of `02`).
- \(D_1,\dots,D_{n_e}\) are event data with conditional law \(G_0^{(N)}\) given the parent. Event data are independent of \(R\) given the parent.
- \(\psi(D;H,P)\) is the event score; \(\bar\psi(H,P)=\int\psi(D;H,P)\,dG_0^{(N)}(D)\); \(J(H,P)=\partial_H\bar\psi(H,P)\).
- \(H^*(P)\) is the unique solution in \(\Theta\) of \(\bar\psi(H^*(P),P)=0\), with \(H^*(P_N)=H_0\) in the fixed-parent model and \(H^*(P_0)=H_0\) in the superpopulation model.
- \(\hat H\) solves \(\bar S_{n_e}(H,\hat P_N)=n_e^{-1}\sum_e\psi(D_e;H,\hat P_N)=0\).

### Standing assumptions (used across theorems)

- **(S1) Parameter space:** \(\Theta\subset\mathbb R\) is a compact interval and \(H_0\in\operatorname{int}\Theta\).
- **(S2) Identification and smoothness of \(H^*\):** for \(P\) in an open neighbourhood \(\mathcal V\) of the target measure (in total variation, or in \(\ell_1\) for the binned vector \(q\)), \(H^*(P)\) exists, is unique, and lies in \(\operatorname{int}\Theta\). The map \(P\mapsto H^*(P)\) is twice continuously Fréchet differentiable on \(\mathcal V\) (for the binned model, \(q\mapsto H^*(q)\) is \(C^2\) on the relative interior of the simplex).
- **(S3) Score regularity:** \(\psi(D;H,P)\) is continuous in \((H,P)\in\Theta\times\mathcal V\) for \(G_0^{(N)}\)-a.e. \(D\), dominated on \(\Theta\times\mathcal V\) by an integrable envelope \(M(D)\) with \(\int M^2dG_0^{(N)}<\infty\); \(J(H,P)\) exists, is continuous, and satisfies \(\sup_{(H,P)\in\Theta\times\mathcal V}J(H,P)<0\).
- **(S4) Design regularity:** \(\pi_i>0\) for all \(i\) (up to a null set), and the design yields a consistent estimator of the target measure: \(\ell_1\)-distance \(\|\hat P_N-P_N\|_1=O_p(N^{-1/2})\) (fixed parent) or \(\|\hat P_N-P_0\|_{\rm TV}=O_p(N^{-1/2})\) (superpopulation), with a design CLT for the linearised functional.
- **(S5) Event sampling:** \(D_e\) are conditionally i.i.d. given the parent; \(\operatorname{Var}_{G_0}(\psi(D;H^*(P),P))\) is finite and bounded uniformly for \(P\in\mathcal V\); \(n_e\ge2\).

---

## 1. Theorem 1 — Fixed-catalogue convergence and event CLT

**Theorem 1 (PROVED).** Fix \(N\) and a realised catalogue \(\hat P_N\) with \(\hat P_N\in\mathcal V\), and let \(n_e\to\infty\).

1. *(Consistency with a random limit.)* Under (S1)–(S4), any measurable sequence of roots \(\hat H\) of \(\bar S_{n_e}(H,\hat P_N)=0\) with \(\bar S_{n_e}(\hat H,\hat P_N)\to0\) satisfies
   \[
   \hat H \xrightarrow{\ \rm a.s.\ } H^*(\hat P_N)
   \]
   conditionally on the catalogue, hence unconditionally. The limit is random whenever \(\hat P_N\) is random.
2. *(Event-level asymptotic law.)* Under (S1)–(S5) and continuous differentiability of \(H\mapsto\psi(D_e;H,\hat P_N)\) in a neighbourhood of \(H^*(\hat P_N)\), 
   \[
   \sqrt{n_e}\,\big(\hat H-H^*(\hat P_N)\big)
   \;\xrightarrow{\ d\ }\;
   N\!\left(0,\ \tau_e^2(\hat P_N)\right),
   \qquad
   \tau_e^2(P)=\frac{\operatorname{Var}_{G_0}\{\psi(D;H^*(P),P)\}}{J(H^*(P),P)^2}.
   \]
   The convergence holds conditionally on the catalogue for almost every realisation of the catalogue; when \(\tau_e^2(P)\) is continuous at the target, also unconditionally.

**Necessity.** Each ingredient is needed:

- *Fixed \(N\)*: if \(N\to\infty\) together with \(n_e\), the limit \(H^*(\hat P_N)\) itself converges to \(H_0\) and the random limit disappears (Theorem 2).
- *Identification and unique root*: if \(\bar\psi(H,\hat P_N)=0\) has two roots, the estimator is not defined without a selection rule; if \(J=0\) at the root, the root is non-unique or multiple and the event CLT fails.
- *Consistent root*: root-finding noise or a wrong selection of root destroys consistency.
- *Finite second moment*: needed for the event CLT; without it, only consistency holds.
- The catalogue randomness does not vanish: \(\operatorname{Var}\{H^*(\hat P_N)\}>0\) is possible with fixed \(N\) (Corollary 1.1).

**Boundary cases.**

- \(\pi=1\) (complete catalogue): \(\hat P_N=P_N\) deterministic, \(H^*(\hat P_N)=H_0\) and the catalogue term is exactly zero.
- Budget \(n_{\rm cat}=0\): \(\hat P_N\) not defined; excluded by \(\pi_i>0\).
- \(n_e=1\): event variance not estimable; excluded by (S5).
- Degenerate score (constant influence, e.g. \(\psi\) independent of \(P\)): then \(H^*(\hat P_N)=H_0\) and persistence fails even when \(\pi<1\); see Corollary 1.1.

**Comparison with prior art.** Part 1 is the standard consistency argument for Z-estimators with a fixed nuisance measure (van der Vaart 1998, ch. 5); part 2 is the standard M-estimator sandwich CLT. **PROVED / KNOWN.**

---

## 2. Corollary 1.1 — Persistence of catalogue variance and its exact form

**Corollary 1.1 (PROVED).** Fix \(N\), a fixed parent \(P_N\), and independent Bernoulli catalogue inclusion with constant known \(\pi\in(0,1]\). Let the catalogue measure be the raw bin histogram \(\hat q\) from the \(K\)-bin parent with \(p_k=1/K\) and \(N/K\in\mathbb N\), and let \(\phi_k=\partial H^*/\partial q_k-\sum_lp_l\partial H^*/\partial q_l\) be the centred influence at \(p\). Assume (S1)–(S2). Then, with \(H^*=H^*(\hat q)\),
\[
\mathbb E\big\{H^*(\hat q)-H_0\big\}=O(N^{-1}),
\qquad
\operatorname{Var}\big\{H^*(\hat q)\big\}
=
\frac{1-\pi}{\pi\,N}\,\mathbb E_p[\phi^2]
+O(N^{-2}),
\tag{5.1}
\]
where \(\mathbb E_p[\phi^2]=K^{-1}\sum_{k=1}^K\phi_k^2\). Consequently, for fixed \(N\),
\[
\operatorname{Var}\big\{H^*(\hat q)\big\}>0
\quad\Longleftrightarrow\quad
\pi<1\ \text{ and }\ \phi\ \text{is not constant on the support of }p.
\tag{5.2}
\]
Moreover,
\[
n_e\Big\{\operatorname{Var}(\hat H)-\operatorname{Var}(H^*(\hat q))\Big\}\to \mathbb E_p[\tau_e^2(\hat q)\cdot I(\hat q\in\mathcal V)]\ \ge0
\quad\text{as }n_e\to\infty \text{ with }N\text{ fixed},
\]
so the total variance does **not** shrink to zero as \(n_e\to\infty\) whenever (5.2) holds.

**Necessity.**

- *\(\pi<1\)*: at \(\pi=1\) the catalogue is complete and the right-hand side of (5.1) is zero exactly.
- *Nonconstant influence*: if \(\phi_k\equiv c\), then \(\partial H^*/\partial q_k\) is constant on the simplex, \(H^*\) is locally constant in \(q\), and the first-order catalogue variance vanishes. The model in §3 of `02` has nonconstant \(\phi\) for \(s_{\rm rel}>0\) (numerically verified in Experiment A; \(\operatorname{Var}(H^*)\approx0.58\)).
- *Fixed \(N\)*: for \(N\to\infty\) the right-hand side vanishes at rate \(1/N\). Persistence for fixed \(N\) is not persistence for growing catalogues.
- The \(O(N^{-2})\) remainder is real: the nonlinear/linaerized variance ratio is \(1.034,1.019,1.005,0.999\) at \(N=1500,3000,6000,12000\) (Experiment G), consistent with a positive \(O(N^{-2})\) term.

**Boundary cases.**

- \(\pi\downarrow0\): variance diverges as \(1/(\pi N)\), but the expected catalogue size \(\pi N\) also shrinks; the asymptotic approximation requires \(\pi N\to\infty\).
- \(N\) fixed and \(\pi\) depending on \(N\): the formula is exact for each \(N\) only to the stated order; if \(N\pi\) is small, higher-order terms dominate.

**Comparison with prior art.** This is the delta method applied to a survey ratio/histogram estimator. Equation (5.1) is the standard asymptotic variance of the empirical-measure plug-in with the finite-population correction. **PROVED / KNOWN.**

---

## 3. Theorem 2 — Joint asymptotics for growing catalogue and event samples

**Theorem 2 (PROVED).** Consider a sequence with \(N\to\infty\) and \(n_e=n_e(N)\to\infty\), in either the fixed-parent or the superpopulation model. Assume (S1)–(S5), a design CLT for the linearised catalogue functional
\[
\sqrt N\,\big(H^*(\hat P_N)-H_0\big)\ \xrightarrow{\ d\ }\ N(0,\tau_c^2),
\tag{5.3}
\]
with \(0\le\tau_c^2<\infty\), and the conditional event CLT
\[
\sqrt{n_e}\,\big(\hat H-H^*(\hat P_N)\big)\ \big|\ \hat P_N
\ \xrightarrow{\ d\ }\ N(0,\tau_e^2)
\quad\text{in probability},
\tag{5.4}
\]
where \(\tau_e^2>0\) is the limit of \(\tau_e^2(\hat P_N)\) and the conditional characteristic function converges uniformly in a neighbourhood of zero (a standard bounded-moment condition). Suppose moreover, with \(b(P)=\mathbb E[\hat H\mid\hat P_N=P]-H^*(P)\),
\[
\sqrt N\,|b(\hat P_N)|=o_p(1),\qquad
\sqrt{N/n_e}\,\sqrt{n_e}\,b(\hat P_N)=o_p(1)
\tag{5.5}
\]
(automatic when \(\sqrt N\,b(\hat P_N)=O_p(N^{-1})\), see Theorem 3 and Theorem 5). Then:

1. **Balanced growth** \(N/n_e\to\lambda\in(0,\infty)\):
   \[
   \sqrt N\,(\hat H-H_0)\ \xrightarrow{\ d\ }\ N\!\left(0,\ \tau_c^2+\lambda\,\tau_e^2\right).
   \tag{5.6}
   \]
2. **Event-rich regime** \(N/n_e\to0\):
   \[
   \sqrt N\,(\hat H-H_0)\ \xrightarrow{\ d\ }\ N(0,\tau_c^2),
   \qquad
   \sqrt{n_e}\,\big(\hat H-H^*(\hat P_N)\big)
   \ \text{is } o_p\big(\sqrt{n_e/N}\big)\text{-scaled negligible};
   \tag{5.7}
   \]
   equivalently, in the \(n_e\)-scale the event term is asymptotically negligible compared with the catalogue term. The catalogue term dominates.
3. **Catalogue-rich regime** \(N/n_e\to\infty\):
   \[
   \sqrt{n_e}\,(\hat H-H_0)\ \xrightarrow{\ d\ }\ N(0,\tau_e^2).
   \tag{5.8}
   \]
   The event term dominates.
4. **General normalisation.** If \(\tau_c^2>0\) and \(\tau_e^2>0\), with \(v_N=\tau_c^2/N+\tau_e^2/n_e\),
   \[
   v_N^{-1/2}(\hat H-H_0)\ \xrightarrow{\ d\ }\ N(0,1).
   \tag{5.9}
   \]
   If \(\tau_c^2=0\) (e.g. \(\pi=1\) or complete enumeration), replace \(v_N\) by \(\tau_e^2/n_e\). If \(\tau_e^2=0\) (degenerate score), replace by \(\tau_c^2/N\).

**Necessity.**

- Both \(N\to\infty\) and \(n_e\to\infty\) are needed for \(\hat H\to H_0\) in probability: with fixed \(N\), case (5.3) fails because \(H^*(\hat P_N)\neq H_0\) persists (Corollary 1.1).
- The relative rate condition is necessary to identify the dominant term. If \(N/n_e\to\lambda\), the limiting variance is the sum; neither term may be dropped.
- Uniform conditional characteristic function (or a Lindeberg-type condition) is needed to pass from conditional convergence in distribution to the joint limit with a random centring; without it, a conditional CLT need not imply the mixed normal limit.
- \(\tau_c^2>0\) fails at \(\pi=1\); (5.9) then degenerates.

**Boundary cases.**

- \(N\) fixed, \(n_e\to\infty\): formally \(\lambda=\infty\), and (5.8) does not imply concentration at \(H_0\); the correct statement is Theorem 1, since \(\sqrt{n_e}(H^*(\hat P_N)-H_0)\) diverges.
- \(n_e\) fixed, \(N\to\infty\): the event variance does not vanish; the limit in (5.7) is not a valid approximation unless \(\tau_e^2/n_e\) is included.
- If \(\pi_n\to1\) sufficiently fast that \(N(1-\pi_n)\to0\), then \(\tau_c^2=0\) and the catalogue contribution vanishes even though \(\pi_n<1\); this is a triangular-array boundary case. The simulations use constant \(\pi\in(0,1)\).
- In the superpopulation model, \(\tau_c^2=\pi^{-1}\operatorname{Var}_{P_0}(\phi)\) under constant \(\pi\) (FPC absent); in the fixed-parent model, \(\tau_c^2=\pi^{-1}(1-\pi)\mathbb E_{P_N}[\phi^2]\). This is tested in Experiment B2.

**Comparison with prior art.** The theorem is the standard combination of a survey-design CLT and a conditional \(M\)-estimator CLT (Binder 1983; Isaki–Fuller 1982; van der Vaart 1998). **PROVED / KNOWN.**

---

## 4. Theorem 3 — Exact variance decomposition

**Theorem 3 (PROVED, exact identity).** Let \(\hat H\) be a fixed measurable estimator, let \(H^*=H^*(\hat P_N)\), and define
\[
b(P)=\mathbb E[\hat H\mid \hat P_N=P]-H^*(P),\qquad
\varepsilon=\hat H-H^*-b(\hat P_N).
\]
Then \(\mathbb E[\varepsilon\mid\hat P_N]=0\) and
\[
\operatorname{Var}(\hat H)
=\operatorname{Var}(H^*)
+\mathbb E\!\left[\operatorname{Var}(\hat H\mid \hat P_N)\right]
+\operatorname{Var}(b(\hat P_N))
+2\operatorname{Cov}\!\left(H^*,\,b(\hat P_N)\right).
\tag{5.10}
\]
In particular, if \(\hat H\) is conditionally unbiased for \(H^*\), the last two terms vanish.

**Leading order (PROVED under (S1)–(S5)).** With \(\hat H\) the score root of Theorem 1 and smooth \(H^*\),
\[
b(\hat P_N)=O_p(n_e^{-1}),\qquad
\operatorname{Var}(\hat H\mid \hat P_N)=\frac{\tau_e^2(\hat P_N)}{n_e}\big(1+o_p(1)\big),
\tag{5.11}
\]
and hence, as \(N,n_e\to\infty\),
\[
\operatorname{Var}(\hat H)
=
\operatorname{Var}(H^*(\hat P_N))
+\mathbb E\!\left[\frac{\tau_e^2(\hat P_N)}{n_e}\right]
+o\!\left(N^{-1}+n_e^{-1}\right)
=
\frac{\tau_c^2}{N}+\frac{\tau_e^2}{n_e}
+o\!\left(N^{-1}+n_e^{-1}\right).
\tag{5.12}
\]

**Necessity.**

- Without the bias terms, (5.10) is only an approximation; the exact identity retains them.
- In a nonlinear score, \(\hat H\) is not conditionally unbiased, so \(b\neq0\); its contribution is \(O_p(n_e^{-2})\), which is small but real and can be detected at moderate \(n_e\) (Experiment G: nonlinear/linear variance ratio \(1.019\) at \(N=3000\)).
- The decomposition separates the two sources of randomness. If the catalogue is conditioned on (fixed realised catalogue), the first term is constant and only the second appears; if \(n_e\to\infty\) with fixed catalogue, the second term vanishes and the first remains.

**Boundary cases.**

- \(\pi=1\): \(\operatorname{Var}(H^*)=0\), reducing (5.10) to event variance plus bias terms.
- Degenerate score (no catalogue dependence): \(\operatorname{Var}(H^*)=0\).
- Fixed \(n_e\) and \(N\to\infty\): both terms can be comparable; no term can be dropped.

**Comparison with prior art.** Equation (5.10) is the law of total variance; (5.12) is the standard two-stage variance expansion (Cochran 1977; Särndal et al. 1992; Saegusa–Wellner 2013). **PROVED / KNOWN.**

---

## 5. Theorem 4 — Design-based variance estimator: unbiasedness and consistency

**Theorem 4 (PROVED / KNOWN).** Fix the parent population \(P_N\). Let \(R_1,\dots,R_N\) be independent Bernoulli with known \(\pi_i\in(0,1]\), and let \(y_1,\dots,y_N\) be fixed numbers (in the application, \(y_i=\phi_{k(i)}\) is the linearised influence of catalogue unit \(i\) on \(H^*\)). Put \(T=\sum_{i=1}^N y_i\) and \(\hat T=\sum_{i=1}^N R_i y_i/\pi_i\).

1. *(Exact unbiased variance estimator.)* Define
   \[
   \widehat V_{\rm HT}=\sum_{i=1}^N R_i\,(1-\pi_i)\frac{y_i^2}{\pi_i^2}.
   \tag{5.13}
   \]
   Then
   \[
   \mathbb E(\widehat V_{\rm HT})
   =\sum_{i=1}^N \pi_i(1-\pi_i)\frac{y_i^2}{\pi_i^2}
   =\operatorname{Var}(\hat T)
   =\sum_{i=1}^N(1-\pi_i)\frac{y_i^2}{\pi_i}.
   \tag{5.14}
   \]
   Thus \(\widehat V_{\rm HT}\) is exactly design-unbiased for the variance of the HT total. With the normalisation \(y_i=\phi_i/N\), (5.13) is the mission's diagonal correction
   \[
   \widehat V_{\rm cat}
   =\frac{1}{N^2}\sum_{i:R_i=1}(1-\pi_i)\frac{\phi_i^2}{\pi_i^2}.
   \tag{5.15}
   \]

2. *(General dependent designs.)* If the design has second-order inclusion probabilities \(\pi_{ij}>0\) and covariances \(\Delta_{ij}=\pi_{ij}-\pi_i\pi_j\), the design variance of the linearised functional is
   \[
   V_{\rm cat}
   =\frac{1}{N^2}\sum_{i,j=1}^N \Delta_{ij}\frac{\phi_i\phi_j}{\pi_i\pi_j},
   \tag{5.16}
   \]
   and the unbiased estimator is
   \[
   \widehat V_{\rm joint}
   =\frac{1}{N^2}\sum_{i,j\in s}\frac{\Delta_{ij}}{\pi_{ij}}\frac{\phi_i\phi_j}{\pi_i\pi_j}.
   \tag{5.17}
   \]
   The diagonal estimator (5.15) is the special case \(\Delta_{ij}=0\) for \(i\ne j\). It is design-unbiased for (5.16) **only if** all off-diagonal covariances vanish (e.g. independent Bernoulli/Poisson sampling).

3. *(Consistency with estimated weights and estimated influence, fixed parent.)* Suppose the analyst uses \(\hat N=\sum_{i=1}^N R_i/\hat\pi_i\) and \(\hat\phi_i=\phi_{\hat q}(k(i))\) with \(\hat\pi_i,\hat\phi_i\) design-consistent and bounded away from zero:
   \[
   \hat\pi_i\to\pi_i,\quad \hat\phi_i\to\phi_i,\quad \hat N/N\to1
   \quad\text{in probability as }N\to\infty,
   \tag{5.18}
   \]
   and the design CLT (5.3) holds. Then
   \[
   \widehat V_{\rm cat}
   =\frac{1}{\hat N^2}\sum_{i\in s}(1-\hat\pi_i)\frac{\hat\phi_i^2}{\hat\pi_i^2}
   \quad\text{satisfies}\quad
   \frac{\widehat V_{\rm cat}}{V_{\rm cat}^{\rm lin}}\xrightarrow{\ p\ }1,
   \quad
   V_{\rm cat}^{\rm lin}=\frac{1}{N^2}\sum_{i=1}^N(1-\pi_i)\frac{\phi_i^2}{\pi_i},
   \tag{5.19}
   \]
   so that the \(1-\alpha\) Wald interval \(\hat H\pm z_{1-\alpha/2}\{\widehat V_{\rm event}+\widehat V_{\rm cat}\}^{1/2}\) has asymptotic coverage \(1-\alpha\) in the balanced-growth regime of Theorem 2(1).

**Necessity.**

- *Known or consistently estimable \(\pi_i\)*: if a constant \(\pi\) is assumed when true inclusion is unequal, (5.15) converges to the wrong value; the point estimator is also biased (Experiment D).
- *Independence / zero off-diagonals*: if \(\Delta_{ij}\ne0\), the diagonal formula omits the off-diagonal sum; the error is first order, not a small-sample correction (Proposition 5.1, Experiment E).
- *Fixed denominator \(N\) vs \(\hat N\)*: with \(\hat N\), exact finite-\(N\) unbiasedness is lost at \(O(N^{-1})\) but consistency holds; with raw (unweighted) catalogue, the target is the selected-population law, not \(P_N\).
- *Consistent estimated influence*: \(\phi\) must be evaluated at the correct \(\hat q\); using an influence at the wrong measure adds a first-order bias.

**Proposition 5.1 (fixed-size SRS — PROVED).** If \(s\) is a simple random sample of fixed size \(n=\pi N\) from \(N\) units, then for centred \(y_i=\phi_i\) (\(\sum_i\phi_i=0\)),
\[
\frac{\mathbb E[\widehat V_{\rm diag}]}{V_{\rm cat}}
=
\frac{N-1}{N}
\quad\text{when }\sum_i\phi_i=0,
\tag{5.20}
\]
where \(\widehat V_{\rm diag}=N^{-2}\sum_{i\in s}(1-\pi)\phi_i^2/\pi^2\). Thus for fixed-size SRS with zero-mean influence the diagonal formula slightly underestimates the design variance by the factor \((N-1)/N\), not exactly unbiased; the bias vanishes as \(N\to\infty\) and is negligible at large \(N\). Under stratified fixed-size sampling, stratum-specific estimators are required. Under one-stage cluster sampling with clusters of size \(m\) and constant influence within a cluster,
\[
\frac{\mathbb E[\widehat V_{\rm diag}]}{V_{\rm cat}}
\approx \frac{\mathbb E[\phi_{\rm cluster}^2]}{m\,\operatorname{Var}(\phi_{\rm cluster})}
\approx \frac1m
\tag{5.21}
\]
for large \(M=N/m\), so the diagonal formula underestimates the true variance by a factor of order \(m\). Both facts are standard (Kish 1965; Cochran 1977; Fuller 2011); Experiment E checks them numerically.

**Boundary cases.**

- \(\pi_i\to\pi\) constant: (5.15) reduces to \((1-\pi)(\pi N)^{-1}\cdot N^{-1}\sum_i\phi_i^2\), matching (5.1) up to the normalisation.
- \(\pi_i=1\): all terms zero, consistent with zero catalogue variance.
- \(\pi_i\downarrow0\) for a stratum: the estimator has no finite-error control; in practice truncate or use a design with positive allocation.
- Clustered, stratified and spatially dependent designs: use (5.17), block/cluster formulas, or a design-consistent bootstrap (Rao–Wu 1988; Sitter 1997). This is not optional; it is required for first-order validity.

**Comparison with prior art.** Parts 1–2 are exactly Horvitz–Thompson/Binder linearisation theory. Part 3 is design consistency of the plug-in HT variance (Demnati–Rao 2004). **PROVED / KNOWN.**

---

## 6. Theorem 5 — Second-order linearisation remainders

**Theorem 5 (PROVED under (S1)–(S5) plus twice differentiability of \(\psi\)).** Let \(q\) be the true parent bin vector and \(\hat q\) the catalogue bin vector, with \(\|\hat q-q\|_1=O_p(N^{-1/2})\). Let \(\phi(q)=\nabla_q H^*(q)-\sum_k q_k\nabla_q H^*(q)\) be the centred influence and \(J=J(H^*(q),q)\). Assume \(q\mapsto H^*(q)\) is \(C^2\) on a compact neighbourhood of \(q\) with \(\sup\|\nabla^2 H^*\|_1\le C_1<\infty\), and \(H\mapsto\psi(D;H,q)\) is \(C^2\) with \(\partial_H^2\psi\) bounded by an integrable envelope. Then:
\[
H^*(q)-H^*(q)
=0,\qquad
H^*(q)-H_0
=\phi(q)^\top(\hat q-q)+R_c,\qquad |R_c|\le C_1\|\hat q-q\|_1^2,
\tag{5.22}
\]
\[
\hat H-H^*(\hat q)
=-\frac{1}{n_e\,J(\hat q)}\sum_{e=1}^{n_e}\psi(D_e;H^*(\hat q),\hat q)+R_e,
\qquad R_e=O_p(n_e^{-1}),
\tag{5.23}
\]
and therefore
\[
\hat H-H_0
=\underbrace{\phi(q)^\top(\hat q-q)}_{\text{catalogue, }O_p(N^{-1/2})}
-\underbrace{\frac{1}{n_e\,J}\sum_{e=1}^{n_e}\psi(D_e;H_0,q)}_{\text{events, }O_p(n_e^{-1/2})}
+R,
\tag{5.24}
\]
with
\[
R=O_p\!\left(N^{-1}+n_e^{-1}\right),
\qquad
|R|\le C\left(\|\hat q-q\|_1^2+n_e^{-1}+\|\hat q-q\|_1\,|\hat H-H^*(\hat q)|\right)
\tag{5.25}
\]
on the event where \(\hat q\in\mathcal V\); the cross term is \(O_p(N^{-1/2}n_e^{-1/2})=O_p(N^{-1}+n_e^{-1})\) by AM–GM. In particular,
\[
\frac{\hat H-H_0-\big[\phi(q)^\top(\hat q-q)-J^{-1}n_e^{-1}\sum_e\psi(D_e;H_0,q)\big]}
{\big(N^{-1}+n_e^{-1}\big)^{1/2}}
=O_p\!\left(\big(N^{-1}+n_e^{-1}\big)^{1/2}\right)=o_p(1).
\tag{5.26}
\]

**Necessity.**

- *Smoothness of \(H^*\)*: without second derivatives, or if some \(q_k=0\), the remainder need not be quadratic; e.g. for a bounded support discontinuity one gets \(O_p(N^{-1/2})\) remainder.
- *Non-zero \(J\)*: if \(J(H_0,q)=0\) (flat/weak identification), the Taylor expansion fails and the estimator rate is slower than \(\sqrt{n_e}\); no finite-sample correction can repair the event variance.
- *Consistency of the catalogue measure*: if raw sampling with unequal \(\pi\) is used, \(\hat q\) does not converge to \(q\); then (5.24) describes the wrong target.
- *The cross term matters*: ignoring it would give a non-quadratic remainder \(O_p(N^{-1/2}n_e^{-1/2})\); AM–GM shows it is dominated by the sum of the two squared terms, which is why the total rate is \(N^{-1}+n_e^{-1}\) and not \(\sqrt{N^{-1}n_e^{-1}}\).

**Boundary cases.**

- \(N\) fixed, \(n_e\to\infty\): the first term does not vanish; the expansion becomes \(\hat H-H_0=O_p(1)+O_p(n_e^{-1/2})\) and gives Theorem 1/Corollary 1.1.
- \(n_e\) fixed, \(N\to\infty\): symmetric boundary; event term \(O_p(1)\), catalogue term \(O_p(N^{-1/2})\).
- Very small bins or zero-count cells: \(\|\hat q-q\|_1\) not necessarily \(O_p(N^{-1/2})\) uniformly; the needed condition is \(N\min_k q_k\to\infty\) (for the raw histogram), which holds for the equal-probability grid used in simulations.

**Comparison with prior art.** Standard second-order delta method and M-estimator expansion (van der Vaart 1998, ch. 5; Newey–McFadden 1994). **PROVED / KNOWN.**

---

## 7. What the theorem set does and does not establish

**Established (analytic and/or simulated):**

- The catalogue-induced variance persists with fixed \(N\) and \(n_e\to\infty\) (Theorem 1, Corollary 1.1; Experiment A).
- It scales as \(1/N_{\rm eff}\) and combines with event variance as in Theorem 2; relative rates decide dominance (Theorem 2; Experiment B).
- The diagonal correction matches the linearised design variance and is exactly unbiased under independent Bernoulli known-\(\pi\) designs; consistency holds with estimated weights under standard conditions (Theorem 4; Experiment A, C, D).
- It fails in first order under clustered or fixed-size designs with correlated inclusion (Proposition 5.1; Experiment E).
- Under superpopulation target the FPC is not appropriate; using it underestimates variance and reduces coverage (Section 2.2; Experiment B2).

**Not established / limitations:**

- No theorem with validation-sample estimation at the same level of detail; only the linearised decomposition \(V_{\rm val}\) in `02` §6 and the empirical Experiment D.
- No theorem for non-independent spatially dependent selection beyond the joint-\(\pi\) or bootstrap recommendation.
- No observational validation on real GW or galaxy data; the "realistic" experiment is a synthetic mock (see `11`).
- No claim that the mission's formula is novel; see `03`/`04`: it is prior art.
- Misspecification bias is defined but not bounded quantitatively in general; only illustrated (Experiment H, bright-cut variant).
