# 06 — Complete Proofs

**Date:** 2026-12-26.  
**Companion files:** definitions in `02_FORMAL_MODEL.md`; statements in `05_THEOREM_STATEMENTS.md`.  
**Citation convention:** standard results are cited to a textbook or paper. No result is claimed as new except the explicit application/combination; see `04_NOVELTY_COMPARISON_MATRIX.csv`.

---

## 1. Preliminaries and lemmas

Let \(F_n(H,P)=n^{-1}\sum_{e=1}^n\psi(D_e;H,P)\) and \(\bar\psi(H,P)=\mathbb E_{G_0^{(N)}}\psi(D;H,P)\). In the fixed-parent model the expectation is over the event law \(G_0^{(N)}\) at fixed \(P_N\); in the superpopulation model over \(G_0\) at \(P_0\). We write \(M_N\) for \(\bar\psi\) when the dependence on \(N\) matters.

### Lemma 1 (uniform law of large numbers for the score)

Assume \(\Theta\times\mathcal V\) is compact (or \(\mathcal V\) is a neighbourhood and \(\Theta\) compact), \(\psi(D;H,P)\) is continuous in \((H,P)\) for \(G_0\)-a.e. \(D\) and dominated by \(M(D)\in L^1(G_0)\) on \(\Theta\times\mathcal V\). Then
\[
\sup_{H\in\Theta,\ P\in\mathcal V}\big|F_n(H,P)-\bar\psi(H,P)\big|\xrightarrow{\ \rm a.s.\ }0.
\]

**Proof.** This is the standard uniform strong law of large numbers (Glivenko–Cantelli) for a pointwise measurable, dominated class of functions. The class \(\{(D,H,P)\mapsto\psi(D;H,P)\}\) is separable because \(\psi\) is continuous in \((H,P)\) and \(\Theta\times\mathcal V\) is separable; the dominating function \(M(D)\in L^1\) gives the required \(G_0\)-integrability. Apply van der Vaart (1998), Lemma 2.4 and Example 19.8, or Pollard (1984), Theorem II.24. \(\square\)

**Remark.** If only convergence in probability is needed, the same proof gives \(o_p(1)\); the \(L^2\) dominance in (S3) will be used for the CLT.

### Lemma 2 (existence, uniqueness and differentiation of \(H^*\))

Assume (S1)–(S3). Then for each \(P\in\mathcal V\) there is a unique \(H^*(P)\in\operatorname{int}\Theta\) with \(\bar\psi(H^*(P),P)=0\), the map \(P\mapsto H^*(P)\) is continuous, and if \(P\mapsto\bar\psi(H,P)\) is continuously differentiable at fixed \(H\) with derivative \(D_P\bar\psi(H,P)\), then
\[
D_PH^*(P)=-J(H^*(P),P)^{-1}\,D_P\bar\psi(H^*(P),P).
\tag{6.1}
\]
If moreover \(P\mapsto\bar\psi(H,P)\) is \(C^2\), then \(P\mapsto H^*(P)\) is \(C^2\).

**Proof.** Let \(\Phi(H,P)=\bar\psi(H,P)\). By (S3), \(J=\partial_H\Phi\le -c<0\) uniformly on \(\Theta\times\mathcal V\). Hence for each fixed \(P\), \(\Phi(\cdot,P)\) is strictly decreasing. Since \(\Phi(\cdot,P)\) is continuous on the compact interval and \(H^*(P)\in\operatorname{int}\Theta\) satisfies \(\Phi(H^*,P)=0\), the root is unique. Continuity of \(H^*\) follows from the implicit function theorem or directly: if \(P_m\to P\), any subsequence of \(H^*(P_m)\) has a limit point \(H_\infty\in\Theta\); by continuity \(\Phi(H_\infty,P)=0\), so \(H_\infty=H^*(P)\). The implicit function theorem applies because \(\partial_H\Phi=J\ne0\), giving continuous differentiability and (6.1). Differentiating (6.1) once more and using \(C^2\) regularity gives \(C^2\). \(\square\)

For the binned model, \(P\) is replaced by \(q\in\Delta^{K-1}\), and the same argument applies with \(\Theta\times\operatorname{int}(\Delta)\) because \(q_k>0\) on the interior.

### Lemma 3 (quadratic expansion of a \(C^2\) functional)

Let \(g:\mathcal U\subset\mathbb R^K\to\mathbb R\) be \(C^2\) on a convex compact neighbourhood \(\mathcal U\) of \(q\), with \(\|\nabla^2g\|_1\le C\) there. Then for \(q'\in\mathcal U\),
\[
\big|g(q')-g(q)-\nabla g(q)^\top(q'-q)\big|\le \frac C2\|q'-q\|_1^2.
\]

**Proof.** Taylor's theorem with integral remainder:
\[
g(q')-g(q)-\nabla g(q)^\top(q'-q)
=\int_0^1(1-t)\,(q'-q)^\top\nabla^2g\big(q+t(q'-q)\big)(q'-q)\,dt.
\]
Take absolute values and use \(\|A\|_1\le C\): \(|x^\top Ax|\le\|A\|_1\|x\|_1^2\le C\|x\|_1^2\); the integral of \((1-t)\) is \(1/2\). \(\square\)

---

## 2. Lemma 4 — local Z-estimator expansion (event level)

Let \(P\) be fixed, \(H_0^*=H^*(P)\in\operatorname{int}\Theta\). Assume:
1. \(\psi(D;H,P)\) is differentiable in \(H\) in a neighbourhood \(U\) of \(H_0^*\) with derivative \(\dot\psi(D;H,P)\), and \(\mathbb E\dot\psi(D;H,P)\) is continuous at \(H_0^*\) with \(\mathbb E\dot\psi(D;H_0^*,P)=J(P)<0\);
2. there is an integrable envelope \(L(D)\) with \(\mathbb E L(D)^2<\infty\) such that \(|\psi(D;H,P)|\le L(D)\) for all \(H\in U\);
3. \(\hat H\to H_0^*\) in probability and \(F_n(\hat H,P)=0\) for large \(n\).

Then
\[
\hat H-H_0^*=-\frac{F_n(H_0^*,P)}{\mathbb E\dot\psi(D;H_0^*,P)}+R_n,
\qquad R_n=O_p(n^{-1}),
\]
and
\[
\sqrt n\,(\hat H-H_0^*)\xrightarrow{\ d\ }N\!\left(0,\frac{\operatorname{Var}\{\psi(D;H_0^*,P)\}}{J(P)^2}\right).
\tag{6.2}
\]

**Proof.** By the mean-value theorem applied to \(H\mapsto F_n(H,P)\),
\[
0=F_n(\hat H,P)=F_n(H_0^*,P)+\dot F_n(\tilde H,P)(\hat H-H_0^*)
\]
with \(\tilde H\) between \(H_0^*\) and \(\hat H\). Because \(\hat H\to H_0^*\) and \((\dot\psi(D;H,P))\) is dominated by \(L(D)\), the uniform law of large numbers gives
\[
\dot F_n(\tilde H,P)=\dot F_n(H_0^*,P)+o_p(1)=J(P)+o_p(1).
\]
Since \(J(P)<0\) is bounded away from zero,
\[
\hat H-H_0^*=-\frac{F_n(H_0^*,P)}{\dot F_n(\tilde H,P)}
=-\frac{F_n(H_0^*,P)}{J(P)}+o_p(n^{-1/2}),
\]
which is the first claim with \(R_n=o_p(n^{-1/2})\). To get the sharper quadratic remainder, expand \(F_n(\hat H,P)\) to second order:
\[
0=F_n(H_0^*)+J(P)(\hat H-H_0^*)+\tfrac12\ddot F_n(\tilde{\tilde H})(\hat H-H_0^*)^2+o_p(|\hat H-H_0^*|^2)
\]
(with \(\ddot F_n=O_p(1)\) by the uniform law for \(\partial_H^2\psi\), if it exists and is dominated). Since \(\hat H-H_0^*=O_p(n^{-1/2})\), the quadratic term is \(O_p(n^{-1})\); rearranging gives the sharper \(R_n=O_p(n^{-1})\). The CLT follows from the Lindeberg–Lévy theorem for the i.i.d. bounded-variance variables \(\psi(D_e;H_0^*,P)\) (mean zero at \(H^*\)), divided by \(J(P)\); the \(o_p(n^{-1/2})\) remainder is negligible. \(\square\)

**Remark.** If \(H\mapsto\psi\) is only once differentiable, the proof gives \(R_n=o_p(n^{-1/2})\); the \(O_p(n^{-1})\) statement in Theorem 5 needs the second derivative and envelope. Both versions are enough for (5.12); the sharper one is used in Experiment G.

---

## 3. Proof of Theorem 1

**Part 1 (consistency).** Fix the catalogue \(\hat P_N\in\mathcal V\). By Lemma 1, \(\sup_{H\in\Theta}|F_n(H,\hat P_N)-\bar\psi(H,\hat P_N)|\to0\) a.s. Let \(H_N^*=H^*(\hat P_N)\) and let \(\delta>0\) be small enough that \([H_N^*-\delta,H_N^*+\delta]\subset\Theta\). By (S2) and (S3), \(\bar\psi(H_N^*,\hat P_N)=0\) and \(\bar\psi(\cdot,\hat P_N)\) is strictly decreasing with \(J\le-c<0\). Hence there exists \(m_\delta>0\) depending only on the compact set \(\Theta\setminus(H_N^*-\delta,H_N^*+\delta)\) and the uniform bound \(J\le-c\) such that
\[
\min_{H\in\Theta:\,|H-H_N^*|\ge\delta}|\bar\psi(H,\hat P_N)|=m_\delta>0.
\]
For all large \(n\), \(\sup_H|F_n-\bar\psi|<m_\delta/2\). On the two boundary points \(H_N^*\pm\delta\), \(F_n\) has the sign of \(\bar\psi\), i.e. \(F_n(H_N^*-\delta)>0>F_n(H_N^*+\delta)\). By the intermediate value theorem, \(F_n(\cdot,\hat P_N)\) has a zero in \((H_N^*-\delta,H_N^*+\delta)\). Since \(\hat H\) is a root with \(F_n(\hat H,\hat P_N)\to0\), taking \(\delta\downarrow0\) along a countable sequence gives \(\hat H\to H_N^*\) a.s. Conversely, if the estimator picks an arbitrary root, the strict monotonicity of \(\bar\psi\) implies uniqueness for large \(n\) (any two roots would lie in a \(\delta\)-neighbourhood and, for small \(\delta\), would force \(J=0\) between them, contradicting \(J\le-c\)). This gives the a.s. statement conditionally on \(\hat P_N\), hence unconditionally by Fubini.

**Part 2 (event CLT).** Condition on \(\hat P_N\). The events \(D_e\) are i.i.d. with law \(G_0^{(N)}\); the score \(\psi(\cdot;H_N^*,\hat P_N)\) has mean zero and finite variance \(\tau_e^2(\hat P_N)J_N^2\) by (S3)/(S5). Lemma 4 with \(P=\hat P_N\) gives
\[
\sqrt{n_e}\,(\hat H-H_N^*)=-\frac{1}{\sqrt{n_e}J(\hat P_N)}\sum_{e=1}^{n_e}\psi(D_e;H_N^*,\hat P_N)+o_p(1),
\]
and the Lindeberg–Lévy CLT gives \(N(0,\tau_e^2(\hat P_N))\). Since the left side is a measurable function of \((D,\hat P_N)\) and the conditional convergence holds for a.e. \(\hat P_N\), the unconditional convergence in distribution follows by dominated convergence of characteristic functions; the convergence is uniform in \(t\) if \(\tau_e^2\) is continuous and the variances are bounded. \(\square\)

### Proof of Corollary 1.1

**Bias.** Write \(\hat q\) for the raw bin histogram, \(\hat q_k=n_k^{-1}\sum_{i\in\mathcal C_N\cap k}1\) with \(n=\sum_i R_i\). On the event \(n>0\) (probability \(1-e^{-cN}\)), \(\hat q_k\) is a ratio of two sample means. For \(p_k=1/K\) and constant \(\pi\):
\[
\hat q_k-p_k
=\frac{N^{-1}\sum_{i\in k}(R_i-\pi)}{N^{-1}\sum_iR_i}
-\frac{p_k\,N^{-1}\sum_i(R_i-\pi)}{N^{-1}\sum_iR_i}
=\frac{1}{N}\sum_{i=1}^N\frac{R_i-\pi}{\pi}\left(1_{k(i)=k}-p_k\right)+O_p(N^{-1}).
\tag{6.3}
\]
Check the algebra: the numerator of \(\hat q_k\) is \(p_kN+U_k\) where \(U_k=\sum_i 1_{k(i)=k}(R_i-\pi)\); the denominator is \(\pi N+U\) with \(U=\sum_i(R_i-\pi)=O_p(\sqrt N)\). Then
\[
\frac{p_kN+U_k}{\pi N+U}=\frac{p_k+U_k/N}{\pi+U/N}
=p_k+\frac{U_k-\pi p_k(U/\pi)}{\pi N}+O_p(N^{-1})
=p_k+\frac{U_k-p_kU}{\pi N}+O_p(N^{-1}).
\]
Since \(U_k-p_kU=\sum_i(R_i-\pi)(1_{k(i)=k}-p_k)\), (6.3) follows. The expectation of the first term is zero, so \(\mathbb E\hat q_k=p_k+O(N^{-1})\); right-multiplication by \(1/N\) and summing over \(k\) shows \(\mathbb E\| \hat q-p\|_1=O(N^{-1})\), and by Lemma 3, \(\mathbb E\{H^*(\hat q)-H_0\}=O(N^{-1})\) because the linear term has mean zero.

**Variance.** Let \(\phi_k=\partial_{q_k}H^*(p)-\sum_l p_l\partial_{q_l}H^*(p)\) be the centred gradient. By Lemma 3,
\[
H^*(\hat q)-H_0=\sum_k\phi_k(\hat q_k-p_k)+R,\qquad |R|\le C\|\hat q-p\|_1^2.
\]
Substituting (6.3), the linear term is
\[
\sum_k\phi_k(\hat q_k-p_k)
=\frac{1}{N}\sum_{i=1}^N\frac{R_i-\pi}{\pi}\sum_k\phi_k(1_{k(i)=k}-p_k)+O_p(N^{-1})
=\frac{1}{N}\sum_{i=1}^N\frac{R_i-\pi}{\pi}\phi_{k(i)}+O_p(N^{-1}),
\tag{6.4}
\]
using \(\sum_kp_k\phi_k=0\). The first term on the right has mean zero; its variance is
\[
\frac{1}{N^2}\sum_{i=1}^N\frac{\operatorname{Var}(R_i)}{\pi^2}\phi_{k(i)}^2
=\frac{1}{N^2}\sum_{i=1}^N\frac{\pi(1-\pi)}{\pi^2}\phi_{k(i)}^2
=\frac{1-\pi}{\pi N^2}\sum_{i=1}^N\phi_{k(i)}^2
=\frac{1-\pi}{\pi N}\cdot\frac1K\sum_{k=1}^K\phi_k^2,
\tag{6.5}
\]
because there are \(N/K\) units in each bin. Finally, \(\|\hat q-p\|_1=O_p(N^{-1/2})\), so \(\operatorname{Var}(R)=O(N^{-2})\) and \(\operatorname{Cov}(\text{linear},R)=O(N^{-3/2})\) by Cauchy–Schwarz; hence (5.1) follows. For the converse, (6.4) is a non-degenerate weighted sum of independent Bernoulli variables iff not all \(\phi_{k(i)}\) are equal (with \(\pi\in(0,1)\)); if \(\phi\equiv c\) then \(\hat q-p\) is orthogonal to the constant vector and the linear term is identically zero. When \(\pi=1\), \(\hat q=p\) a.s. and the variance is zero.* \(\square\)

**Total variance with fixed \(N\).** Condition on \(\hat q\); Theorem 1 gives \(\operatorname{Var}(\hat H\mid\hat q)=\tau_e^2(\hat q)/n_e+o(n_e^{-1})\). Applying the law of total variance (or Theorem 3) gives the final display.

---

## 4. Proof of Theorem 2

Let \(A_N=H^*(\hat P_N)-H_0\) and \(B_N=\hat H-H^*(\hat P_N)\). Write
\[
\hat H-H_0=A_N+B_N.
\]
By (5.3), \(\sqrt N A_N\Rightarrow N(0,\tau_c^2)\). By (5.4) and (5.5), conditionally on \(\hat P_N\),
\[
\sqrt{n_e}B_N\Rightarrow N(0,\tau_e^2)\quad\text{in probability},
\]
and the bias condition ensures centring at \(H^*(\hat P_N)\) is legitimate.

**Case 1: \(N/n_e\to\lambda\in(0,\infty)\).** For any \(t\in\mathbb R\), use the tower property:
\[
\mathbb E\,e^{it\sqrt N(\hat H-H_0)}
=\mathbb E\Big[e^{it\sqrt N A_N}\,
\mathbb E\big(e^{it\sqrt{N/n_e}\,\sqrt{n_e}B_N}\mid\hat P_N\big)\Big].
\]
Since \(\sqrt{N/n_e}\to\sqrt\lambda\) and the conditional characteristic function of \(\sqrt{n_e}B_N\) converges to \(e^{-t^2\tau_e^2/2}\) uniformly in a neighbourhood of zero, the conditional expectation converges in probability to \(e^{-\lambda t^2\tau_e^2/2}\). The first factor \(e^{it\sqrt N A_N}\) converges in distribution to \(e^{itZ_c}\), \(Z_c\sim N(0,\tau_c^2)\), and is bounded by 1; by the bounded convergence theorem,
\[
\mathbb E\,e^{it\sqrt N(\hat H-H_0)}
\to e^{-t^2\tau_c^2/2}\,e^{-\lambda t^2\tau_e^2/2}
=e^{-t^2(\tau_c^2+\lambda\tau_e^2)/2}.
\]
This is the characteristic function of \(N(0,\tau_c^2+\lambda\tau_e^2)\), proving (5.6).

**Case 2: \(N/n_e\to0\).** Set \(s_N=\sqrt{N/n_e}\to0\). Then \(\sqrt N A_N\Rightarrow N(0,\tau_c^2)\) and
\[
\mathbb E\,e^{it\sqrt N(\hat H-H_0)}
=\mathbb E\Big[e^{it\sqrt N A_N}\,
\mathbb E\big(e^{it s_N\sqrt{n_e}B_N}\mid\hat P_N\big)\Big].
\]
For fixed \(t\), \(s_N\to0\) and the conditional characteristic function of \(\sqrt{n_e}B_N\) is continuous at zero and bounded by 1 on a neighbourhood; hence \(\mathbb E(e^{it s_N\sqrt{n_e}B_N}\mid\hat P_N)\to1\) in probability. Bounded convergence gives \(\mathbb E e^{it\sqrt N(\hat H-H_0)}\to e^{-t^2\tau_c^2/2}\), proving the first claim in (5.7). The statement about the event term is the definition \(s_N\to0\) together with \(\sqrt{n_e}B_N=O_p(1)\).

**Case 3: \(N/n_e\to\infty\).** Let \(r_N=\sqrt{n_e/N}\to0\). Then
\[
\sqrt{n_e}(\hat H-H_0)=r_N\cdot\sqrt N A_N+\sqrt{n_e}B_N.
\]
The first term is \(o_p(1)\) because \(\sqrt N A_N=O_p(1)\) and \(r_N\to0\). The second term converges conditionally, hence unconditionally, to \(N(0,\tau_e^2)\) by (5.4); Slutsky yields (5.8).

**Part 4.** The normalisation \(v_N^{-1/2}\) is the positive square root of \(v_N=\tau_c^2/N+\tau_e^2/n_e\). If both \(\tau_c^2,\tau_e^2>0\), \(v_N\asymp\max(N^{-1},n_e^{-1})\). Writing \(v_N^{-1/2}=(v_N N)^{-1/2}\sqrt N\) with \(v_NN=\tau_c^2+\tau_e^2N/n_e\), Cases 1–3 show that either the balanced case applies or one of the terms dominates; in all cases Slutsky gives (5.9). When \(\tau_c^2=0\), (5.3) degenerates and the same argument with \(\sqrt{n_e}B_N\) gives the event-only statement; when \(\tau_e^2=0\), the event term is identically zero. \(\square\)

---

## 5. Proof of Theorem 3

**Exact identity.** Let \(Y=\hat H\), \(X=\hat P_N\), \(h(X)=H^*(X)\), and \(b(x)=\mathbb E[Y\mid X=x]-h(x)\). Write \(Y=h(X)+b(X)+\varepsilon\) where \(\varepsilon=Y-h(X)-b(X)\). Then \(\mathbb E[\varepsilon\mid X]=0\) and \(\operatorname{Cov}(h(X)+b(X),\varepsilon)=\mathbb E[(h(X)+b(X))\,\mathbb E(\varepsilon\mid X)]=0\). Using bilinearity of covariance and the tower property,
\[
\operatorname{Var}(Y)
=\operatorname{Var}(h(X)+b(X))+\operatorname{Var}(\varepsilon)
=\operatorname{Var}(h(X))+\operatorname{Var}(b(X))+2\operatorname{Cov}(h(X),b(X))
+\mathbb E[\operatorname{Var}(Y\mid X)],
\]
since \(\operatorname{Var}(\varepsilon)=\mathbb E[\varepsilon^2]=\mathbb E[\mathbb E(\varepsilon^2\mid X)]=\mathbb E[\operatorname{Var}(Y\mid X)]\) because \(\mathbb E[\varepsilon\mid X]=0\). This is (5.10).

**Leading order.** For \(X=\hat P_N\), Lemma 4 (conditional on \(X\), with \(H=H^*(X)\)) gives
\[
\hat H-H^*(X)=-\frac{F_{n_e}(H^*(X),X)}{J(X)}+O_p(n_e^{-1}),
\]
and taking conditional expectations,
\[
b(X)=-\mathbb E\left[\frac{F_{n_e}(H^*(X),X)}{J(X)}\Big|\,X\right]+O(n_e^{-1}).
\]
Since \(F_{n_e}(H^*(X),X)\) is an average of i.i.d. zero-mean scores (given the parent and catalogue), its conditional expectation is zero; hence \(b(X)=O(n_e^{-1})\). Also, conditional on \(X\),
\[
\operatorname{Var}(\hat H\mid X)=\frac{\operatorname{Var}\{\psi(D;H^*(X),X)\}}{n_e\,J(X)^2}+o(n_e^{-1})=\frac{\tau_e^2(X)}{n_e}+o(n_e^{-1}).
\]
Now \(\operatorname{Var}(H^*(\hat P_N))=\tau_c^2/N+o(N^{-1})\) by (5.3) and the delta method, and \(\mathbb E[\tau_e^2(\hat P_N)]=\tau_e^2+o(1)\) by continuity at the target. Finally
\[
\operatorname{Var}(b(\hat P_N))=O(n_e^{-2}),\qquad
2|\operatorname{Cov}(H^*,b)|\le2\sqrt{\operatorname{Var}(H^*)\operatorname{Var}(b)}=O(N^{-1/2}n_e^{-1}),
\]
and \(N^{-1/2}n_e^{-1}=\sqrt{N^{-1}n_e^{-2}}\le\frac12(N^{-1}+n_e^{-2})=o(N^{-1}+n_e^{-1})\). Also \(n_e^{-2}=o(n_e^{-1})\) and \(o(N^{-1})+o(n_e^{-1})=o(N^{-1}+n_e^{-1})\). Combining gives (5.12). \(\square\)

---

## 6. Proof of Theorem 4 and the dark-siren formulas

### 6.1 Exact expectation and variance

Let \(R_i\sim\text{Bernoulli}(\pi_i)\) independent, \(y_i\) fixed. Then
\[
\mathbb E\widehat V_{\rm HT}
=\sum_{i=1}^N\mathbb E[R_i]\,(1-\pi_i)\frac{y_i^2}{\pi_i^2}
=\sum_{i=1}^N\pi_i(1-\pi_i)\frac{y_i^2}{\pi_i^2}
=\sum_{i=1}^N(1-\pi_i)\frac{y_i^2}{\pi_i}.
\]
On the other hand
\[
\operatorname{Var}(\hat T)
=\operatorname{Var}\left(\sum_{i=1}^N\frac{R_iy_i}{\pi_i}\right)
=\sum_{i=1}^N\frac{\operatorname{Var}(R_i)y_i^2}{\pi_i^2}
=\sum_{i=1}^N\frac{\pi_i(1-\pi_i)y_i^2}{\pi_i^2},
\]
which equals the same expression. This proves (5.14). For general designs,
\[
\mathbb E\left[\sum_{i,j\in s}\frac{\Delta_{ij}}{\pi_{ij}}\frac{\phi_i\phi_j}{\pi_i\pi_j}\right]
=\sum_{i,j=1}^N\frac{\Delta_{ij}}{\pi_{ij}}\frac{\pi_{ij}\phi_i\phi_j}{\pi_i\pi_j}
=\sum_{i,j=1}^N\Delta_{ij}\frac{\phi_i\phi_j}{\pi_i\pi_j},
\]
which proves unbiasedness of (5.17). For the diagonal estimator, restricting (5.17) to \(i=j\) gives
\[
\sum_{i\in s}\frac{\Delta_{ii}}{\pi_{ii}}\frac{\phi_i^2}{\pi_i^2}
=\sum_{i\in s}\frac{\pi_i(1-\pi_i)}{\pi_i}\frac{\phi_i^2}{\pi_i^2}
=\sum_{i\in s}(1-\pi_i)\frac{\phi_i^2}{\pi_i^2},
\]
which is (5.15) up to \(N^{-2}\). If \(\Delta_{ij}\ne0\) for some \(i\ne j\), dropping those terms changes the expectation by \(N^{-2}\sum_{i\ne j}\Delta_{ij}\phi_i\phi_j/(\pi_i\pi_j)\), which is generally non-zero; the estimator is unbiased only when all these covariances vanish.

### 6.2 Consistency with estimated weights and influence

Write \(\hat V=\hat N^{-2}\sum_{i\in s}(1-\hat\pi_i)\hat\phi_i^2/\hat\pi_i^2\) and \(V=N^{-2}\sum_i(1-\pi_i)\phi_i^2/\pi_i\). Assume \(\hat\pi_i\to\pi_i\), \(\hat\phi_i\to\phi_i\) and \(\hat N/N\to1\) in probability, uniformly over \(i\), with \(\pi_i\) bounded below by \(c>0\) and \(\hat\pi_i\) bounded below by \(c/2\) for large \(N\). Then
\[
\hat N^{-2}\sum_{i\in s}(1-\hat\pi_i)\frac{\hat\phi_i^2}{\hat\pi_i^2}
-\hat N^{-2}\sum_{i\in s}(1-\pi_i)\frac{\phi_i^2}{\pi_i^2}
=o_p(\hat N^{-2}N)=o_p(1),
\]
because the sum has \(O_p(N)\) terms, each \(o_p(1)\) on the event of uniform convergence, and the factors \(1/\hat\pi_i^2\) are bounded. Next,
\[
\frac{1}{\hat N^2}\sum_{i\in s}(1-\pi_i)\frac{\phi_i^2}{\pi_i^2}
-\frac{1}{N^2}\sum_{i=1}^N(1-\pi_i)\frac{\phi_i^2}{\pi_i}
\]
is \(o_p(1)\) by the design LLN for the sum (the summands \(R_i(1-\pi_i)\phi_i^2/\pi_i^2\) have expectation \(N^{-1}\sum_i(1-\pi_i)\phi_i^2/\pi_i\) after division by \(N^2\); apply the weak law under the design and the consistency \(\hat N/N\to1\)). Hence \(\hat V/V\to1\) in probability. The Wald coverage statement follows from Theorem 2(1) and Slutsky's theorem, since \(\hat V_{\rm event}\) is a consistent estimator of \(\tau_e^2/n_e\) by Lemma 4. \(\square\)

### 6.3 Proposition 5.1: fixed-size SRS and clusters

**SRS.** Let \(s\) be uniform among subsets of size \(n=\pi N\). Then \(\pi_i=\pi\) and \(\pi_{ij}=\pi(n-1)/(N-1)\) for \(i\ne j\), so \(\Delta_{ij}=-\pi(1-\pi)/(N-1)\). The linearised functional is \(N^{-1}\sum_{i\in s}\phi_i/\pi=\bar\phi_s\) because \(n/N=\pi\). The standard SRS variance of \(\bar\phi_s\) is
\[
V=\frac{1-\pi}{\pi N}\cdot\frac{1}{N-1}\sum_i(\phi_i-\bar\phi_N)^2
=\frac{1-\pi}{\pi N^2}\cdot\frac{N}{N-1}\sum_i(\phi_i-\bar\phi_N)^2.
\]
With \(\bar\phi_N=0\), \(V=\frac{1-\pi}{\pi N^2}\cdot\frac{N}{N-1}\sum_i\phi_i^2\). The diagonal estimator has expectation
\[
\mathbb E\widehat V_{\rm diag}
=\frac{1}{N^2}\sum_i\pi(1-\pi)\frac{\phi_i^2}{\pi^2}
=\frac{1-\pi}{\pi N^2}\sum_i\phi_i^2.
\]
Therefore \(\mathbb E\widehat V_{\rm diag}/V=(N-1)/N<1\): the diagonal formula slightly underestimates the fixed-size SRS variance, by an \(O(1/N)\) factor. This is the standard finite-population effect; it vanishes as \(N\to\infty\) and is distinct from the first-order failure under clustering. \(\square\)

**Cluster design.** Let \(M\) clusters of size \(m\), \(N=Mm\), and let \(s\) be an SRS of \(m_c=\pi M\) clusters. Assume the influence is constant within a cluster: \(\phi_i=\phi_{c(i)}\). Then the linearised functional is
\[
\frac1{N\pi}\sum_{c\in s}\sum_{i\in c}\phi_{c(i)}
=\frac{m}{N\pi}\sum_{c\in s}\phi_c
=\frac{1}{M\pi}\sum_{c\in s}\phi_c,
\]
which is the HT mean of the cluster-level variable \(\phi_c\) over \(M\) clusters. Its variance is
\[
V=\frac{1}{M^2\pi^2}M^2\frac{1-\pi}{m_c}S_\phi^2
=\frac{1-\pi}{\pi M}S_\phi^2\cdot\frac{M}{M-1}? 
\]
Let us be exact. For SRS of \(m_c\) clusters, \(\operatorname{Var}(m_c^{-1}\sum_{c\in s}\phi_c)=(1-f_c)S_C^2/m_c\), where \(S_C^2=(M-1)^{-1}\sum_c(\phi_c-\bar\phi_C)^2\) and \(f_c=\pi\). Multiply by \((M/m_c)^2\) for the mean over all \(M\) clusters: the HT mean is \((1/(M\pi))\sum_{c\in s}\phi_c=(1/m_c)\sum_{c\in s}\phi_c\) (since \(M\pi=m_c\)). So \(V=(1-\pi)S_\phi^2/m_c=(1-\pi)S_\phi^2/(\pi M)\). The diagonal estimator is
\[
\widehat V_{\rm diag}
=\frac{1}{N^2}\sum_{i\in s}(1-\pi)\frac{\phi_i^2}{\pi^2}
=\frac{1}{M^2m^2}\frac{1-\pi}{\pi^2}m\sum_{c\in s}\phi_c^2
=\frac{1-\pi}{\pi^2M^2m}\sum_{c\in s}\phi_c^2.
\]
Its expectation is
\[
\mathbb E\widehat V_{\rm diag}
=\frac{1-\pi}{\pi^2M^2m}\cdot m_c\,\mathbb E_{c\in\mathcal C}\phi_c^2? 
\]
Careful: \(\sum_{c\in s}\phi_c^2\) has expectation \(m_c\cdot\frac1M\sum_{c=1}^M\phi_c^2=\pi M\cdot\frac1M\sum_c\phi_c^2=\pi\sum_c\phi_c^2\). Hence
\[
\mathbb E\widehat V_{\rm diag}
=\frac{1-\pi}{\pi^2M^2m}\cdot\pi\sum_{c=1}^M\phi_c^2
=\frac{1-\pi}{\pi M^2m}\sum_{c=1}^M\phi_c^2.
\]
With \(N=Mm\), note \(\sum_i\phi_i^2=m\sum_c\phi_c^2\), so this equals \(\frac{1-\pi}{\pi N^2}\sum_i\phi_i^2\), consistent with the general formula. The ratio to true variance is
\[
\frac{\mathbb E\widehat V_{\rm diag}}{V}
=\frac{\frac{1-\pi}{\pi M^2m}\sum_c\phi_c^2}
{\frac{1-\pi}{\pi M}S_\phi^2}
=\frac{\sum_c\phi_c^2}{Mm\,S_\phi^2}
=\frac{\mathbb E_M[\phi_c^2]}{m\,S_\phi^2}
\to \frac{1}{m}\quad(M\to\infty, \bar\phi_C=0),
\]
since \(S_\phi^2\to\operatorname{Var}(\phi_C)\) and \(\mathbb E_M\phi_c^2\to\operatorname{Var}(\phi_C)\) when the cluster mean is zero. Thus the diagonal estimator underestimates the design variance by a factor \(m\): the true variance is about \(m\) times the diagonal formula. This matches the heuristic that clustering destroys \(m\)-fold information but the diagonal formula assumes \(m\) independent units per cluster. In Experiment E (\(m=32\)), the ratio should be near \(1/32\approx0.031\), and the coverage with the diagonal formula should be far below nominal. \(\square\)

### 6.4 Score, derivative and influence in the dark-siren model

For \(x_k=c z_k/H\), \(\tilde s_k=s_{\rm rel}x_k\), and mixture weights
\[
w_k(H,q)=\frac{q_k\,\mathcal N(D;x_k,\tilde s_k^2)}{\sum_l q_l\,\mathcal N(D;x_l,\tilde s_l^2)},
\]
the score is
\[
\psi(D;H,q)=\partial_H\log L_e(H;q)
=\frac1H\,m(D;H,q),\qquad m(D;H,q)=\sum_k w_k\,g_k,
\quad
g_k=1-\frac{D(D-x_k)}{s_{\rm rel}^2x_k^2}.
\tag{6.6}
\]
Derivation: \(\log L_e=\log\sum_kq_k(2\pi\tilde s_k^2)^{-1/2}\exp\{-(D-x_k)^2/(2\tilde s_k^2)\}\); using \(\partial_Hx_k=-x_k/H\),
\[
\partial_H\log \mathcal N(D;x_k,\tilde s_k^2)
=\frac{\partial_{x}\log\mathcal N(D;x,\tilde s^2)}{H}\Big|_{x=x_k}
=\frac{1}{H}\left(1-\frac{D(D-x_k)}{s_{\rm rel}^2x_k^2}\right)=g_k/H.
\]
Since \(\partial_H\log L_e=\sum_kw_k\,\partial_H\log\mathcal N(D;x_k,\tilde s_k^2)=\sum_kw_k g_k/H\), (6.6) holds.

The \(H\)-derivative is
\[
\partial_H\psi=\frac1{H^2}\left(\mathbb E_w[\partial_H g]\cdot H+\operatorname{Var}_w(g)-m\right)
=\frac{1}{H}\left(\mathbb E_w[\partial_H g]+\frac{\operatorname{Var}_w(g)}{H}\right)-\frac{m}{H^2},
\]
with
\[
\partial_H g_k=\frac{D(x_k-2D)}{s_{\rm rel}^2x_k^2\,H},
\]
which is exactly what `sim_core.score_stats` computes (`dg`, `Edg`, `Eg2`, `Var`, `dm`, `dscore`).

The \(q\)-derivative is
\[
\frac{\partial\psi}{\partial q_k}
=\frac1H\cdot\frac{w_k}{q_k}(g_k-m),
\]
because \(\partial w_l/\partial q_k=w_l(\delta_{lk}-w_k)/q_k\). Averaging over events gives \(D_k=\partial_q\bar\psi(H,q)\); then
\[
\phi_k^{\rm raw}=-\frac{D_k}{J},\qquad
\phi_k=\phi_k^{\rm raw}-\sum_lq_l\phi_l^{\rm raw},
\tag{6.7}
\]
which is the influence used in `sim_core`. This establishes the formulas promised in `02` §3.3 and the mapping to (2.5).

---

## 7. Proof of Theorem 5

**Catalogue remainder.** By Lemma 3 applied to \(q\mapsto H^*(q)\) on a compact neighbourhood of \(q\),
\[
H^*(\hat q)=H^*(q)+\nabla H^*(q)^\top(\hat q-q)+R_c,\qquad |R_c|\le\frac{C_1}{2}\|\hat q-q\|_1^2.
\]
Because \(\nabla H^*\) is invariant under adding a multiple of the all-ones vector (the simplex constraint), we may replace \(\nabla H^*(q)\) by its centring \(\phi(q)=\nabla H^*(q)-\sum_kq_k\nabla H^*(q)\) without changing the linear term (since \(\sum_k(\hat q_k-q_k)=0\)). This gives (5.22). Since \(\|\hat q-q\|_1=O_p(N^{-1/2})\), \(R_c=O_p(N^{-1})\).

**Event remainder.** Let \(H^*=H^*(\hat q)\). Apply Lemma 4 conditional on \(\hat q\) (with second-order version): \(H\mapsto F_{n_e}(H,\hat q)\) satisfies \(F_{n_e}(\hat H,\hat q)=0=F_{n_e}(H^*,\hat q)+J(\hat q)(\hat H-H^*)+\frac12\partial_H^2F_{n_e}(\tilde H,\hat q)(\hat H-H^*)^2\) with \(\tilde H\) between \(H^*\) and \(\hat H\). Since \(\hat H-H^*=O_p(n_e^{-1/2})\) and \(\partial_H^2F_{n_e}=O_p(1)\) by the uniform law for the dominated second derivative, the quadratic term is \(O_p(n_e^{-1})\); since \(J(\hat q)\to J<0\) in probability,
\[
\hat H-H^*(\hat q)=-\frac{F_{n_e}(H^*(\hat q),\hat q)}{J(\hat q)}+O_p(n_e^{-1}),
\]
which is (5.23).

**Combining to (5.24).** Substitute \(\hat H-H_0=H^*(\hat q)-H_0+(\hat H-H^*(\hat q))\) and use (5.22)–(5.23). For the event term,
\[
\frac{F_{n_e}(H^*(\hat q),\hat q)}{J(\hat q)}
=\frac{F_{n_e}(H_0,q)}{J}+\left[\frac{F_{n_e}(H^*(\hat q),\hat q)}{J(\hat q)}-\frac{F_{n_e}(H_0,q)}{J}\right].
\]
The bracket equals a sum of two differences: \(F_{n_e}(H^*(\hat q),\hat q)-F_{n_e}(H_0,q)\), which is \(O_p(\|\hat q-q\|_1+|\hat H-H_0|)\) by smoothness and the LLN, and \(J(\hat q)^{-1}-J^{-1}=O_p(\|\hat q-q\|_1)\). Wait—to obtain the stated remainder \(O_p(N^{-1}+n_e^{-1})\), use the two-variable Taylor expansion of the deterministic function \((H,q)\mapsto F_{n_e}(H,q)\) around \((H_0,q)\) at \((H^*, \hat q)\). Its first-order terms are \(\partial_qF_{n_e}(H_0,q)^\top(\hat q-q)\) and \(\partial_HF_{n_e}(H_0,q)(H^*-H_0)\). The second-order terms are bounded by
\[
C\big(\|\hat q-q\|_1^2+(H^*-H_0)^2+\|\hat q-q\|_1|H^*-H_0|\big)
=O_p(N^{-1}+n_e^{-1}),
\]
because \(H^*-H_0=O_p(N^{-1/2})\), \(\|\hat q-q\|_1=O_p(N^{-1/2})\), and the cross term is bounded by AM–GM. Note \(F_{n_e}(H_0,q)\) is the empirical event score at the truth \(H_0\) with the true catalogue \(q\), with mean zero; the linear-in-\(H\) term combines with the \((H^*-H_0)\) term to reproduce \(-\phi(q)^\top(\hat q-q)\) by the implicit-function relation \(J\phi+D_q\bar\psi=0\), up to an empirical-mean replacement error of order \(O_p(n_e^{-1/2}\|\hat q-q\|_1)=O_p((N n_e)^{-1/2})\) in the event-mean derivative, which is absorbed by AM–GM into \(O_p(N^{-1}+n_e^{-1})\). The linear-in-\(q\) term from \(F_{n_e}\) and the event score combine into the stated \(-J^{-1}n_e^{-1}\sum_e\psi(D_e;H_0,q)\). This yields (5.24), and the bound (5.25) is the sum of the two quadratic remainders plus the cross term. Finally, (5.26) follows by dividing the remainder \(O_p(N^{-1}+n_e^{-1})\) by \((N^{-1}+n_e^{-1})^{1/2}\), which is \(o_p(1)\). \(\square\)

**Remark on \(q_k=0\).** If \(q_k=0\) for some \(k\), then \(q\mapsto H^*(q)\) need not be \(C^2\) at \(q\), because the log in the mixture likelihood is not smooth at zero weights; (5.22) then requires a separate argument (or restriction to the support). In the simulations, all \(K=32\) equal-probability quadrature cells have \(q_k=1/32>0\), and selected counts in all cells are positive with probability tending to one as \(N\to\infty\).

**Remark on the cross term order.** It is important that the cross term \(\|\hat q-q\|_1|H^*-H_0|\) is \(O_p(N^{-1})\), not \(O_p(N^{-1/2})\): both factors are \(O_p(N^{-1/2})\). The event remainder is \(O_p(n_e^{-1})\) plus the cross between the event empirical mean and catalogue fluctuation, which is \(O_p((Nn_e)^{-1/2})=O_p(N^{-1}+n_e^{-1})\). Hence the total remainder rate is \(N^{-1}+n_e^{-1}\), consistent with the simulation scaling in Experiment G.

---

## 8. Scope: what is proved and what is not

**Proved here (some as known special cases):** Lemma 1–4, Theorem 1, Corollary 1.1, Theorem 2 (under (S1)–(S5) and the stated conditional CLT), Theorem 3, Theorem 4 including (5.14), (5.17), (5.19) and Propositions 5.1 (SRS and cluster), and Theorem 5 under \(C^2\) regularity.

**Not proved here:**

1. **Validation-sample asymptotics.** If \(\hat\pi_i=\pi(W_i;\hat\theta_V)\) with \(\hat\theta_V\) from an independent validation sample of size \(n_v\), adding \(\partial_\theta H^*(\hat\theta_V-\theta_0)\) to the variance is a first-order linearisation; a full proof requires a joint CLT for \((\hat q,\hat\theta_V)\) and a consistent estimator of \(\operatorname{Var}(\hat\theta_V)\). This is standard two-phase theory (Saegusa–Wellner 2013; Breslow–Cain 1988) and is stated only as a decomposition in `02` §6, not as a theorem.
2. **Spatially dependent selection.** For a dependent random field of inclusion indicators, the joint-\(\pi\) or block formula is consistent under high-entropy/design-based regularity conditions not formalised here. Experiment E covers the simpler cluster design; the realistic mock (Experiment H) uses independent Bernoulli conditional on covariates, not a spatial dependence model.
3. **Misspecification bias.** The pseudo-true value \(H^\dagger\) and the bias \(H^\dagger-H_0\) are defined, but no uniform bound is proved; only the bright-cut experiment illustrates bias from using the wrong host distribution.
4. **Non-smooth scores / weak identification.** If \(J\to0\) or the score is discontinuous, Theorems 1–5 can fail; no rate theory is given (e.g. near-flat likelihood in dark-siren analyses with few events).
5. **Real astronomical validation.** No theorem can establish empirical validity on real data; this report's "realistic" experiment is synthetic.
6. **Novelty.** No mathematical claim here is new; see `03` and `04`.
