# Stage 3 — Theorem 7: independent re-derivation and repair of Remark 1

Labels: VERIFIED-BY-HAND; NUMERICAL-EXACT (`s3_theorem7_exact_decomposition.py`, enumeration, residual ≤4e-18).

## 3.1 What the manuscript claims
Hájek H(β,R)=ΣR_ic_i(β)h_i/ΣR_ic_i(β); validation data independent of R; H0=H(β\*,R), g=∇_βH(β\*,R), Σ_n=Var β̂, m_n=Eβ̂−β\*, s_R²=Var_R H0=V_cat. Theorem 7: Var H(β̂,R)=V_cat+E_R[g′Σ_ng]+2Cov_R(H0,g)′m_n+Rem, |Rem|≤C(s_R/n+n^{−3/2}); Remark 1: the cross term "does not vanish… vanishes only if centred at Eβ̂ or Cov_R(H0,g)=0; statements that it vanishes or is higher order are incorrect".

## 3.2 Re-derivation
Exact (no approximation): Var H=E_R Var(H|R)+Var_R E[H|R]. Define the **conditional bias** b(R)=E[H(β̂,R)|R]−H0(R) (exact, parametrisation-free). Then
Var H = V_cat + E_R Var(H|R) + 2Cov_R(H0,b) + Var_R(b). (★ exact)
Taylor in δ (H smooth, third derivative bounded on the Lemma-4 ball uniformly in R; bad event exponentially small): H=H0+g′δ+½δ′Hess_R δ+r₃, |r₃|≤C‖δ‖³. Using E‖δ‖³≤(E‖δ‖²E‖δ‖⁴)^{1/2}=O(n^{−3/2}):
b(R)=g′m_n+½tr(Hess_R Σ_n)+O(n^{−3/2}) uniformly in R (since E δδ′=Σ_n+m_nm_n′ and ‖m_n‖²=O(n⁻²)).
Var(H|R)=g′Σ_ng+O(n^{−3/2}) (Cauchy–Schwarz as in the manuscript). Var_R b=O(n⁻²). Therefore
**Theorem 7′:** Var H = V_cat + E_R[g′Σ_ng] + 2Cov_R(H0, g′m_n) + Cov_R(H0, tr(Hess_R Σ_n)) + O(n^{−3/2}).
The manuscript's identity and remainder bound are **correct as stated** (my ★ reproduces it with Rem containing 2Cov_R(H0,ϱ), ϱ=E[r|R]=½tr(Hess_RΣ_n)+…). The problem is interpretive.

## 3.3 Why Remark 1 is wrong/misleading
(a) The "cross term" 2Cov_R(H0,g)′m_n and the omitted curvature term Cov_R(H0,tr(Hess_RΣ_n)) are the same order O(s_R/n); the theorem's remainder bound C(s_R/n+n^{−3/2}) is of the *same order as the cross term* so the theorem cannot assert the cross term is the non-negligible piece.
(b) The split depends on the parametrisation of the first stage (β vs π vs any smooth reparametrisation θ=φ(β): m_θ=Jm_β+½tr(φ″Σ), Hess changes). Only the sum — 2Cov_R(H0,b) — is invariant.
(c) "Centring at Eβ̂ removes the cross term" is false: it removes g′m_n but not the curvature term (the delta-method second-order bias).
**Exact numerical illustration (not a counterexample to Remark 1's literal text — see Revision 2 note)** (toy saturated model, 2 cells, π=(0.3,0.7), shrinkage fit π̂=(r+½)/(n+1) independent of the catalogue, 12-unit catalogue, Hájek weights 1/π̂; full enumeration over R and validation outcomes, `outputs/s3_…out.txt`):
| n | residual of (★) | T·n = 2n·Cov(H0,b) | cross-term·n in π-param | cross-term·n in logit-param |
|---|---|---|---|---|
| 50 | 3.5e-18 | −0.0032 | −0.0141 | +0.0001 |
| 100 | 0 | −0.0031 | −0.0142 | +0.0001 |
| 400 | 0 | −0.0030 | −0.0143 | +0.0000 |
So (i) ★ holds to machine precision; (ii) the genuine O(1/n) block T is nonzero (≈−0.003/n; ≈−0.12% of V at n=100, i.e. practically negligible here); (iii) the manuscript-style cross term is −0.0143/n in the π-parametrisation but ≈0 in the logit parametrisation: it is not an intrinsic quantity. (iv) E_R[g′Σ_ng] approximates E_R Var(H|R) with error O(n⁻²) here (n²·diff≈0.013).
**Repaired Remark 1:** "The O(1/n) correction to the variance is 2Cov_R(H0,b(R)), the covariance between the catalogue functional and the conditional bias of the weighted estimator. It is generally non-zero, relatively O(n^{−1/2}) to V_cat+V_coef (AM–GM), and cannot be attributed to the mean shift m_n alone; its two components are parametrisation dependent."
## 3.4 Other points
- Constants depend on N and weight ratios sup c/inf c (asymptotics in n at fixed catalogue); non-empty-catalogue conditioning not quantified (mass ~1e-8 in toy).
- Relative statement V_coef≥c/n requires g not tiny; if g≡0 (e.g. all weights proportional after normalisation) V_coef=0.
- Independence of validation data and R is a design assumption; if validation units are drawn from the same catalogue process the covariance Cov(δ,R) is not zero (Kim–Kim 2007 abstract-level: estimating the response probability on the same sample can *reduce* variance; Henmi–Eguchi 2004 abstract-level).
- Variance-estimator consistency is not in the theorem (open; standard once linearisation holds).
Status (Revision 2, after independent AI review): Theorem 7 **VERIFIED as written (its Rem already contains the curvature term)**; Theorem 7′ is a **refinement, not a repair**, CORRECT WITH CONDITIONS; Remark 1's literal assertions (cross term generically ≠0; vanishes if m_n=0 or Cov(H0,g)=0) are true, but the remark is **imprecise/misleading** (cross term not separable from the same-order remainder; the 'centred at Eβ̂ ⇒ enters as bias, not variance' sentence overlooks the curvature term). My first-draft wording 'Remark 1 is wrong/INCORRECT' was too strong and is withdrawn. Novelty: none claimed.

## 3.5 Revision 2 notes (independent AI review)
- The toy shrinkage estimator logit((r+½)/(n+1)) has bias O(n⁻²) (reviewer-checked), so in the logit parametrisation m_n≈0 and the vanishing cross term is exactly what Remark 1 predicts. The toy shows only that (i) ★ holds to machine precision, (ii) the π-parametrisation cross term (−0.0143/n) differs from the invariant block T (−0.0031/n) by the curvature term, (iii) the effect is ≈0.12% of V at n=100 (practically negligible there).
- Conditions for 7′: Hess_R and the third derivative bounded uniformly in R; validation data independent of R; g not degenerate for relative statements; constants depend on N and sup c/inf c; asymptotics in n at fixed catalogue.
