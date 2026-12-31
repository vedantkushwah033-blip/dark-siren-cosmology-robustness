# 06 — Estimated-weight variance analysis (Hájek estimator)
Chain: validation sample → β̂ → π̂_i=π_β̂(x̃_i) → weights 1/π̂_i → Ĥ=Σ R_ic_ih_i/Σ R_ic_i, c_i=w_i/π̂_i → downstream variance.

## 1. Cases
1. **π known (oracle).** Ĥ₀=H(β*,R). Variance V_cat=Var_R(H0) from the catalogue/inclusion process (Hájek linearisation; with a finite parent the usual FPC for the catalogue draw applies — not modelled here).
2. **π estimated, validation independent of R (Theorem 7).** Var Ĥ=V_cat + E_R[gᵀΣ_ng] + 2Cov_R(H0,g)ᵀm_n + Rem, g=∇_βH(β*,R), Σ_n=Var β̂, m_n=Eβ̂−β*=O(1/n). Terms: sampling/inclusion-process variance (V_cat); validation-sample/estimated-weight variance (E_R[gᵀΣg]); cross term (O(s_R/n), non-zero); numerator–denominator covariance is already inside H0's linearisation and inside g (g involves (h_i−H)).
3. **Validation sampled without replacement.** Σ_n=Var(β̂\|F)≈(1−f)A_F⁻¹S_u²A_F⁻¹/n (target E1) or A⁻¹BA⁻¹/n (target E2). Substituting the FPC-reduced Σ_n for E1 is *first-order, unproved* (Prop 5(c)).
4. **Same data used to fit π and form Ĥ (the usual nonresponse-weighting design).** Not covered by Theorem 7 (independence fails). In that setting the literature shows the plug-in with *estimated* propensities can have smaller variance than the oracle (Robins–Rotnitzky–Zhao 1994 and related work, cited from memory; not re-verified here). **This is a sharp contrast:** with independent validation data the estimated-weight term is *added* (gᵀΣg≥0), so the estimated-weight estimator is less efficient than the oracle by that term.

## 2. Which terms does the manuscript estimate/omit?
Estimates/theory: V_cat, E_R[gᵀΣg], cross term (order only). Omits: event-level (GW) variance; covariance between validation data and R; finite-parent FPC for the catalogue; weight-trimming/stability; model-assisted calibration (which changes the estimator and therefore g); sampling variability of the *estimated* g and V_cat (variance estimator for Ĥ — **not constructed**; a plug-in estimator ĝᵀΣ̂ĝ is the natural candidate and is untested).

## 3. Usual variance estimator validity
The standard linearised variance of a weighted mean with the weights treated as known omits the term E_R[gᵀΣ_ng] (and the cross term). Its relative importance depends on the ratio of that term to V_cat, which depends on the catalogue size, the steepness of the inclusion curve and the validation-sample size. **This ratio has not been computed or simulated**, so the paper cannot say when the omission is negligible. Settling it is the purpose of the weight-level experiment (Experiments B/F in file 12).

## 4. Calibration/model-assisted
Calibrating weights to known auxiliary totals (cf. Hasler 2023, arXiv:2202.03897) changes the first-order linearisation (calibrated estimator is asymptotically equivalent to a regression estimator) and can remove the E_R[gᵀΣg] contribution along calibrated directions. Not derived here: UNSUPPORTED for this paper.
