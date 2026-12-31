# 04 — Complete mathematical audit
Status key: PROVED (standard) · PROVED-UNREFEREED (my derivation, written out, unchecked by others) · NUMERICALLY VALIDATED · CONJECTURED · UNSUPPORTED · CONTRADICTED. Nothing here is "verified by independent review".

| # | Statement | Assumptions needed | Status | Remarks |
|---|---|---|---|---|
| M1 | SRSWOR: Var(ȳ_n\|F)=(1−n/M)S²/n, S² with divisor M−1 | SRSWOR | PROVED (standard) + enumerated | divisor matters: with divisor M the formula changes by (M−1)/M |
| M2 | Nested prefixes: Cov(ȳ_n1,ȳ_n2\|F)=Var(ȳ_n2\|F) | nested prefixes of one permutation | PROVED + enumerated | gives fixed-frame Corr²=(1−n2/M)n1/((1−n1/M)n2) |
| M3 | Regenerated i.i.d. frame: Var=σ²/n; (1−n/M)σ²/n+σ²/M=σ²/n | i.i.d. values, independent sample | PROVED + enumerated | |
| M4 | Two-phase: Var(ȳ_s\|P)=(1−n/N)S_P²/n; frame target uses 1−n/M | SRSWOR at both phases | PROVED + enumerated (N=6,7) | using M for a parent target misstates by (1−n/N)/(1−n/M) |
| M5 | Closed-form coverages 2Φ(1.96√(1−f))−1 and 2Φ(1.96/√(1−f))−1 | Gaussian estimator, correct centring | PROVED (arithmetic) | recomputed |
| M6 | B−A=E[(π0−π)(1−2π)φφᵀ] | any working π, true π0 | PROVED (algebra) | indefinite; zero iff correct specification a.e. |
| M7 | Lemma 4: E‖δ‖^k=O(n^{-k/2}), ‖Eδ‖=O(1/n), Var β̂=A⁻¹BA⁻¹/n+O(n^{-3/2}) (penalised MAP) | i.i.d. units, ‖φ‖≤b, A⪰λI, fixed P≻0 | PROVED-UNREFEREED | constants not computed; unpenalised MLE only in-probability |
| M8 | Prop 5(a): Var(ℓ\|F)=A_F⁻¹[(1−n/M)S_u²/n]A_F⁻¹ | SRSWOR, ℓ=A_F⁻¹ū_s | PROVED | sign ℓ=+A_F⁻¹ū corrected from earlier draft |
| M9 | Prop 5(b): β̂−β_F−ℓ=O_p(1/n) | bounded features, A_F⪰λI | PROVED-UNREFEREED (sketch-level in the short paper) | uses without-replacement Hoeffding |
| M10 | Prop 5(c): variance-level convergence | — | CONJECTURED | blocked by absence of uniform integrability under separation for MLE; penalised version plausible but not proved |
| M11 | FPC on the sandwich, not on the inverse Hessian | information identity fails under misspecification | PROVED at first order via M6, M8 | |
| M12 | Theorem 7: Var H=V_cat+E_R[gᵀΣg]+2Cov_R(H0,g)ᵀm_n+Rem, \|Rem\|≤C(s_R/n+n^{-3/2}) | independence of validation data and R; A1–A3 | PROVED-UNREFEREED, UNSIMULATED | cross term O(s_R/n), **not zero** |
| M13 | "cross term vanishes" (earlier Appendix D) | — | CONTRADICTED | independence removes the centred covariance but not the mean-shift term |
| M14 | "tr(ΣVar_R g) is second order" | — | CONTRADICTED | same order in n as ḡᵀΣḡ |
| M15 | Gaussian heuristic 0.899–0.911 for n=100 deficit | — | CONTRADICTED / not reproducible | recomputed 0.920–0.925 |
| M16 | Design I coefficient rule 1−n/N | two-phase SRSWOR, estimating equation | CONJECTURED (first-order) | proved only for means |
| M17 | Penalised estimator within the FPC rule | — | UNSUPPORTED | Experiment A used the unpenalised MLE |

## Compatibility check of the proposed expression (Part IV-B)
The target expression Var_d(β̂)≈Â⁻¹[(1−n/N)Ŝ_u/n]Â⁻ᵀ is valid to first order **iff** (i) Â is the frame-average information at β_F (not a model-based expectation under a wrong model), (ii) Ŝ_u is the *finite-population covariance of the score contributions u_i(β_F)* (divisor M−1 on the frame; its sample analogue is the empirical covariance of û_i=(R_i−π̂_i)φ_i, which has mean zero at the MLE so centred and uncentred versions agree up to n/(n−1)), and (iii) N there means the frame size M (frame target) — for a parent target N should be the parent size. Using Ŝ_u:=Â (information identity) is valid only under correct specification. Multiplying a covariance matrix by (1−n/M) is not a general fix.
