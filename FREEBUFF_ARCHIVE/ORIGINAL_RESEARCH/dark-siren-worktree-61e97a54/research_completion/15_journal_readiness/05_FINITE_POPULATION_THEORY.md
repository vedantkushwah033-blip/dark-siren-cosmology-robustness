# 05 — Finite-population theory (design-by-design, not mixed)
Notation: frame F, |F|=M; sample s, |s|=n, f=n/M; parent P, |P|=N; features φ_i; indicator R_i; working π_β=expit(φᵀβ).

## 1. Designs kept separate
| Design | Random | Fixed | Variance of sample mean | Variance of β̂ (first order) |
|---|---|---|---|---|
| (D1) fixed frame, SRSWOR | s | F | (1−f)S²/n | (1−f)A_F⁻¹S_u²A_F⁻¹/n |
| (D2) regenerated i.i.d. frame, then SRSWOR | F, s | model | σ²/n | A⁻¹BA⁻¹/n |
| (D3) finite parent, SRSWOR→SRSWOR (Design I) | F, s | P | (1−n/N)S_P²/n | (1−n/N)A_P⁻¹S_{u,P}²A_P⁻¹/n (not proved for β̂) |
| (D4) i.i.d. with replacement | s | F or model | S²_{pop}/n (with-replacement variance) | A⁻¹BA⁻¹/n |
| (D5) unequal-probability validation design | s | F | Horvitz–Thompson/Hájek form with second-order inclusion probabilities | weighted score equations; **not derived here** (UNSUPPORTED) |

## 2. Finite-frame logistic objects
Score: U_F(β)=M⁻¹Σ_{i∈F}(R_i−π_β(z_i))φ_i. Hessian: H_F(β)=M⁻¹Σπ_i(1−π_i)φ_iφ_iᵀ (=A_F at β_F). Sample score ū_s(β)=n⁻¹Σ_{i∈s}(R_i−π_β)φ_i. At β_F, U_F=0 so ū_s has design mean zero and design covariance (1−f)S_u²/n by Theorem 1 applied to the vectors u_i=(R_i−π_{β_F}(z_i))φ_i, where S_u²=(M−1)⁻¹Σu_iu_iᵀ. Linearisation: β̂−β_F≈A_F⁻¹ū_s. Hence Var_d(β̂)≈A_F⁻¹[(1−f)S_u²/n]A_F⁻¹, and the correction acts on the **stochastic-score covariance only**; the Hessian is a deterministic frame quantity to this order.

## 3. When the FPC enters / does not
It enters whenever the randomness is *only* the without-replacement sample (D1) or the sample within a parent (D3, with N). It cancels exactly in the total variance (D2): (1−f)σ²/n + σ²/M = σ²/n. It does not enter for with-replacement or i.i.d. designs. As f→0 it is immaterial; as f→1 (D1) the variance → 0 but (D2) variance stays σ²/n.

## 4. Asymptotic regimes
* Fixed M, n→M: D1 variance→0 trivially. * M→∞, f→0: all designs agree to first order. * M→∞, f→f0∈(0,1): D1 and D2 differ by the factor (1−f0): this is the regime where the choice matters, and the one tested in Experiment A. * Non-asymptotic: only means have exact results; β̂ results are first-order with remainders O_p(1/n) (D1) and O(n^{-3/2}) in variance (Lemma 4, D2, penalised).

## 5. What is not established
Rigorous variance-level convergence in D1; higher-order terms under high f or strong curvature; D3 for coefficients; D5 entirely. See the gap register.
