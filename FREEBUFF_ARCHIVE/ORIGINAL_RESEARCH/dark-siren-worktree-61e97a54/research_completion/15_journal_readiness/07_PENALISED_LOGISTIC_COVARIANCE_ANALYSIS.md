# 07 — Penalised logistic covariance analysis
Estimator in the project's theory (Lemma 4): β̂=argmax{Σ[R log π+(1−R)log(1−π)] − ½βᵀPβ}, fixed prior precision P≻0 (Gaussian prior ⇒ MAP = ridge). Estimating equation: Σ_{i∈s}(R_i−π_i)φ_i − Pβ = 0, i.e. ū_s(β) − Pβ/n = 0.

**What the penalty changes.**
* *Hessian/derivative:* adds P/n: A→A+P/n. (Contributes at relative order 1/n.)
* *Stochastic score covariance:* no change (the prior is a fixed non-random term) — **the penalty does not enter B**.
* *Bias:* −A⁻¹Pβ*/n at O(1/n) (the deterministic shift).
* *Variance:* (A+P/n)⁻¹B(A+P/n)⁻¹/n = A⁻¹BA⁻¹/n + O(n⁻²); the Lemma 4 remainder O(n^{-3/2}) is dominated by estimation of A and cubic Taylor terms, not by P.
* *Linearisation:* δ ≈ A⁻¹s̄_n − A⁻¹Pβ*/n at first order (exact identity in the paper).
* *Fixed frame (D1):* the same with β_F; FPC multiplies S_u² only; P still appears only through the Hessian and the bias.

**Does the sandwich remain valid?** To first order yes, with Â=Σπ̂(1−π̂)φφᵀ/n + P/n and B̂ the empirical score covariance of û_i=(R_i−π̂_i)φ_i − Pβ̂/n (centre!). The penalised score contributions do **not** have mean zero individually; B̂ should use centred contributions. This detail is untested.

**Separation / rare events / weak identification.** Penalisation guarantees existence and uniqueness (strict concavity, coercive). Under separation or near-separation the effective curvature is dominated by P: the bound ‖β̂‖≤C√n holds but the first-order expansion is poor (A⪰λI fails in practice because λ is tiny). Rare events: π small ⇒ A small along some directions ⇒ δ large; the remainder constants blow up like 1/λ. No simulation exists for these regimes (UNSUPPORTED).

**Bayesian vs design-based.** The posterior covariance (A+P/n)⁻¹/n equals the sandwich only under the information identity (B=A, correct model) and a weak prior; otherwise comparing a Bayesian posterior variance with a repeated-sampling variance is comparing different objects. In the manuscript no posterior variance is used; the comparison risk would arise if a Laplace/HMC posterior were reported next to design-based intervals. Conditions for agreement (Bernstein–von Mises under correct specification) are standard but are not proved here.
