# Stage 2 — Proposition 5(c), MLE existence and separation

Labels: VERIFIED-BY-HAND; NUMERICAL-EXACT (`s2_mle_existence_check.py`); REPO-EVIDENCE (paper2 exact counting work).

## 2.1 5(c) as stated is ill-posed (counterexample)
Fixed frame F with M units, labels R_i fixed, N₀ zeros and N₁ ones. For intercept-only logistic (φ≡1) the unpenalised MLE on a sample of size n does not exist iff all sampled labels coincide:
P_d(no MLE | F) = [C(N₀,n)+C(N₁,n)]/C(M,n) > 0 whenever N₀≥n or N₁≥n.
On that event β̂=±∞, so E‖β̂−β_F‖² = ∞ under any convention that keeps β̂ as an extended-real estimator, and Var(β̂|F) is undefined/infinite. Hence "Var(β̂|F)→Var(ℓ|F)" cannot hold for the unpenalised MLE, for **any** finite frame with ≥n units of one label. With covariates the failure set also contains all (quasi-)completely separated samples.
Exact values (M=1500, intercept-only): 24 events: n=100 → 0.188, n=300 → 4.5e-3, n=600 → 4.2e-6; 93 events: n=100 → 1.3e-3; 750 events: ≤4.6e-32. For the confirmatory study (π≈0.5, n≥100) failure is negligible, consistent with "0 failures"; for rare events it is not.
**Repo evidence:** `research/paper2/experiments/exact_srswor_1d_separation_2026-12-06/` (branch paper2, tip e2c152c8) derives an exact SRSWOR count for one covariate with distinct z: [C(N,n)+C(P,n)+C₊₋+C₋₊]/C(M,n). I independently tested the counting formula against an Albert–Anderson linear-programming existence test on 134 small frame/sample-size cases: **0 mismatches**. (Caveat: one covariate, distinct z, no multivariate result; the manuscript does not cite this work.)

## 2.2 Corrected statement (Proposition 5(c′)) and proof — DERIVED BY ME, hand-checked, not machine-checked
Setting as Prop 5: frame with ‖φ_i‖≤b, A_F⪰λI, β_F the census MLE. Define G=G_n={‖ḡ‖≤λρ/16}∩{‖W‖≤λ/4} (ρ=min(1,λ/(4K))) and the truncated estimator β̃=β̂ on G, β̃=β_F off G. Then uniformly over such frames and for n≥n₀:
(1) Pr(G^c)≤Ce^{−cn}; on G the MLE exists, is unique, and ‖β̂−β_F−ℓ‖≤C(‖W‖+‖ḡ‖)‖ḡ‖.
(2) ‖β̃−β_F−ℓ‖_{L2(F)}≤C/n and Eℓ=0, hence ‖Eβ̃−β_F‖≤C/n, and **Var(β̃|F)=A_F⁻¹[(1−n/M)S_u²/n]A_F⁻¹+O(n^{−3/2})**.
Proof. Tail bounds and moments for SRSWOR means of bounded vectors with frame mean zero follow from Hoeffding (1963, Thm 4): E f(sum without replacement)≤E f(sum with replacement) for convex f, so E‖ḡ‖^k, E‖W‖^k obey the iid bounds Cn^{−k/2} and the mgf bound gives the exponential tail. On G the Lemma-4 argument with P=0 gives existence/uniqueness and the exact identity A_Fδ=ḡ−Δδ, ‖Δ‖≤‖W‖+K‖δ‖/2, ‖δ‖≤(2/λ)‖ḡ‖. Then ‖(δ−ℓ)1_G‖_{L2}≤C‖(‖W‖+‖ḡ‖)‖ḡ‖‖_{L2}≤C‖‖W‖+‖ḡ‖‖_{L4}‖ḡ‖_{L4}=C·n^{−1/2}·n^{−1/2}=O(n⁻¹) (L4 moments are O(n^{−1/2}) by the convex-order bound), and ‖ℓ1_{G^c}‖_{L2}≤C Pr(G^c)^{1/2} (ℓ is bounded since ‖ℓ‖≤‖A_F⁻¹‖b). So β̃−β_F=ℓ+v, ‖v‖_{L2}=O(1/n), ‖ℓ‖_{L2}=O(n^{−1/2}); Var(β̃)=Var ℓ+O(n^{−3/2}) and Var ℓ is exact by Thm 1. □
Interpretation: variance-level equality holds for the *truncated* estimator (or for the penalised MAP with Lemma 4 adapted to SRSWOR); it is statement about a convention for failure, not about Var(β̂). Alternatives: penalise (Firth/Gaussian), condition on existence (changes the estimand slightly; cost exp. small), or report the failure probability explicitly.
Status (revised after independent AI review, see `independent_AI_review_5c_7prime.md`): Prop 5(a) VERIFIED, 5(b) VERIFIED-BY-HAND under uniform-in-frame constants, 5(c) as literally stated for the unpenalised MLE is **UNPROVED in the manuscript (honestly flagged) and cannot be true as written** because Var(β̂|F) is undefined; **5(c′) is CORRECT WITH CONDITIONS** (AI-reviewed, not human-reviewed). *Correction of my first draft:* I wrote '5(c) INCORRECT as stated'; the manuscript never claims 5(c), it says it is not proved. The accurate statement is 'unproved, and unprovable for β̂ itself'.

## 2.3 Other points
- λ and b must be uniform over frames: for a real frame these are assumptions checkable from the frame (A_F⪰λI is checkable once the census MLE exists).
- "Hoeffding for without-replacement with entrywise max-norm" (the 3 Dec memo caveat) is handled by entrywise bounds + union bound for fixed p; no spectral claim beyond Frobenius norm.

## 2.4 Conditions added by the independent AI review (Revision 2)
1. 5(c′) is a statement about β̃ with an arbitrary bounded fill-in value on G^c (β_F is one choice); the constants depend on b, λ, p and n≥n₀.
2. The O(n^{−3/2}) remainder is **absolute**, uniform in f=n/M, but Var(ℓ|F)=(1−f)·O(1/n): the statement is vacuous as f→1. The reviewer's sketch (complement-sample identity ḡ_s=−((M−n)/n)ḡ_{s^c}, Hoeffding on the sample of size M−n) suggests the refined bound Var(β̃|F)=Var(ℓ|F)+O(((1−f)/n)^{3/2}) uniformly in f∈(0,1]. **Sketch only, not checked by me or by a human.** Relative statements additionally need S_u²⪰cI.
3. 'Relative error' claims for the fixed frame must carry the (1−f) factor.
