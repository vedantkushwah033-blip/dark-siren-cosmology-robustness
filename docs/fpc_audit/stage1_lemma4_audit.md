# Stage 1 — Independent audit of Lemma 4

Date 20 Dec 2026. Source: manuscript §4.1 and Appendix A (blinded PDF, 26 pp.). Labels: VERIFIED-BY-HAND (I re-derived every step), NUMERICAL (exact enumeration, `research/fpc_audit/s1_lemma4_exact_check.py`, output in `outputs/`), NOT MACHINE-CHECKED.

## Statement audited
(A1) iid (φ,R), ‖φ‖≤b; (A2) β\* solves E[(R−π_β)φ]=0, A=E[π\*(1−π\*)φφ′]⪰λI; (A3) fixed penalty precision P≻0. MAP β̂=argmax F_n, F_n=Σ loglik−½β′Pβ, δ=β̂−β\*, s̄_n=n⁻¹Σ(R−π\*)φ. Claim: (i) E‖δ‖^k≤Cn^{−k/2}, k=2,4; (ii) ‖Eδ‖≤C/n; (iii) ‖δ−A⁻¹s̄_n‖_{L2}≤C/n, hence Var β̂=A⁻¹BA⁻¹/n+O(n^{−3/2}).

## Step-by-step check (all VERIFIED-BY-HAND, no error found)
1. Gradient/Hessian: ∇F_n/n = s̄_n(β)−Pβ/n; −∇²F_n/n = H(β)+P/n, H=n⁻¹Σπ(1−π)φφ′. ✔
2. Hessian Lipschitz: d/dβ[π(1−π)]=π(1−π)(1−2π)φ and max|π(1−π)(1−2π)|=1/(6√3) (at π=(3−√3)/6). Hence ‖H(β)−H(β′)‖≤K‖β−β′‖, K=b³/(6√3). ✔ (the manuscript says K=K(b); explicit value above.)
3. A-priori bound: ℓ_n≤0 and F_n(β̂)≥F_n(0)=−n log2 ⇒ ½β̂′Pβ̂≤n log 2 ⇒ ‖β̂‖≤C√n always. ✔ (needs λ_min(P)>0.)
4. Good event G_n={‖s̄_n‖≤λρ/16}∩{‖W_n‖≤λ/4}, W_n=H(β\*)−A, ρ=min(1,λ/(4K)). Pr(G_n^c)≤Ce^{−cn} by entrywise Hoeffding + union bound (p fixed). ✔
5. On G_n and ‖β−β\*‖≤ρ: H(β)⪰A−‖W_n‖−Kρ ⪰ (λ−λ/4−λ/4)I=λ/2·I; adding P/n⪰0 keeps it. With ‖∇F_n(β\*)‖/n≤λρ/8 (needs n large so ‖Pβ\*‖/n≤λρ/16), F_n(β\*+ρu)−F_n(β\*)≤nρ(λρ/8−λρ/4)<0 ⇒ maximiser lies in the ball; unique by strict concavity; ‖δ‖≤(2/λ)(‖s̄_n‖+‖Pβ\*‖/n). ✔
6. (i): good event gives ‖δ‖^k≤C(‖s̄_n‖^k+n^{−k}); E‖s̄_n‖^k≤Cn^{−k/2} for bounded mean-zero iid (E s̄_n=0 by A2); bad event contributes ≤Cn^{k/2}e^{−cn}. ✔
7. Exact identity: s̄_n(β̂)−s̄_n(β\*)=−(∫₀¹H(β\*+tδ)dt)δ; MAP equation s̄_n(β̂)=Pβ̂/n. With ∫H=A+Δ, ‖Δ‖≤‖W_n‖+K‖δ‖/2: δ=A⁻¹s̄_n−A⁻¹Pβ\*/n−A⁻¹Pδ/n−A⁻¹Δδ. The identity and the Δ bound hold **globally** (K bound is global), not only on G_n — so (ii),(iii) do not need the good event. ✔
8. (ii) E‖Δδ‖≤‖W_n‖_{L2}‖δ‖_{L2}+(K/2)E‖δ‖²=O(1/n); ‖Eδ‖≤‖A⁻¹Pβ\*‖/n+O(1/n). ✔
9. (iii) ‖Δδ‖²_{L1}≤2(E‖W_n‖⁴E‖δ‖⁴)^{1/2}+(K²/2)E‖δ‖⁴=O(n⁻²) ⇒ ‖v‖_{L2}=O(1/n), v=δ−A⁻¹s̄_n. Var δ=Var u+2Sym Cov(u,v)+Var v with u=A⁻¹s̄_n, Var u=A⁻¹BA⁻¹/n (B=Var((R−π\*)φ)), |Cov(u,v)|≤‖u‖_{L2}‖v‖_{L2}=O(n^{−3/2}). ✔ (Cov(u,v)=E[uv′] since Eu=0.)
Constants depend on b, λ, P, β\*, **and the dimension p** (manuscript omits p).

## Numerical sanity (exact, no randomness)
Intercept-only MAP, π0=0.3, P=1 (`s1_lemma4_exact_check.py`): n·E[δ]→3.08 (theory: −A⁻¹Pβ\*/n=+4.03 plus Cox–Snell-type second-order term (2π−1)/(2π(1−π))=−0.95; sum 3.08 ✔). n·Var→1/A=4.762 (4.73 at n=1600). n²(Var−1/(An))→−45.6 (stable).

## Findings
- **Lemma 4: VERIFIED-BY-HAND; standard M-estimation result, not novel; not machine-checked.** It holds for the penalised MAP with iid units only.
- **F1 (non-sharp):** the true remainder in the variance is O(n⁻²) (numerically stable n²-scaling), better than the lemma's O(n^{−3/2}).
- **F2 (misreading in "Reading Lemma 4 (3)"):** the manuscript uses the lemma's remainder to "explain" the 6–20% variance deficit at n=100 in the confirmatory study. That deficit is the ratio (mean *estimated* HC0 variance)/(Monte-Carlo variance), i.e. finite-sample bias of the plug-in sandwich estimator (leverage-type, order p/n), not the accuracy of the population sandwich A⁻¹BA⁻¹/n as approximation to Var β̂. Lemma 4 does not address the estimator. Also the lemma bounds the penalised estimator while the study used the unpenalised MLE. The sentence should be removed or rewritten.
- **F3:** "relative error O(n^{−1/2}), about 10% at n=100" is an upper bound, not a prediction; the true relative remainder is O(1/n) with model-dependent constant.
- **F4:** For the unpenalised MLE a truncated analogue (δ1_{G_n}) holds; see Stage 2 (Lemma 4′).
- Not checked: Appendix A's Hoeffding tail for vector/matrix by entrywise union bound (standard, fine for fixed p).

## Revision 2 note
Independent AI review (not human) concurred that F2 ('Reading Lemma 4(3)' conflates variance of β̂ with plug-in bias) should be removed. Stage 1 itself was not separately reviewed by an independent agent beyond the Lemma-4-dependent steps used in 5(c′)/7′.
