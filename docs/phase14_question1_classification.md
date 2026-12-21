# Phase 14 — Question 1: which module-2 families permit clean feedback, and when is the cut posterior an ordinary posterior?

Status: research note, not a manuscript. Branch `research/isba-discovery-q1-20261221` (from `a929aa1d`). No simulation; only deterministic checks (`research/isba_discovery_q1/verify_classification.py`, sha256 prefix 7229aacc01f5dc59, output file alongside). Numerical agreement below is evidence for a stated identity, never a proof.
Reviewer status: **no qualified human has reviewed this.** One blind AI review (a separate Claude agent) is reported in §8.

## 1. Model

Shared parameter φ∈Φ, nuisance θ∈Θ, module-1 data y1 with likelihood p(y1|φ), module-2 data y2∈𝒴2 with likelihood K(y2;φ,θ) (a probability density wrt μ on 𝒴2, **not depending on y1**). Priors π0(φ) (possibly improper) and ν_φ(dθ) = π(θ|φ) (σ-finite, possibly improper). Feedback factor Z_y(φ)=∫K(y;φ,θ)ν_φ(dθ). Joint φ-marginal ∝ π0(φ)p(y1|φ)Z_{y2}(φ); cut φ-marginal ∝ π0(φ)p(y1|φ). (Known: Plummer 2015; Jacob et al. 2017; Pompe & Jacob 2021 §1.1.)

Definitions. *Clean feedback*: Z_y(φ)=h(φ)m(y) with 0<h,m<∞ for all φ,y in the model. *Bayes-representable*: ∃ data-independent π̃(φ)>0 with cut posterior = ordinary posterior of (φ,θ) under prior π̃(φ)ν_φ(dθ), for all (y1,y2).

## 2. Results (all lemma-level; none shown new)

**Prop. 0 (equivalence, trivial).** Clean feedback ⇒ Bayes-representable with π̃=π0/h (requires π0 p(y1|·)/h integrable). Conversely Bayes-representability for all y2 forces Z_{y2}(φ)∝_φ π0(φ)/π̃(φ) =: h(φ) on the support, i.e. clean feedback. So (1)⇔(2); the real content is which (K,ν) give clean feedback.
*Proof.* Joint under π̃: ∝π̃ p(y1|φ)Z_{y2}(φ). Equal to cut ∝π0 p(y1|φ) in φ for all y1,y2 iff Z_{y2}(φ)=π0(φ)/π̃(φ)·c(y2). ∎ (The θ-conditionals then agree automatically since both are ∝K ν_φ.)

**Thm A (scale/location classification).** Let G be a group (ℝ₊,× scale; or ℝ,+ location) acting on the effective parameter, K(y;φ,θ)=k(y;φ·θ) (scale) or k(y;φ+θ) (location); ν_φ=ν free of φ, σ-finite on G.
(i) *Sufficiency.* If ν(dθ)=θ^{κ−1}dθ (scale) or e^{κθ}dθ (location) and Z_y(1)<∞, then Z_y(φ)=φ^{−κ}Z_y(1) (resp. e^{−κφ}Z_y(0)). Hence clean feedback with h=φ^{−κ}, and Bayes-representability with π̃(φ)=π0(φ)φ^{κ}. κ=0 (Haar): cut=joint.
*Proof.* Substitute λ'=φθ: ∫k(y;φθ)θ^{κ−1}dθ=φ^{−κ}∫k(y;λ')λ'^{κ−1}dλ'. Location: shift. ∎
(ii) *Necessity under injectivity.* Suppose Z_y(φ)<∞ and clean feedback holds, and the mixture map M:ν↦(y↦∫k(y;λ)ν(dλ)) is injective on the signed measures of the form (g_φν−cν) (c>0) with finite total variation integrals (“measure-determining”). Then g_φν=c(φ)ν, c is a measurable character, so c(φ)=φ^{−κ} (resp. e^{−κφ}), and ν=Cθ^{κ−1}dθ (resp. Ce^{κθ}dθ).
*Proof.* Z_y(φ)=∫k(y;λ)(g_φν)(dλ)=h(φ)m(y); set φ=1 (identity) to get m(y)=Z_y(1)/h(1); so M(g_φν−(h(φ)/h(1))ν)=0, hence g_φν=c(φ)ν by injectivity. g_{φψ}=g_φg_ψ ⇒ c multiplicative; measurable multiplicative ⇒ power (Cauchy). Then θ^{−κ}ν is scale-invariant ⇒ θ^{−κ}ν=C dθ/θ by uniqueness of Haar measure ⇒ ν=Cθ^{κ−1}dθ. ∎ [sign corrected after review, §8]
*Scope (added after review):* the classification is only within priors ν free of φ. If ν may depend on φ, clean feedback is trivial (take ν_φ=(g_φ^{−1})_*ν0, giving Z=Z0(y)). *Measure-theoretic form (added after review):* ν σ-finite, k>0, Z_y(φ)<∞; injectivity is assumed for the finite measures k(y;·)ν rather than for a difference of infinite measures; Prop 0 converse needs p(y1|φ)>0 on a common φ-set.
(iii) Injectivity holds when k is a Laplace/Mellin/Fourier-type kernel with non-vanishing transform on the relevant strip: Poisson sampling (Laplace transform in λ for y≥0; for κ≤0 need y≥1 for finiteness of Z_y: finite iff y+κ>0), negative binomial with fixed size r (mean φλ; Mellin transform of NB pmf in the mean is a ratio of Gammas, no zeros on the strip), Gaussian location (Fourier transform non-vanishing). I checked identities numerically (S1–S3); the injectivity claims are argued, not fully proved for every σ-finite ν (a growth/uniqueness condition on the transform is needed and I did not state a minimal one).

**Counterexample (injectivity is needed).** y=φλW, ln W~U(−a,a), ν_ε(dλ)=λ^{−1}(1+ε cos(ω ln λ))dλ, 0<ε<1, ω=πn/a (n≥1). Then Z_y(φ)=1/y for every φ: clean feedback with h≡1, yet ν_ε is not scale-invariant. Proof: density of y given m is 1/(2ay) on |ln y−ln m|<a; ∫ over a window of length 2a in x=ln λ of cos(ωx) equals 2 sin(ωa)cos(ω x₀)/ω=0. ∎ (Numerically exact to 1e−15, S5; for generic ω feedback is present.) So necessity of relative invariance fails for non-measure-determining kernels (bounded-support noise); it is a statement about the kernel.

**Thm B (finite-support N / thinning case = Phase 13 T1).** Binomial thinning, c|N~Bin(N,π), N~p: q_c(π)=h(π)m_c for c∈{1,2} iff p(N)∝Γ(N+κ)/N! (κ>−1). It is the ρ→0 member of docs/02 Thm 2, and equals Thm A (scale) for the Poisson-mixture representation N~Poi(Λ), Λ~Λ^{κ−1}: the thinned count is Poi(πΛ), i.e. Poisson sampling with φ=π. (Relation proved in §3.)

**Thm C (multi-class).** Multinomial/independent-cells with common retention π: rates λ_j=rω_j (r total, ω∈simplex), counts Poisson(πrω_j). The mixture is relatively invariant under r↦ρ r with character ρ^{−κ} iff ν(dr,dω)=r^{κ−1}dr⊗σ(dω) for an **arbitrary** composition measure σ (disintegration over orbits). Size–composition dependence of the prior (not a product) destroys clean feedback (S4: spread 5.5% in q_c π^κ across π∈{.2,.5,.8} for w(N,ω)=1+0.9(ω1−1/3)N/(N+5); exact separability to 1e−14 for product form). With multinomial N-total and composition independent of N, Z_c(π)=D(c)q_C(π), so separable iff p=p_κ (Thm B) for every observed total C∈{1,2,…}. Cell-specific retention π_j: product of power priors.

**Thm D (correction after review).** Every power prior θ^{κ−1} on (0,∞) is improper (at ∞ if κ≥0, at 0 if κ≤0); the exact statement is Tonelli: ∫Z_y(φ)μ(dy)=ν_φ(Θ). Hence for finite ν_φ clean feedback on all of 𝒴2 forces h(φ)∝ν_φ(Θ) (a trivial reweighting; h const if ν_φ is a probability). For κ∈(−1,0) the y≥1 predictive sums (terms ~y^{κ−1}) and Z_0=∞ carries the infinite mass.
**Thm D (original statement, subsumed by the above).** If ν_φ is a probability measure and K is a probability density in y2, then ∫Z_y(φ)μ(dy)=1 for all φ. Clean feedback ⇒ h(φ)∫m=1 ⇒ h const ⇒ cut=joint on all data (no nontrivial Bayes-representability). With propriety of the y2-predictive only (κ≥0 improper prior ⇒ predictive improper, ∫m=∞) nontrivial h(φ) is possible; for κ<0 clean feedback holds only on a data set excluding degenerate y (c=0 / y=0 for Poisson since Z_0=∞ unless κ>0).
Proof as in Phase 13 T2. ∎

**Boundary summary.** Poisson sampling: Z_y finite iff y+κ>0. κ=0 and y=0: Z_0=∫dλ/λ·e^{−φλ}=∞. Thinning: κ>−1, c≥1 (c=0 breaks separability, q_0=P(1−π)). Representing prior π0φ^κ must keep π0φ^κp(y1|φ) integrable (e.g. Beta(α,β) retention prior needs α+κ>0).

## 3. Poisson-sampling ⇔ thinning (new derivation, elementary)
N~Poi(Λ), Λ~Λ^{κ−1}dΛ ⇒ p(N)=Γ(N+κ)/N! (improper-mixture marginal); thin count c~Poi(πΛ); Z_c(π)=π^c/c!·Γ(c+κ)π^{−c−κ}=Γ(c+κ)/c!·π^{−κ}, matching Thm B. So Thm B is the Poisson-sampling case of Thm A (i), with uniqueness within the N-prior class supplied by Phase 13.

## 4. Closest prior art and what is NOT new
- Relatively invariant priors/Haar: Hartigan (1964, Ann. Math. Stat.) — recalled, not accessed. Marginalization paradoxes: Dawid–Stone–Zidek (1973, JRSSB 35:189–233) — not accessed; Wallstrom arXiv:0708.1350 (full text via extract) confirms Haar/amenability setting and the "marginal posterior depends only on z" structure, which is the same factorisation Z=h·m expressed for improper priors. McCullagh–Han (AoS 2011, extract of full text): improper-mixture Bayes theorem; no h(φ)m(y) factorisation theorem seen.
- Cut literature: Plummer 2015, Jacob et al. 2017, Pompe & Jacob 2021 (partial); Liu–Bayarri–Berger 2009, Link 2013, Raftery 1988: **not obtained in full** (see §7). Villa–Walker Comment (Ecology 95(9):2674–2677) read via OCR extract: priors π(N)∝1/N^c and Kahn (1987) propriety a+c>1; no cut/feedback statement seen.
- Thm A (i) is the standard invariance computation; (ii) is a routine uniqueness argument for Haar measures once injectivity is assumed. I did not find the cut-posterior phrasing of this in the sources I could access, but absence from partial extracts is **not** evidence of novelty.

## 5. Check of known terminology
Clean feedback = Z factorisation = "the cut posterior is a formal Bayes posterior under a prior modified by h": the improper-prior analogue of marginalization-paradox structure (DSZ), relative invariance (Hartigan), and “ancillary/ cut” conditions in Bayesian modular literature. The thinning result is a special case of scale-family relative invariance.

## 6. Deterministic checks (S1–S6)
S1 Poisson power prior: max rel err 6.7e−16. S2 NB (r=3, κ=0.7): spread 2e−14; Gamma(2,1) prior: ratio Z_4/Z_1 varies 0.048→0.707 over φ∈{.3,1,3} (non-separable). S3 Gaussian location: 2e−16. S4 multinomial: product composition separable to 1e−14 (q_C π^κ constant at 0.7148, 0.6195 for C=2,3); coupled prior spread 5.5%. S5 uniform-log counterexample: Z=1/y to 1e−15 for n=1,2,3; generic ω: Z·y∈{0.61,1.31,1.31}. S6 finiteness boundary. These verify stated identities at finitely many points; they prove nothing about injectivity.

## 7. Source access (honest)
| Source | Access |
|---|---|
| Link (2013) Ecology 94 | not accessed (only cited in Comment) |
| Villa & Walker Comment, Ecology 95(9) | full Comment via OCR extract; Reply opening only |
| Link (2014) Reply, doi 10.1890/14-0857.1 | metadata only |
| Raftery (1988) Biometrika | not accessed (search found no full text) |
| Liu–Bayarri–Berger (2009) | not accessed: Project Euclid/scispace refused; Fei Liu 2007 thesis extract chars 0–100000 of 197926 only (modularisation section not seen) |
| Hartigan (1964); DSZ (1973) | not accessed; secondary: Wallstrom (full extract), McCullagh–Han (full extract) |
| Pompe & Jacob; Plummer; Jacob et al. | as in earlier phases (partial/page-level) |

## 8. Review record (AI only — NOT independent human verification)
One separate Claude agent (blind: given only §1–3) reviewed the statements. Findings and my handling: (1) sign error in A(ii) last line — fixed above; (2) signed-measure ∞−∞ and φ-free scope — fixed/added; (3) Prop 0 common-support — added; (4) Thm D impropriety wording — corrected; (5) injectivity justifications in A(iii) wrong tools: Poisson is a moment problem needing Z_y(φ)<∞ on an open φ-interval (exponential moments ⇒ determinate), NB is a Hausdorff moment problem in (1−p), Gaussian uses two-sided Laplace uniqueness — **replace the (iii) rationales with these; still unproved in detail**; (6) Thm B holds for N≥1 only (p(0) unconstrained), provable by ODE on G(s)=Σp(N)s^N; (7) Thm C "only if" and the cell-specific claim require injectivity on (r,ω); S4 coupling is numerical evidence for one weight, not a theorem. The counterexample was confirmed correct. Reviewer judgement: every statement is standard (Haar/relative invariance, Cauchy equation, Tonelli, Gamma–Poisson thinning); only the explicit injectivity counterexample and the thinning ODE characterisation are even mildly non-textbook, and both are elementary. A qualified human review has **not** occurred.

## 9. Verdict
**NO-GO for an ISBA manuscript.** Reasons: (1) the surviving statements are elementary (invariance computation, Haar uniqueness, Cauchy functional equation); (2) prior art on the key sources was not obtained, so no novelty claim is possible; (3) injectivity (a hypothesis on K) is unproved in general and a counterexample shows it is needed; (4) no independent human review. What could change this: full texts of Link/Raftery/LBB/DSZ/Hartigan showing no overlap *and* a genuinely new result, e.g. a minimal necessary-and-sufficient condition on k replacing injectivity.
