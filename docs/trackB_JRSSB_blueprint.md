# Track B (target: JRSSB, Statistical Methodology) — Dependence-robust modular Bayesian inference under marginal equivalence: research blueprint

Branch `research/jrssb-trackB-dependence-robust-20261221` (from `fdebdeff`; independent of Track A, which is on its own branch). Blueprint only: no theorem established, no manuscript begun. ISBA phases 1–19 untouched. No human review. Literature coverage is **targeted, not a systematic JRSSB 2015–2026 review** (no journal-index access).

## 1. Prior-art matrix (levels stated)
| Work | Level | Bearing on Track B |
|---|---|---|
| Liu & Goudie, JRSSB 87(4):1171 (2025), DAG-general cut | 0–100k and 100k–end of 464k chars | modules, cut as KL-closest cut-compatible joint (Thm 2); no analysis of prior dependence between modules; no cut=joint characterisation seen |
| Frazier & Nott arXiv:2202.09968 | abstract | “diagnostics for sensitivity to module coupling” — **closest to a dependence-sensitivity idea; content unread** |
| Frazier & Nott arXiv:2301.10911 | 0–100k of 184,702 | local-misspecification risk; nothing on prior coupling |
| Kock, Frazier, Smith, Nott arXiv:2603.11457v3 (2026) | abstract | copula = marginal modules + dependence module; per-module influence parameters; dependence is *the model*, not a prior-coupling robustness class |
| Bartl, Kupper, Lux, Papapantoleon, Eckstein arXiv:1709.00641 | abstract | OT duality and sharpness for Fréchet classes with uncertain marginals/dependence |
| “Quantifying distributional model risk in marginal problems via OT” arXiv:2307.00779 | **title only** | marginal-problem model risk via OT |
| “Bayesian Inference with Specified Prior Marginals” (found via search; bohrium listing blocked by a firewall page) | **title only; authors, venue, content unknown** | **potentially directly pre-empts Track B**; must be identified and read before anything else |
| Dellaporta, O'Hara, Damoulas arXiv:2409.03492, DRO with Bayesian ambiguity sets | full page | posterior-shaped KL ambiguity sets, closed-form duals in 3 conjugate cases; no OT/dependence content |
| Lavine (1991) JASA “Sensitivity in Bayesian statistics: the prior and the likelihood”; Berger (1990) and Berger–Ríos Insua–Ruggeri (2000) robust Bayes; Moreno (2000) | **recalled, not read** | classes of priors, linear-fractional programming for sharp posterior-expectation bounds — likely already contains the generic sharp-bound machinery |
| Rüschendorf; Villani; Strassen (1965); Kellerer (1984); Tchen (1980) | recalled only | marginal problems, duality, extremal (co/countermonotone) couplings for supermodular costs |
| Wu & Martin 2020; Carmona & Nicholls; Nicholls et al. 2022 | read (see Track A) | no dependence-robustness |
| This project, Phases 13–19 | own | Prop N (neutralising conditional priors; Mecke/Kella–Löpker), matched-marginal construction, E1 numerics |

## 2. What is already implied
- For fixed likelihood and a class of priors defined by *linear* constraints (including fixed marginals), sharp bounds on posterior expectations of a function h are a linear-fractional program (Charnes–Cooper → LP). This is standard robust-Bayes methodology (Lavine/Berger, recalled), and is exactly what I implemented in `research/trackB_jrssb/fixed_marginal_posterior_bounds_LP.py`. So **“computable sharp posterior-mean bounds over Fréchet classes of priors” is very probably not new.**
- Extremal couplings for expectations of supermodular costs are co/countermonotone (Lorentz–Tchen; recalled).

## 3. Observations from this phase (deterministic; numbers are facts about one discretised example, not theorems)
Example: π on a 40-point Beta(2,2) grid, N~Poisson(40) on 0..90, r|π~Bin(10,π), c|N,π~Bin(N,π). Posterior mean of π, minimised/maximised over **all couplings of (π,N) with the two marginals fixed**:
| (r,c) | LP min | LP max | independent | comonotone | countermonotone | cut |
|---|---|---|---|---|---|---|
| (5,8) | 0.2376 | 0.3784 | 0.3060 | 0.2949 | 0.2639 | 0.5000 |
| (5,20) | 0.4227 | 0.5912 | 0.5088 | 0.4990 | 0.5112 | 0.5000 |
| (7,15) | 0.3898 | 0.6053 | 0.4945 | 0.4439 | 0.4600 | 0.6429 |
Rows with c=40 failed the numerical sanity check (likelihood entries span >10³⁰; HiGHS returned values outside [0,1]) and are **excluded**. Facts: (i) dependence alone moves the posterior mean by ≈0.14–0.2 here — large; (ii) **the extremes are not attained by the comonotone/countermonotone couplings** (e.g. (5,8): LP min 0.2376 < countermonotone 0.2639), because the posterior mean is a ratio of linear functionals, so Fréchet–Hoeffding extremality does not transfer; (iii) the cut value can lie outside the whole dependence band ((5,8): 0.5 vs [0.24,0.38]; (7,15): 0.643 vs [0.39,0.61]) — the cut posterior is not simply “one point of the dependence class”: it ignores c, which no coupling reproduces here. Whether this last statement can be made a theorem (cut inside the band iff a neutralising coupling exists in the Fréchet class) is a precise open question (§4 B2).

## 4. Precise research questions
**B1 (sharp bounds with structure).** Given priors with fixed marginals μ_φ, μ_θ and fixed module likelihoods, characterise the extremal couplings for posterior functionals of φ (ratio objectives). Is there a structure theorem (e.g. extremal couplings are supported on monotone/“c-cyclically” structured sets after a likelihood-dependent transformation) beyond LP? Likely partially known in LFP theory; unknown to me.
**B2 (neutralisability — most promising).** For which pairs (μ_φ, μ_θ) does the Fréchet class contain a coupling γ with φ-free feedback, ∫k(y;φ,θ)γ(dθ|φ)=m(y) for all y, i.e. cut=joint? Prop N answers the case where the *predictive* m is specified and the conditional prior is free (mixed Poisson ⇔ for all π). With *θ-marginal* specified this becomes a Strassen/Kellerer-type duality problem with infinitely many conditional constraints. A clean duality theorem (feasible iff a family of linear inequalities holds) would be a genuine marginal-problem result with an inferential meaning (“when can prior dependence be arranged to make the module irrelevant?”).
**B3 (price of cutting over dependence).** Sup and inf of I(φ;Y2|Y1) over the Fréchet class: inf=0 iff neutralisable (B2); sup is a convex maximisation (extreme points of the coupling polytope), probably NP-hard in general. Bounds, relaxations (entropic OT) and finite-sample behaviour are open.
**B4 (decision-theoretic regret across the class).** Worst-case regret of cut/joint/tempered decisions over the Fréchet class (linear in γ for fixed decision and linear loss; convex otherwise). Connects to Track A *only through shared objects*; keep separate.

## 5. Candidate original results and novelty rating
| Candidate | Prior-art risk | Feasibility | My originality rating |
|---|---|---|---|
| B-T1: LFP/OT sharp bounds for posterior functionals over Fréchet priors | **High** (Lavine/Berger; unread “Bayesian Inference with Specified Prior Marginals”) | High (done in LP form) | Low |
| B-T2: neutralisability duality theorem (B2) | Medium–unknown (Strassen/Kellerer-type duality is standard; the cut interpretation is not known to me) | Medium–hard | Medium **if** a clean statement exists |
| B-T3: structure of extremal couplings for ratio objectives | Medium | Medium | Low–medium |
| B-T4: entropic-OT (Sinkhorn) interpolation between neutral and joint couplings with oracle posterior f·ã_t·Z^t (data-independent prior tilt plus tempering; derivation unverified) | Low–unknown | High (deterministic computation) | Low–medium; mainly illustrative |
| B-M1: method: dependence-sensitivity bands as a diagnostic (LP/entropic) | Medium (Frazier–Nott diagnostics unread) | High | Low–medium |
JRSSB-level significance would require B-T2 (or an analogous structure theorem) with real inferential consequences. At present: **none established.**

## 6. Counterexamples and failure conditions to check
- Neutralisability can fail for proper priors when marginals are incompatible (Thm D/P7: with fixed ν(Λ)<∞ and φ-free feedback, requires m to be a mixture over θ's of the kernel; test with TP2 kernels).
- LP bounds are numerically unreliable when likelihood entries span many orders of magnitude (observed): require log-domain/column truncation with certified error.
- Bounds are only as meaningful as the marginals: if the θ-marginal is flat/improper, the Fréchet class is vacuous or infinite.

## 7. Computational validation plan
1. Certified LP bounds (rescaling + exact-rational check at small size) on the thinning model; bounds for posterior mean, credible-interval endpoints, and information price inf side. (deterministic; <1 CPU-hour)
2. Neutralisability LP feasibility map over (μ_φ, μ_θ) families for Poisson/NB thinning (B2); compare with Prop N predictions (mixed-Poisson predictive).
3. Entropic-OT (Sinkhorn) family B-T4, verifying the oracle-posterior form by direct computation.
4. Only afterwards any Monte Carlo (needs your approval).

## 8. Applications
Capture–recapture with a validation module (existing); copula/margin–dependence models (Kock et al. 2026) where the dependence module is uncertain; multi-source epidemic models. Dataset still to be chosen.

## 9. JRSSB suitability
**Not currently suitable.** JRSSB methodology needs a new, broadly useful inferential tool or theorem plus compelling data analysis. B-T2 could become such a theorem; everything else is, on present evidence, implied by robust Bayes + OT. Honest probability of a JRSSB-level contribution from Track B before reading the unread items below: low (≈10%), slightly higher than Track A only because B2 is a clean unexplored feasibility question.

## 10. Prioritised roadmap
1. **Identify and read “Bayesian Inference with Specified Prior Marginals”**; read Lavine (1991), Berger et al. (2000 chapter), Frazier–Nott 2202.09968 (coupling diagnostics), Bartl et al. 2017 and arXiv:2307.00779 in full. (1 session; may kill the track)
2. Try to formulate B2 as a Strassen/Kellerer duality and test it on the Poisson/NB thinning family against Prop N. (1–2 sessions)
3. Certified LP implementation and the neutralisability map (§7.1–7.2). (1 session)
4. Only if B2 gives a clean theorem with independent human verification: develop applications and a manuscript.
