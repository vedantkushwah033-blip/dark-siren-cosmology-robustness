# Phase 17 — journal-level feasibility study (mathematical statistics)

Branch `research/isba-discovery-q1-20261221`; continues Phase 16 (`af2cad79`, which itself continues `f14cd278`). No manuscript drafted. No new simulations; deterministic checks in `research/isba_discovery_q1/verify_phase17.py` (exact Fractions / closed forms). No qualified human review; no AI review of this phase's new items beyond my own derivations (the statements below that are marked *unreviewed* have not been checked by anyone else).

## 1. Directions examined and why each fails to give a journal-level contribution

1. **Classification of clean feedback (Phases 14–15).** Elementary corollaries of relative invariance (Hartigan 1964 §4) and uniqueness theorems; κ=0,1 cases published (Link 2013 p.2176). Closed in Phase 16.
2. **Asymptotics/calibration of cut vs joint under clean feedback.** With feedback h(φ)=φ^{−κ} the joint is the cut under prior π0·φ^{κ}; the difference is a fixed O(1) prior factor against likelihood of order n, so Bernstein–von Mises gives equality to first order and an O(1/n) discrepancy in location. No new phenomenon; Link 2013 already displays the “pseudo-observation” interpretation.
3. **Dependent priors — neutralising priors (new angle, below).** Mathematics reduces to a known theorem.
4. **Misspecification/semi-modular inference.** Already an active literature (Carmona–Nicholls 2020, Frazier et al., Moss–Rousseau, Liu–Goudie, arXiv:2301.10911 — all only partially read by me earlier). I have no new angle and cannot do a competent prior-art audit of it within this session’s access limits.
5. **Finite-population/FPC.** Belongs to the separate JSSAM project; no formal connection to the cut question was established and I do not link them.

## 2. The one new angle: feedback depends on the *prior dependence structure*, not only on the likelihood

For the catalogue count c|N,π~Bin(N,π) the feedback factor is Z_c(π)=Σ_N p(N|π)Bin(c;N,π). Phase 13/14 assumed p(N) free of π. Allow p(N|π) to depend on π (proper priors).

**Prop N (neutralising priors; elementary).** For a given pmf m of c, a conditional prior p(·|π) with Z_c(π)=m(c) for all c exists and is unique iff G_m(1−(1−t)/π) is a pgf (absolutely monotone) in t∈[0,1]. Requiring this for every π∈(0,1) holds iff m is a mixed Poisson law, and then p(·|π)=MixedPoisson(Λ/π) with Λ∼F, F the mixing law of m, i.e. N|π is Poisson with rate Λ/π, equivalently **Λ=πμ independent of π a priori**. Exact checks: Poisson(Λ/π)→Poisson(Λ) (rel err 6e−15); negative binomial: N|π~NB(r,q′), q′=πq/(1−(1−π)q) thins to NB(r,q) (exact Fraction identity).
*Interpretation (statistically meaningful but not deep):* for this model cut=joint holds exactly with proper priors precisely when the prior makes the expected *catalogued* count Λ=πμ (not the population mean μ) independent of π — Raftery’s (λ,θ) independent parametrisation (read: Raftery 1988 pp.223–224 introduction; he chose it for elicitation reasons, not for modular reasons). Independent (μ,π) priors — the other natural default, used in docs/02 and by Link’s proper approximations — give positive price of cutting (Phase 13 V5: 0.03–0.21 nats).
*Prior art for the mathematics:* this is exactly Mecke (1968, Satz 4.2) as stated and credited in Kella & Löpker (arXiv:2202.10296, Thm 6: X is an α-thinning of some distribution for all α∈(0,1] iff X is mixed Poisson; Thm 1 and Thms 12–13 give the thinned-from probabilities); also the mixed-Poisson case of arXiv:0708.4177 Prop. 2, which that paper attributes to Grandell (Thm 2.3). I read these two arXiv papers through page extracts, not the 1968 original. So Prop N is a **direct corollary of a known theorem**; the cut-posterior reading and the connection to prior-dependence (Raftery’s parametrisation) is the only unclaimed element, and it is a remark, not a theorem.

## 3. A second observation (unrelated to the model): a sharp prior-free bound on cut–joint discrepancy

**Lemma TV (unreviewed; elementary).** If Z_{y2}(φ)∈[a,b] on the support of the cut φ-marginal f and r=b/a, then TV(cut,joint)≤(√r−1)/(√r+1), attained by a two-point f. Proof: joint=fZ/E_fZ, TV=½E_f|Z−μ|/μ with μ=E_fZ; the classical bound E|Z−μ|≤2(μ−a)(b−μ)/(b−a) on [a,b] gives TV≤(μ−a)(b−μ)/{(b−a)μ}, maximised at μ=√(ab) with value (√b−√a)/(√b+√a). Brute-force check (grid of 2–3-point laws, r∈{1.5,4,25}) agrees. *Not claimed new:* a one-line moment inequality; no search of the cut literature for it was possible within access limits.
*Use:* for flat-N feedback Z∝1/π, r=π_max/π_min of the cut posterior’s effective support — a worst-case bound, usually very loose; no sharper statistical consequence derived.

## 4. Verdict
**No journal-level contribution found; no manuscript.** Honest accounting:
- Everything proved is either published (Link 2013 κ=0,1; Hartigan relative invariance; Mecke 1968 via Kella–Löpker), or an elementary corollary/inequality.
- The only observation with pedagogical value — that cut=joint depends on *how the prior couples N and π* (independent μ vs independent catalogue-mean Λ), and the exact characterisation of the neutralising conditional priors — is a worked example of a known thinning theorem.
- No statistically consequential discovery (no change in calibration, coverage or decisions) has been demonstrated; the Phase 13 V5 and earlier exact-coverage results show effects of ≤0.2 nats and coverage differences of a few percentage points, consistent with pseudo-observation effects.

## 5. Strongest remaining research direction (suggested, not started)
*“When does cutting feedback pay under module-2 misspecification, and is the benefit predicted by the information price I(φ;Y2|Y1)?”* A theory of cut-versus-joint **risk under local misspecification** in count/selection models (finite-sample, exact computation available because the thinning feedback is closed-form) would be a statistically consequential question where the exact formulas here could provide non-asymptotic answers, and it would build on arXiv:2301.10911 (posterior risk of modular inference). Why not now: I could not read that literature in full, no model for misspecification of module 2 has been fixed, any answer requires designed numerical experiments (standing rule: present the exact experiment first), and the prior-art risk is high (Frazier, Moss–Rousseau, Liu–Goudie, Carmona–Nicholls). I recommend it only if the owner has a real data application and a supervisor or co-author who works in modular inference.

## 6. Journal suitability
Nothing currently supports submission to mathematical statistics or Bayesian journals. A teaching note or the open-source verification scripts are the only honest outputs.

## 7. Integrity
Prior phases’ findings preserved in `docs/phase13`–`phase16`; no historical result changed. All branches untouched; `main` unchanged.
