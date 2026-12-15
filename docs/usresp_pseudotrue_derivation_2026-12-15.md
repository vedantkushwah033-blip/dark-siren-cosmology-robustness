# Pseudo-true H0 under hidden-host omission: derivation and numerical verification (15 Dec 2026)

Code: `usresp_darksiren/pseudotrue.py`; data: `usresp_darksiren/pseudotrue.json` (81 cells: truth 60/70/80, noise 5/10/20%, f 0.15/0.30/0.45, z_h 0.025/0.03/0.035, plus f=0 not needed).
Model (repo revision ecb26088): listed hosts z=(0.02,0.04) with weights (0.7,0.3); hidden host at z_h with population fraction f; d | host k ~ N(c z_k/H0*, σ²) truncated to d>0; σ = noise·c·0.03/H0*. The omitted analysis uses ℓ(H0;d) = log Σ_{j listed} v_j N(d; c z_j/H0, σ²)/Φ(c z_j/(H0 σ)).

## 1. Definition (exact)
H0† = argmax over H0 of E_g[ℓ(H0; D)], g the true mixture including the hidden host. This is the Kullback–Leibler projection of g onto the omitted model family (White 1982; Kleijn & van der Vaart 2012). It is exact as a definition for any σ. Whether the posterior concentrates there depends on n; for n=1 it does not, so H0† describes a tilt of the likelihood, not a posterior location. (Check: at n=100 the simulated mean error is +4.41 at 5% noise and +4.18 at 10% noise, with numerical H0†−70 = +4.40 and +4.15.)

## 2. Regime A: separated-host approximation (closed form)
Assume σ is small relative to host spacing, so each observation is attributed to a single nearest listed host. Put u=1/H0, u*=1/H0*. A true listed host k contributes −½(c z_k(u−u*)/σ)² with weight (1−f)v_k. A hidden observation is attributed to the nearest listed host j, contributing −½(c(z_h u* − z_j u)/σ)². Setting d/du of the sum to zero:

  H0† = H0* · [(1−f)Z + f z_j²] / [(1−f)Z + f z_j z_h],  Z = Σ v_k z_k² = 7.6×10⁻⁴,

with j = 0.02 if z_h < 0.03 and j = 0.04 if z_h > 0.03. Ignored: the Φ truncation factor (negligible when c z/(H0σ) ≫ 1) and the mixture weights' effect on attribution.
Valid when the nearest-host assignment is unambiguous and σ ≪ spacing. It is a heuristic approximation, not a theorem; I have not bounded its error.

## 3. Regime B: numerical expected-log-likelihood maximisation (the reference)
E_g[ℓ] evaluated by trapezoid quadrature over d (step σ/60, ±8σ around the three host means) on an H0 grid of step 0.05 over [40,110]; maximiser located on the grid (resolution ±0.05). Both the unconstrained and the prior-constrained [50,90] maximisers are recorded. No cell had its unconstrained maximiser on the grid edge.
Truth 70 (all f, z_h ≠ 0.03):
| noise | f | z_h | closed form | numeric | numeric − closed |
|---|---|---|---|---|---|
| 5% | 0.15 | 0.025 | 68.54 | 68.55 | +0.01 |
| 5% | 0.15 | 0.035 | 72.45 | 72.45 | −0.00 |
| 5% | 0.30 | 0.025 | 66.92 | 66.90 | −0.02 |
| 5% | 0.30 | 0.035 | 74.41 | 74.40 | −0.01 |
| 5% | 0.45 | 0.025 | 65.10 | 65.10 | −0.00 |
| 5% | 0.45 | 0.035 | 76.01 | 76.00 | −0.01 |
| 10% | 0.15 | 0.025 | 68.54 | 68.75 | +0.21 |
| 10% | 0.15 | 0.035 | 72.45 | 72.20 | −0.25 |
| 10% | 0.30 | 0.025 | 66.92 | 67.15 | +0.23 |
| 10% | 0.30 | 0.035 | 74.41 | 74.15 | −0.26 |
| 10% | 0.45 | 0.025 | 65.10 | 65.25 | +0.15 |
| 10% | 0.45 | 0.035 | 76.01 | 75.85 | −0.16 |
| 20% | 0.15 | 0.025 | 68.54 | 69.75 | +1.21 |
| 20% | 0.15 | 0.035 | 72.45 | 70.25 | −2.20 |
| 20% | 0.30 | 0.025 | 66.92 | 69.40 | +2.48 |
| 20% | 0.30 | 0.035 | 74.41 | 70.50 | −3.91 |
| 20% | 0.45 | 0.025 | 65.10 | 68.80 | +3.70 |
| 20% | 0.45 | 0.035 | 76.01 | 70.75 | −5.26 |
Over all 54 non-tie cells (truth 60/70/80): max |numeric − closed| is 0.021 at 5%, 0.30 at 10%, 6.0 at 20%.

## 4. Regime C: high noise (20%) — the approximation fails
At 20% noise σ is comparable to the distance gap between hosts, so attribution is soft, and the pseudo-true shift is much smaller than the closed form predicts (e.g. +0.5 versus +4.4 at f=0.30, z_h=0.035). The closed form must not be used there; use the numerical value. The closed-form sign is still right but its size is wrong by up to ~6 km/s/Mpc.

## 5. Regime D: tie case z_h = 0.03
The hidden host is equidistant (in redshift) from both listed hosts, attribution depends on the mixture weights and on d, and the objective is non-smooth in the attribution. No closed form is offered. Numerical values at truth 70:
| noise | f=0.15 | f=0.30 | f=0.45 |
|---|---|---|---|
| 5% | 73.70 | 79.25 | 83.15 |
| 10% | 71.15 | 74.95 | 81.00 |
| 20% | 70.15 | 70.40 | 70.75 |
The tie-case shift is larger than for either neighbouring z_h at low noise (e.g. +9.25 at 5%, f=0.30). At truth 80 the free maximiser lies beyond the prior upper bound 90 (up to 95.0 at 5%, f=0.45), and the prior-constrained maximiser sits on the boundary at 90; there the posterior is pushed against the prior edge and H0† is not a meaningful point estimate of location. I have not derived why the tie case is larger; the numerics are reported as found.

## 6. Prior-averaged calibration identity and bound (supporting context only; not a contribution)
Setting. Parameter θ ~ π (here uniform on [50,90]); data Y | θ ~ p(·|θ); σ **fixed** (not a function of θ); the analyst's posterior built from the same π and p. Then for any credible-set rule with posterior content a, P(θ ∈ CI(Y)) = a, equivalently ∫ c(θ)π(dθ) = a with c the fixed-truth coverage. With E[c−a]=0, E[(a−c)₊] = E[(c−a)₊] ≤ 1−a, so π{c < a−δ} ≤ (1−a)/δ. This is standard simulation-based-calibration reasoning (Cook, Gelman & Rubin 2006; Talts et al. 2018). It does not apply when the generator and analysis model differ (omitted arm), or when σ depends on θ as in the repo's generator. For a misspecified analysis with marginal coverage a_m, the same argument gives π{c < a_m − δ} ≤ (1−a_m)/δ.
Numerics (`identity.py`, `figures.py`, fixed σ = 10%-noise value at 70, f=0.3, z_h=0.035): oracle prior-average 95% coverage 0.949 (nominal 0.95), omitted 0.880 (Figure 1). Across 80 midpoint truths the oracle's fixed-truth coverage ranges from 0 (at the prior edge) to 0.99.
