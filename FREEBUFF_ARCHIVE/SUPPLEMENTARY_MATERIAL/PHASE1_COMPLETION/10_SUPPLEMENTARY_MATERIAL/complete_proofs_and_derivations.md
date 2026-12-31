# Supplementary Material: Proofs and Additional Derivations

Date: 2026-12-31. Companion to `../05_MATHEMATICAL_RESULTS/theorems_and_proofs.md`.

## A.1 Complete proof of Proposition 6 (sharp contamination bounds)

Let q_obs have CDF F_obs on support [a,b]. Let q = (1-δ)q_obs + δ r with r a probability on [a,b] and 0 ≤ δ ≤ δ_max < 1. For any x,
  F_q(x) = (1-δ)F_obs(x) + δ F_r(x),
so (1-δ)F_obs(x) ≤ F_q(x) ≤ (1-δ)F_obs(x) + δ.

Let α ∈ (0,1), a_lo = max(0,(α-δ_max)/(1-δ_max)), a_hi = min(1,α/(1-δ_max)), L = Q_obs(a_lo), U = Q_obs(a_hi).

Lower: if x < L and α ≤ δ_max, then x < a and Q_q(α) ≥ a = L. If α > δ_max, F_obs(x) < a_lo, so F_q(x) ≤ (1-δ_max)F_obs(x)+δ_max < α; hence Q_q(α) ≥ L.

Upper: if a_hi = 1, U = b and Q_q(α) ≤ b. Otherwise x ≥ U gives F_obs(x) ≥ a_hi, so F_q(x) ≥ (1-δ_max)F_obs(x) ≥ α and Q_q(α) ≤ U.

Sharpness:
- Lower endpoint attained with δ = δ_max and r = point mass at a: for x ∈ [a,b), F_q(x) = (1-δ_max)F_obs(x)+δ_max; the smallest x with F_q(x) ≥ α gives F_obs(x) ≥ (α-δ_max)/(1-δ_max), so Q_q(α) = L (or a if α ≤ δ_max).
- Upper endpoint attained with δ = δ_max and r = point mass at b: for x < b, F_q(x) = (1-δ_max)F_obs(x); the smallest x with F_q(x) ≥ α gives F_obs(x) ≥ α/(1-δ_max), so Q_q(α) = U (or b if a_hi = 1).
- Interior: r_t = t δ_a + (1-t) δ_b gives F_{q_t}(x) = (1-δ_max)F_obs(x)+δ_max t, which is continuous and monotone in t; Q_{q_t}(α) moves continuously between L and U.

QED.

## A.2 Exact flat-prior weight and power-tilt analysis

The pilot's flat-prior pair weight is w_flat = w_sky * H0 / dL^3. The raw pair weight is w_raw = w_sky. Therefore
  w_flat / w_raw = H0 / dL^3.
A pure power tilt would require w_flat / w_raw = H0^k, i.e. dL^-3 = H0^{k-1}, which does not hold across pairs. Numerically, regressing log(w_flat/w_raw) on log H0 gives slope 2.158, correlation 0.786; the residual scatter is large. The effective k on raw host-z pairs to reach the flat median 170.91 is 3.210. On the PE self-pairs the support maximum is 67.569, so no finite k reaches 170.91.

Derivation of the flat-prior correction: the PE samples are drawn from p(dL | data) ∝ L(dL) p0(dL) with p0(dL) ∝ dL^2. Dividing by p0 and applying the Jacobian |dz/dH0| = dL/c? For the pair construction H0 = c z/d, the change of variables in the posterior produces the H0/dL^3 factor used by the pilot. This is an estimator-specific construction; it is not the same as a prior tilt on H0 alone.

## A.3 Shapley formulas

For three binary factors Z, D, W, the Shapley value of factor f is
  φ_f = (1/6) Σ_{π} [ v(S_{π,f} ∪ {f}) - v(S_{π,f}) ],
where π runs over the 6 permutations and S_{π,f} is the set of factors before f in π. The values in `shapley_decomposition.json` satisfy φ_Z + φ_D + φ_W = v({Z,D,W}) - v(∅) = 170.9076 - 65.6797 = 105.2278 exactly. Pairwise interaction at the two levels of the third factor is the second difference v_11 - v_10 - v_01 + v_00.

## A.4 Bound on event-level likelihood under contamination

Since L(H;q) = ∫ l_H(z) q(dz), q = (1-δ)q_obs + δ r gives
  (1-δ)L(H;q_obs) + δ min_z l_H(z) ≤ L(H;q) ≤ (1-δ)L(H;q_obs) + δ max_z l_H(z).
The endpoints are attained by point masses at the minimiser/maximiser of l_H.
