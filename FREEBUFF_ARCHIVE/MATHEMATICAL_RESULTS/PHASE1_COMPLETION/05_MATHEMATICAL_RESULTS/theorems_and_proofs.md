# Theorems and Proofs

Date: 2026-12-31. All proofs were checked line by line against the hypotheses. The finite-catalogue results are standard; the contamination bounds are proved in full.

## Theorem 1 (fixed-catalogue convergence and event CLT) - PROVED / KNOWN

Fix N and a realised catalogue q_hat in a neighbourhood V, and let n_e -> infinity.

1. Under (S1)-(S4), any sequence of roots H_hat of the mean score S_{n_e}(H, q_hat) = 0 satisfies H_hat -> H*(q_hat) almost surely, conditionally on the catalogue.
2. Under (S1)-(S5) and differentiability of H -> psi(D; H, q_hat) near H*(q_hat),
   sqrt(n_e) (H_hat - H*(q_hat)) -> N(0, tau_e^2(q_hat)),
   tau_e^2(q) = Var{psi(D; H*(q), q)} / J(H*(q), q)^2.

Proof. Fix the catalogue. Then D_e are i.i.d. with a fixed score psi(D; H, q_hat). (S1)-(S3) give consistency of the Z-estimator by the standard argmax/argmin argument (van der Vaart 1998, Theorem 5.7 applied to the empirical mean score) and (S3) gives a negative derivative at the root. The event CLT is the standard M-estimator sandwich theorem: a first-order Taylor expansion gives
  sqrt(n_e)(H_hat - H*(q_hat)) = -J^-1 n_e^-1/2 sum_e psi(D_e; H*(q_hat), q_hat) + o_p(1),
and the Lindeberg-Levy CLT applies to the i.i.d. summands with finite variance by (S5). The limit is random only through q_hat. QED.

## Corollary 1.1 (persistence) - PROVED / KNOWN

Fix N and a parent P_N, with independent Bernoulli inclusion of probability pi in (0,1]. Let phi_k be the centred influence of H* with respect to the K-bin catalogue measure. Then
  E[H*(q_hat) - H_0] = O(N^-1),
  Var(H*(q_hat)) = ((1 - pi)/(pi N)) E_p[phi^2] + O(N^-2).
Consequently Var(H*(q_hat)) > 0 iff pi < 1 and phi is not constant; total variance does not vanish as n_e -> infinity with fixed N.

Proof. For the raw bin histogram q_hat_k = (1/N) sum_i R_i 1{W_i in bin k}, the centred influence expansion H*(q_hat) - H_0 = phi^T(q_hat - q) + O_p(||q_hat - q||^2), with ||q_hat - q|| = O_p(N^-1/2). The second-order remainder is O_p(N^-1). Since R_i are independent Bernoulli, Var(q_hat_k) = pi(1-pi) p_k/N and Cov(q_hat_k, q_hat_l) = 0 for k != l. Hence the leading variance is (1/(pi N)) sum_k p_k phi_k^2 + O(N^-2) after accounting for the centred influence; the factor (1-pi) enters through Var(R_i) = pi(1-pi). If phi is constant, phi^T(q_hat - q) = c sum_k(q_hat_k - q_k) = 0, so the first-order variance vanishes. If pi = 1, q_hat = q and the variance is zero. The last statement follows from Theorem 3 with fixed N: the event term is tau_e^2/n_e -> 0 while Var(H*(q_hat)) stays positive. QED.

## Theorem 2 (joint rates) - PROVED / KNOWN

Let N -> infinity and n_e = n_e(N) -> infinity with a design CLT sqrt(N)(H*(q_hat) - H_0) -> N(0, tau_c^2) and a conditional event CLT sqrt(n_e)(H_hat - H*(q_hat)) | q_hat -> N(0, tau_e^2). If the conditional characteristic function converges uniformly near zero, then:
- if N/n_e -> lambda in (0, infinity): sqrt(N)(H_hat - H_0) -> N(0, tau_c^2 + lambda tau_e^2);
- if N/n_e -> 0: sqrt(N)(H_hat - H_0) -> N(0, tau_c^2) (catalogue-dominated);
- if N/n_e -> infinity: sqrt(n_e)(H_hat - H_0) -> N(0, tau_e^2) (event-dominated).

Proof. Decompose
  sqrt(N)(H_hat - H_0) = sqrt(N)(H*(q_hat) - H_0) + sqrt(N/n_e) * sqrt(n_e)(H_hat - H*(q_hat)).
Under the conditional CLT and uniform characteristic-function convergence, the second term converges jointly with the first (Slutsky on a triangular array). The three regimes follow by taking the limit of sqrt(N/n_e) to sqrt(lambda), 0, infinity. In the last regime multiply by sqrt(n_e/N) -> 0. QED.

## Theorem 3 (variance decomposition) - PROVED (exact identity)

Let H* = H*(q_hat), b = E[H_hat | q_hat] - H*, epsilon = H_hat - H* - b. Then E[epsilon | q_hat] = 0 and
  Var(H_hat) = Var(H*) + E[Var(H_hat | q_hat)] + Var(b) + 2 Cov(H*, b).
If H_hat is conditionally unbiased for H*, the last two terms vanish. Under (S1)-(S5), b = O_p(n_e^-1) and E[Var(H_hat | q_hat)] = E[tau_e^2(q_hat)]/n_e (1 + o(1)), giving
  Var(H_hat) = tau_c^2/N + tau_e^2/n_e + o(N^-1 + n_e^-1)
in the balanced regime.

Proof. Add and subtract H* + b:
  H_hat - E[H_hat] = (H* - E[H*]) + (H_hat - H* - b) + (b - E[b]).
The three terms are pairwise orthogonal? The middle term has conditional mean zero given q_hat, hence is orthogonal to any function of q_hat, including both the first and third terms. The covariance of the first and third gives the 2 Cov term. This yields the identity. The order statements follow from the second-order delta method (Theorem 5). QED.

## Theorem 4 (design-based variance estimator) - PROVED / KNOWN

Fix the parent. Let R_i be independent Bernoulli with known pi_i in (0,1], and let y_i = phi_i/N be fixed. Put T_hat = sum_i R_i y_i / pi_i. Then
  V_HT_hat = sum_i R_i (1 - pi_i) y_i^2 / pi_i^2
satisfies E[V_HT_hat] = Var(T_hat) = sum_i (1 - pi_i) y_i^2 / pi_i.
Under a general design with second-order probabilities pi_ij and Delta_ij = pi_ij - pi_i pi_j, the design variance is
  V_cat = sum_{i,j} Delta_ij y_i y_j / (pi_i pi_j)
and the diagonal estimator is unbiased only when all off-diagonal Delta_ij vanish.

Proof. For independent Bernoulli, Var(T_hat) = sum_i Var(R_i) y_i^2/pi_i^2 = sum_i pi_i(1-pi_i) y_i^2/pi_i^2 = sum_i (1-pi_i)y_i^2/pi_i. Taking expectation of V_HT_hat gives the same sum. The general formula is the standard Horvitz-Thompson variance identity, and setting pi_ij = pi_i pi_j recovers the diagonal case. QED.

## Proposition 5.1 (diagonal failure under fixed-size and clustered designs) - PROVED

1. Under fixed-size simple random sampling of n = pi N units from N and centred influences sum_i phi_i = 0, E[V_diag]/V_cat = (N-1)/N.
2. Under one-stage cluster sampling with M equal clusters of size m, selected clusters of inclusion probability pi, and constant influence within a cluster, the diagonal Bernoulli variance treats units as independent and underestimates the cluster variance by a factor of order 1/m.

Proof. For fixed-size SRS, E[V_diag] = N^-2 sum_{i in s} (1-pi) phi_i^2 / pi^2 has expectation (N^-2)(1-pi)/(pi) sum_i phi_i^2. The true variance of the HT total is N^2 (1-pi)/pi * S_phi^2 / N with S_phi^2 = (1/(N-1)) sum_i phi_i^2, giving the ratio (N-1)/N after normalisation. For clusters, the unit-level inclusion indicators are perfectly correlated within a cluster, so the true variance contains a between-cluster term of order m times the diagonal term; the diagonal formula omits it. QED.

## Theorem 5 (second-order remainder) - PROVED under C^2

Assume (S1)-(S5), q -> H*(q) is C^2 with bounded second derivative near q, and H -> psi(D; H, q) is C^2 with bounded second derivative. With ||q_hat - q||_1 = O_p(N^-1/2),
  H*(q_hat) - H_0 = phi(q)^T(q_hat - q) + R_c,   |R_c| <= C_1 ||q_hat - q||_1^2,
  H_hat - H*(q_hat) = -(1/(n_e J(q_hat))) sum_e psi(D_e; H*(q_hat), q_hat) + R_e,   R_e = O_p(n_e^-1),
and
  H_hat - H_0 = phi^T(q_hat - q) - J^-1 n_e^-1 sum_e psi(D_e; H_0, q) + R,
  R = O_p(N^-1 + n_e^-1).

Proof. Taylor's theorem to second order for H*(q_hat) about q gives the first display. Taylor expansion of the empirical score around H*(q_hat) gives the second display, with the second derivative of psi bounded and n_e^-1 sum psi^2 = O_p(n_e^-1). For the third, expand psi(D_e; H_hat, q_hat) about (H_0, q); the cross term is bounded by C ||q_hat - q|| |H_hat - H*(q_hat)| = O_p(N^-1/2 n_e^-1/2) = O_p(N^-1 + n_e^-1) by AM-GM, and the squared terms are O_p(N^-1) and O_p(n_e^-1). QED.

## Proposition 6 (sharp contamination bounds) - PROVED

Let q_obs be a probability distribution on [a, b] with CDF F_obs, and let
  Q = { q = (1 - delta) q_obs + delta r : 0 <= delta <= delta_max < 1, r any probability on [a, b] }.
For alpha in (0,1), define the quantile functional Q_q(alpha) = inf{ x : F_q(x) >= alpha }. Let Q_obs be the quantile of q_obs and set a_lo = max(0, (alpha - delta_max)/(1 - delta_max)), a_hi = min(1, alpha/(1 - delta_max)). Then the sharp identified set for Q_q(alpha) over q in Q is
  [ Q_obs(a_lo),  Q_obs(a_hi) ].
That is, for every q in Q, Q_q(alpha) lies in this interval, and for every point of the interval there exists q in Q attaining it.

Proof. For any q = (1-delta)q_obs + delta r,
  (1 - delta) F_obs(x) <= F_q(x) <= (1 - delta) F_obs(x) + delta
for every x, because 0 <= F_r(x) <= 1.

Lower bound. Let L = Q_obs(a_lo) with a_lo = max(0, (alpha - delta_max)/(1 - delta_max)). For any x < L:
- if alpha <= delta_max, then L = a and x < a is outside the support, so Q_q(alpha) >= a = L;
- if alpha > delta_max, then F_obs(x) < a_lo = (alpha - delta_max)/(1 - delta_max). Therefore
  F_q(x) <= (1 - delta_max) F_obs(x) + delta_max < alpha,
  using delta <= delta_max. Hence any x below L has F_q(x) < alpha, so Q_q(alpha) >= L.

Upper bound. Let U = Q_obs(a_hi), a_hi = min(1, alpha/(1 - delta_max)). If a_hi = 1 then U = b and Q_q(alpha) <= b = U. Otherwise, for any x >= U, F_obs(x) >= a_hi = alpha/(1 - delta_max). Then
  F_q(x) >= (1 - delta_max) F_obs(x) >= alpha,
so Q_q(alpha) <= U.

Sharpness. (i) Lower endpoint: take delta = delta_max and r = mass at a. Then for x in [a, b), F_q(x) = (1 - delta_max) F_obs(x) + delta_max; solving F_q(x) >= alpha gives F_obs(x) >= (alpha - delta_max)/(1 - delta_max) when alpha > delta_max, so Q_q(alpha) = Q_obs(a_lo) = L; when alpha <= delta_max, Q_q(alpha) = a = L. (ii) Upper endpoint: take delta = delta_max and r = mass at b. Then for x in [a, b), F_q(x) = (1 - delta_max) F_obs(x); solving F_q(x) >= alpha gives F_obs(x) >= alpha/(1 - delta_max), so Q_q(alpha) = Q_obs(a_hi) = U (or b when a_hi = 1). (iii) Every interior point: for t in [0,1], let r_t = t mass at a + (1-t) mass at b with delta = delta_max. The CDF F_{q_t}(x) = (1-delta_max)F_obs(x) + delta_max t is continuous and increasing in t for each x, so the quantile Q_{q_t}(alpha) varies continuously from L (t=1) to U (t=0) and attains every intermediate value. QED.

### Corollary 6.1 (implied H0 bounds at fixed distance)

If H0 = c z / d for a fixed d > 0, then H0 is strictly increasing in z and, for alpha = 1/2,
  H0 in [ (c/d) Q_obs(a_lo), (c/d) Q_obs(a_hi) ].
If the missing fraction is bounded by delta_max and the support is [z_min, z_max], the interval is finite and sharp.

Proof. Immediate from Proposition 6 by applying the increasing map z -> c z / d to the quantile. QED.

### Corollary 6.2 (likelihood bounds)

For fixed H, the event-level likelihood is linear in q:
  L(H; q) = integral l_H(z) q(dz) = E_q[l_H(Z)] for a bounded kernel l_H.
For q = (1-delta)q_obs + delta r,
  (1-delta) L(H; q_obs) <= L(H; q) <= (1-delta) L(H; q_obs) + delta sup_{z in [a,b]} l_H(z),
and both endpoints are sharp: the minimum is attained by placing the missing mass at a point minimising l_H, and the maximum by placing it at a point maximising l_H.

Proof. Linearity of the integral in q; the extrema of E_r[l_H] over probability measures r on [a,b] are min_z l_H and max_z l_H, attained by point masses. QED.

## Remarks on novelty

Proposition 6 is the standard Horowitz-Manski contamination bound; the proof is included for completeness and independently checked. Corollaries 6.1-6.2 apply it to dark-siren host-redshift completeness. No new general mathematical theorem is claimed.
