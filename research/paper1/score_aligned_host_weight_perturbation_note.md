# Paper 1 theory note — first-order score-aligned host-weight error

**Status:** analytical derivation / proposed diagnostic; not yet validated on the full IPW simulation outputs.

## 1. Selected multi-event likelihood

For a fixed finite parent population, let (p_i) be the normalized oracle host weight for galaxy (i), including the declared merger-host weighting but not the catalogue-inclusion or GW-detection probabilities. For event (j), define

- (K_{ji}(H_0)=p(d_jmid z_i,H_0)), the event-distance likelihood contribution for galaxy (i);
- (S_i(H_0)=P(D_{m GW}=1mid z_i,H_0)), the GW detection probability for galaxy (i);
- (N_j(H_0)=sum_i p_i K_{ji}(H_0));
- (A(H_0)=sum_i p_i S_i(H_0)).

The conditional-on-detection, selection-normalized multi-event likelihood is

[
L(H_0;p)=prod_{j=1}^{J}rac{N_j(H_0)}{A(H_0)}.
]

This is the oracle finite-parent likelihood used in Paper 1. Catalogue inclusion probabilities (pi_i=P(R_i=1mid x_i)), host/rate weights (h_i), and GW detection probabilities (S_i(H_0)) remain distinct objects.

## 2. First-order perturbation from estimated host weights

Let (widehat p_i) be the normalized host weights obtained from an estimated catalogue-inclusion correction, and write

[
widehat p_i=p_i(1+epsilon_i),qquad sum_i p_iepsilon_i=0.
]

Here (epsilon_i) is the relative perturbation of the *normalized host mixture*. It includes both finite-validation noise and systematic error from inclusion-model misspecification; the two sources should be separated in the experiment design.

For each event,

[
widehat N_j=N_j+sum_i p_iepsilon_iK_{ji},qquad
widehat A=A+sum_i p_iepsilon_iS_i.
]

Using (log(1+x)=x+O(x^2)),

[
egin{aligned}
deltaell(H_0)
&=log L(H_0;widehat p)-log L(H_0;p)\
&=sum_{j=1}^{J}
left[
rac{sum_i p_iepsilon_iK_{ji}}{N_j}
-rac{sum_i p_iepsilon_iS_i}{A}
ight]+O(|epsilon|^2)\
&=sum_i p_iepsilon_i,g_i(H_0)+O(|epsilon|^2),
end{aligned}
]

where

[
g_i(H_0)=
sum_{j=1}^{J}rac{K_{ji}(H_0)}{N_j(H_0)}
-Jrac{S_i(H_0)}{A(H_0)}.
]

Because (sum_i p_i g_i(H_0)=J-J=0), the first-order change is a centered weighted inner product between the host-weight error (epsilon_i) and the event/selection sensitivity profile (g_i(H_0)).

## 3. Why ESS alone cannot determine downstream impact

Kish ESS and maximum normalized weight describe the *concentration* of (widehat p). They do not encode the direction of (epsilon) relative to (g(H_0)). Two perturbations can have the same weighted squared magnitude (and therefore similar leading-order ESS) while having very different score alignment:

- if (epsilon) is aligned with (g(H_0)), the first-order likelihood perturbation can be large;
- if (epsilon) is approximately orthogonal to (g(H_0)), the first-order perturbation can be near zero even with the same concentration.

This provides a mathematical explanation for the observed gamma-dependent ESS/maximum-weight associations. It motivates a simulation-only diagnostic

[
D_{m align}(H_0)=left|sum_i p_iepsilon_i g_i(H_0)ight|,
]

alongside ESS and maximum weight. The sign of the inner product should also be retained because it determines the direction of the likelihood perturbation.

## 4. Approximate downstream posterior effect

For a posterior (pi(H_0mid D,p)), the first-order change in the posterior mean is

[
delta E[H_0mid D]
approx
operatorname{Cov}_{pi(H_0mid D,p)}
left(H_0,deltaell(H_0)ight).
]

Near a well-defined posterior mode (widehat H_0), the corresponding mode displacement is approximately

[
deltawidehat H_0
approx
-rac{partial_{H_0}deltaell(widehat H_0)}
{partial_{H_0}^{2}ell(widehat H_0)}.
]

Thus the same host-weight perturbation can have a larger parameter effect when the posterior is weakly curved, even if the change in log likelihood is similar. This connects host-weight error, event/selection sensitivity, and posterior information.

## 5. Proposed Paper 1 test

For every simulated replicate and each successful IPW arm:

1. Recover oracle normalized host weights (p_i) and estimated-IPW normalized host weights (widehat p_i).
2. Compute (epsilon_i=widehat p_i/p_i-1).
3. Evaluate (g_i(H_0)) on the inference grid using the same event kernels and GW selection term as the likelihood.
4. Record signed (D_{m align}(H_0)=sum_i p_iepsilon_i g_i(H_0)), its absolute value, and the maximum over the posterior-relevant H0 region.
5. Compare these with ESS, maximum normalized weight, posterior-median error, interval noncoverage, and oracle-minus-IPW posterior changes.
6. Use replicate-grouped held-out prediction; do not select thresholds and evaluate them on the same replicates.

The primary test is whether score alignment adds out-of-sample predictive value beyond condition labels, ESS and maximum weight. The metric is available as an oracle diagnostic in simulation because (p_i) is known; it is not directly deployable as an observed-data diagnostic without an estimated reference mixture.

## 6. Assumptions and limits

- The expansion assumes small relative perturbations and positive normalized weights. Severe positivity violations or extreme weights can make higher-order terms important.
- The derivation is conditional on the finite parent population and the declared merger-host weighting. It does not introduce a missing-galaxy population model.
- It does not replace the finite-validation experiment and is not Paper 2: its target is the downstream H0 likelihood perturbation caused by catalogue-inclusion-weight errors.
- The asymptotic high-H0 likelihood tail identified in the separate oracle audit remains a distinct identifiability issue.
- This note is a proposed analytical contribution, not an empirical result or a theorem about real dark-siren data.
