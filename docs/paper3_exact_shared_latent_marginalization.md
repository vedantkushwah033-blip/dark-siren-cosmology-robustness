# Paper 3 exact shared-latent missing-galaxy marginalization

**Status:** new exact likelihood derivation and synthetic validation pilot.  
**Scope:** Paper 3 only. This is Bayesian generative modelling of the latent missing galaxy population, not Paper 1 host reconstruction or Paper 2 finite-validation uncertainty.

## 1. Generative model

Let the observed catalogue be \(C_{\rm obs}=\{z_i\}_{i=1}^{n_o}\). Conditional on completeness parameters \(\eta=(\eta_0,\eta_1)\), missing galaxies form one Poisson point process (PPP) on redshift with intensity

\[
\lambda_m(z\mid\eta)=\Lambda p(z)\{1-c(z\mid\eta)\},\qquad
\mu(\eta)=\int\lambda_m(z\mid\eta)\,dz.
\]

Write its random realization as \(M=\{Z_1,\ldots,Z_N\}\), with \(N\sim\mathrm{Poisson}(\mu)\). The full parent catalogue is \(C_{\rm obs}\cup M\). Conditional on that one shared catalogue, each of \(K\) GW events independently chooses a host uniformly with replacement from its \(n_o+N\) galaxies. Event \(k\) contributes a distance likelihood \(\ell_k(z;H_0)\).

This uniform-host assumption is intentionally simple and is not asserted to be the final astrophysical host prior.

## 2. Exact shared-catalogue likelihood

For each event define the observed-catalogue contribution

\[
A_k=\sum_{i=1}^{n_o}\ell_k(z_i;H_0).
\]

For a nonempty subset/block \(B\subseteq\{1,\ldots,K\}\), define

\[
J_B(\eta,H_0)=\int \lambda_m(z\mid\eta)
\prod_{k\in B}\ell_k(z;H_0)\,dz.
\]

Conditional on a particular missing catalogue \(M\), the joint event likelihood is

\[
L(D_{\rm GW}\mid M,C_{\rm obs},H_0)
=\frac{\prod_{k=1}^{K}\left[A_k+\sum_{j=1}^{N}\ell_k(Z_j;H_0)\right]}
{(n_o+N)^K}.
\]

Expand the numerator by selecting a subset \(S\) of events whose assigned hosts are missing. The events in \(S\) can share missing hosts. Their equality pattern is a set partition \(\pi\in\mathcal P(S)\): each block \(B\in\pi\) represents one distinct missing galaxy hosting all events in that block. The Poisson factorial-moment identity gives

\[
\mathbb E_M\left[
\frac{\prod_k(A_k+\sum_{j=1}^N\ell_k(Z_j))}
{(n_o+N)^K}
\right]
=
\sum_{S\subseteq[K]}
\left(\prod_{k\notin S}A_k\right)
\sum_{\pi\in\mathcal P(S)}
C_{|\pi|}(\mu,n_o,K)
\prod_{B\in\pi}J_B,
\]

where

\[
C_r(\mu,n_o,K)=
\mathbb E_{Q\sim\mathrm{Poisson}(\mu)}
\left[(n_o+r+Q)^{-K}\right].
\]

**Important coefficient detail:** there is no extra \(\mu^r\) in \(C_r\), because each \(J_B\) already contains one PPP intensity integral. This was checked while implementing the identity and is covered by a regression test.

The result is an exact marginal likelihood over the *single shared PPP realization* for the stated model. It includes repeated-host assignments through non-singleton partition blocks. It differs from multiplying per-event likelihoods formed from the expected missing intensity, which discards this shared-catalogue dependence and the exact random denominator.

The posterior is

\[
p(H_0,\eta\mid D_{\rm GW},C_{\rm obs})
\propto p(H_0)p(\eta)
\,p(C_{\rm obs}\mid\eta)
\,L_{\rm shared}(D_{\rm GW}\mid C_{\rm obs},H_0,\eta).
\]

The catalogue likelihood in the pilot is a binned PPP likelihood.

## 3. Numerical implementation

Script: scripts/run_paper3_exact_shared_latent_ppp.py.

- Enumerates all subsets of events and all set partitions of each subset.
- Evaluates \(J_B\) by redshift-grid quadrature.
- Evaluates \(C_r\) by a Poisson expectation sum.
- Compares exact shared-PPP marginalization with the earlier independent expected-intensity approximation.
- Runs a direct Monte Carlo check by drawing missing PPP catalogues and averaging the conditional joint likelihood.
- Saves replicate summaries, full simulated parent-galaxy rows, event rows, posterior grids and a run manifest.

For \(K=4\), the sum over all event subsets and partitions has \(\sum_{s=0}^K {K\choose s}B_s=B_{K+1}=52\) partition terms per parameter point. This is intentionally small enough for a first exact benchmark. The combinatorics grow rapidly with event count; scalable recursions, truncation bounds or latent-variable samplers are future work.

## 4. Validation requirements

The workflow must establish:
1. Bell-number partition counts.
2. Correct PPP denominator coefficient, with no spurious \(\mu^r\).
3. Positive finite exact likelihoods.
4. Agreement between the analytic exact likelihood and direct Monte Carlo integration over shared missing catalogues within Monte Carlo error.
5. Reproducibility from fixed seeds.
6. Repeated-host support in the simulation.

The MC comparison is the key independent numerical check. A posterior simulation result should not be interpreted scientifically unless that check passes.

## 5. Scope and limitations

- Synthetic low-redshift redshift-only model; no real GW or survey observations.
- Uniform host probability over the full parent galaxy population.
- Fixed parent PPP rate and known parent redshift shape.
- No sky positions, luminosity/stellar-mass marks, peculiar velocities, redshift errors, or detector selection.
- Finite grid and pilot-scale simulation counts.
- The exactness claim applies only to the stated shared-PPP/uniform-host generative model.
- No novelty claim is made before literature review.

## 6. Next steps

1. Verify the MC identity test in CI and inspect the z-score.
2. Run repeated-simulation calibration for the exact and approximate likelihoods.
3. Study event-count scaling and a dynamic-programming implementation.
4. Replace uniform host assignment with a scientifically motivated host-rate weighting, retaining a mathematically valid shared-population marginalization.
5. Infer the parent population rate and redshift-distribution parameters jointly; study identifiability and prior sensitivity.
6. Add sky-position and galaxy marks only after the redshift-only model is validated.
7. Conduct a targeted literature review before claiming methodological novelty.
