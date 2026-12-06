# Paper 3 literature-gap and mathematical audit

**Date:** 2026-12-06  
**Branch:** `research/paper3-bayesian-missing-galaxies-20261205`  
**Scope:** Paper 3 only — shared latent missing-galaxy population and Bayesian marginalisation.  
**Status:** targeted literature audit and analytical extension; not a novelty certification.

## Executive finding

The broad claim “Bayesian hierarchical modelling of missing galaxies for dark-siren cosmology” is not novel. By December 2026, the literature already includes (i) nonparametric Gaussian-process reconstruction of incomplete line-of-sight galaxy distributions, (ii) spatially correlated 3D galaxy-field completion with inferred magnitude distributions, and (iii) joint inference of cosmology and host-galaxy population properties under catalogue incompleteness.

The potentially differentiating mathematical object in this repository is narrower: an exact marginal likelihood for **one shared latent Poisson point-process realisation** used by multiple GW events, with the random total-catalogue denominator retained and repeated event-to-host assignments represented by set partitions. This is a candidate methodological contribution, not yet established as novel. It requires a systematic prior-art and code comparison before any novelty statement.

The current implementation is an exact benchmark only for its explicitly stated redshift-only, uniform-host, fixed-parent-rate model. It is not a complete dark-siren likelihood and must not be presented as competitive with end-to-end observational pipelines.

## Prior-art map

### 1. Gaussian-process reconstruction of incomplete line-of-sight catalogues

Tagliazucchi, Gair, Barbieri & Moresco, *Enhancing dark siren cosmology via Gaussian process reconstruction of incomplete galaxy catalogs*, Phys. Rev. D 114, 083523 (2026), DOI: 10.1103/vmzf-1wxq; arXiv:2608.24992.

The paper reconstructs the line-of-sight galaxy redshift distribution using a nonparametric GP fitted with a hierarchical likelihood that accounts for survey selection. It reports tighter constraints than homogeneous completion on its mock configurations. Importantly for Paper 3, the authors explicitly identify a fully Bayesian treatment that jointly infers the galaxy-redshift distribution and H0 while marginalising over GP realisations as future work, citing computational difficulty. This creates a direct conceptual overlap with Paper 3's aspiration to propagate latent missing-population uncertainty into cosmology. Paper 3 must therefore explain what its exact shared-PPP marginalisation contributes beyond replacing a GP latent field with a PPP latent point process; it cannot claim to be the first joint treatment of incompleteness and cosmology.

### 2. Spatially correlated 3D galaxy-field completion

Leyde, Baker & Enzi, *Cosmic cartography. Part II. Completing galaxy catalogs for gravitational-wave cosmology*, JCAP 01 (2026) 013, DOI: 10.1088/1475-7516/2026/01/013; arXiv:2507.12171.

This work reconstructs a spatially correlated 3D galaxy field and the true galaxy magnitude distribution, improving on assumptions of uniform sky distribution and known magnitude distribution. It validates against Millennium-based simulations and provides the LIGHT implementation. A redshift-only PPP with a known parent redshift shape and no angular clustering is much narrower. Any comparison must acknowledge this difference rather than imply the PPP model is more realistic.

### 3. Catalogue incompleteness and host-weighting effects in CHIMERA

Borghi et al., *Echoes from the dark: Galaxy catalog incompleteness in standard siren cosmology*, A&A 706, A199 (2026), DOI: 10.1051/0004-6361/202557354; arXiv:2509.18243.

This work presents a self-consistent framework for catalogue incompleteness and host weighting in CHIMERA, with joint cosmological and astrophysical population constraints and simulated BBH populations. It is a necessary comparator for host-weighting assumptions and selection-aware inference. Paper 3's uniform host assignment is only a pedagogical baseline, not an alternative to this physical modelling.

### 4. Joint inference of host-galaxy population properties

Gray, Williams & Papadopoulos, *Expanding the scope of dark siren cosmology: Inferring the population properties of gravitational wave-hosting galaxies*, arXiv:2609.04991.

This work uses a sampled redshift prior and jointly infers parameters describing GW-hosting galaxy populations alongside GW population and cosmological parameters, including a subset of GWTC-5 analyses. It directly weakens any broad novelty claim about jointly inferring host-population properties and cosmology. The narrower shared-PPP marginalisation identity still needs to be compared carefully against its sampled latent-redshift and host-population construction.

### 5. Clustering of invisible hosts

Dalang & Baker (2024), *The clustering of dark sirens' invisible host galaxies*, JCAP 02 (2024) 024.

This is relevant prior art for the role of clustering among unobserved hosts. Paper 3's current independent PPP redshift process does not encode spatial clustering and should not be described as addressing this issue.

## Candidate mathematical distinction

For observed catalogue C_obs with n_o objects and a single shared missing PPP M, the current model uses

`L(D|M,C_obs,H0) = (n_o+N)^{-K} \prod_{k=1}^K [A_k+\sum_{j=1}^N \ell_k(Z_j;H_0)]`.

The expansion over event subsets and set partitions is a direct application of the multivariate Campbell–Mecke / factorial-moment identity. For a partition with r distinct missing hosts, the remaining PPP has an independent count Q~Poisson(mu), giving

`C_r(mu,n_o,K)=E[(n_o+r+Q)^{-K}]`.

The PPP intensity integral for each distinct missing host is already contained in each block integral J_B. Therefore no additional mu^r multiplier belongs in C_r. This is the key normalization point already guarded by the implementation's regression test.

### Independent integral representation for C_r

For integer K >= 1 and n_o+r > 0, use the Gamma identity

`x^{-K}=Gamma(K)^{-1} integral_0^infty t^{K-1} exp(-xt) dt`

and the Poisson probability-generating function to obtain

`C_r = Gamma(K)^{-1} integral_0^infty t^{K-1} exp[-(n_o+r)t + mu(exp(-t)-1)] dt`.

This gives an independent deterministic numerical route to validate the current Poisson-series implementation. It may also be more efficient when evaluating C_r for many r values at fixed (mu,n_o,K). It does **not** remove the Bell-number growth of the set-partition expansion. A robust implementation should compare (a) the current Poisson sum, (b) adaptive quadrature of this integral, and (c) direct Monte Carlo for a grid of parameter values, including small/large mu and edge cases. Handle n_o+r=0 separately; the integral representation above is not directly finite in that case for all K.

## Model and inference audit: unresolved limitations

1. **Host-rate model:** uniform host probabilities are unrealistic. Introduce positive galaxy marks/weights w(z,x) and derive the denominator as the random total weight over observed plus missing galaxies. Do not simply replace each likelihood term by a weight while retaining the unweighted denominator.
2. **GW selection:** the current event likelihood conditions on a fixed event count and has no detection-efficiency normalization. A selection-aware population likelihood must be derived consistently for the chosen conditioning convention (fixed detected count versus Poisson event-rate model).
3. **Parent rate:** Lambda is fixed. Infer it or establish sensitivity and identifiability with completeness parameters.
4. **Parent redshift shape:** p(z) is known and proportional to z^2. Test flexible alternatives and misspecification.
5. **Spatial structure:** no sky positions or clustering; the current PPP is not a Cox process or 3D reconstruction.
6. **Galaxy marks and redshift uncertainty:** no luminosity, stellar mass, photometric-redshift uncertainty, peculiar velocities or host-rate covariates.
7. **Numerical posterior:** current 13 x 7 x 7 parameter grid is coarse. Quantiles are obtained by interpolation over a discrete H0 marginal. Grid convergence, boundary mass, quadrature error and posterior normalization require explicit diagnostics.
8. **Simulation calibration:** four events per dataset and matched-model synthetic data are not enough to establish robustness. Add event-count scaling, independent DGPs and misspecification.
9. **Benchmark fairness:** the independent expected-intensity approximation is an internal ablation, not a literature benchmark. Reproduce comparator assumptions or label comparisons as conceptual only.
10. **Real-data applicability:** no real GW or galaxy survey data have been analysed.

## Registered next experiments

- Validate C_r using the independent Gamma-integral representation across a prespecified parameter grid.
- Test the exact likelihood against direct shared-PPP Monte Carlo over multiple K, mu, n_o and event-likelihood shapes, not only one parameter point.
- Diagnose posterior grid resolution and H0 boundary mass on fixed archived datasets before expanding the model.
- Derive and test a weighted-host shared-PPP likelihood with random total-weight normalization.
- Derive selection-aware inference under an explicit event-count convention.
- Run independent misspecified DGPs and report calibration/coverage with Monte Carlo uncertainty.
- Reproduce at least one published baseline under matched assumptions before making performance claims.

## Claims policy

Until these tasks are complete, use: “We derive and numerically validate an exact marginalisation identity for a shared latent PPP under a simplified uniform-host model.” Do not use: “first Bayesian hierarchical treatment,” “solves galaxy incompleteness,” “outperforms GP/LIGHT/CHIMERA,” or “validated on observational data.”

## References

- Tagliazucchi et al. (2026), DOI: 10.1103/vmzf-1wxq; arXiv:2608.24992.
- Leyde, Baker & Enzi (2026), DOI: 10.1088/1475-7516/2026/01/013; arXiv:2507.12171.
- Borghi et al. (2026), DOI: 10.1051/0004-6361/202557354; arXiv:2509.18243.
- Gray, Williams & Papadopoulos (2026), arXiv:2609.04991.
- Dalang & Baker (2024), JCAP 02 (2024) 024.
