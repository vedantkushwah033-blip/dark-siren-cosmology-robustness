# Paper 3 literature scan and novelty-risk alert

**Prepared:** 2026-12-05  
**Scope:** Bayesian hierarchical modelling of missing galaxy populations in dark-siren cosmology.

## Immediate scope / novelty alert

The broad idea "use a Bayesian hierarchical model to reconstruct or infer missing galaxies for dark-siren cosmology" is already substantially represented in recent literature. Paper 3 cannot claim novelty at that level. The research question must be narrowed to a demonstrably unresolved inferential or computational issue, and the full methods of the papers below must be compared before any novelty statement.

## Closest prior work located

1. **Tagliazucchi, Gair, Barbieri & Moresco (2026), "Enhancing dark siren cosmology via Gaussian process reconstruction of incomplete galaxy catalogs," Physical Review D 114, 083523, DOI 10.1103/vmzf-1wxq.** The authors describe a nonparametric GP model for the line-of-sight galaxy redshift distribution, fitted to an incomplete catalogue through a hierarchical Bayesian likelihood that accounts for survey selection. Their mock analyses report improved H0 precision relative to homogeneous completion. This is a direct overlap with a broad Bayesian missing-galaxy-population proposal. APS article: https://doi.org/10.1103/vmzf-1wxq

2. **Leyde, Baker & Enzi (2026), "Cosmic cartography. Part II. Completing galaxy catalogs for gravitational-wave cosmology," JCAP 01 (2026) 013, DOI 10.1088/1475-7516/2026/01/013.** This work reconstructs the underlying galaxy field while respecting large-scale spatial correlations and infers the true magnitude distribution alongside the spatial distribution. It is another direct overlap with hierarchical missing-population reconstruction. Article: https://doi.org/10.1088/1475-7516/2026/01/013 ; preprint: https://arxiv.org/abs/2507.12171

3. **Gray, Williams & Papadopoulos (2026), "Expanding the scope of dark siren cosmology: Inferring the population properties of gravitational wave-hosting galaxies," arXiv:2609.04991.** The authors move to a sampled redshift prior and jointly infer host-galaxy weighting/population properties alongside GW population and cosmological parameters. This creates overlap risk for any proposed joint Bayesian inference of host population and H0. Preprint: https://arxiv.org/abs/2609.04991

4. **Borghi, Moresco, Tagliazucchi & Cuomo (2026), "Echoes from the dark: Galaxy catalog incompleteness in standard siren cosmology," A&A 706, A199, DOI 10.1051/0004-6361/202557354.** This presents a self-consistent framework for catalogue incompleteness and host weighting in a standard-siren pipeline, with simulated O5-like analyses. It is important baseline work for completeness and host-weighting assumptions. Article: https://doi.org/10.1051/0004-6361/202557354

5. **Dalang & Baker (2024), "The clustering of dark sirens' invisible host galaxies," JCAP 02 (2024) 024.** This work already uses spatial clustering information to improve completion of missing hosts over homogeneous or multiplicative completion. It is essential background for any spatially structured missing-population model. Article: https://doi.org/10.1088/1475-7516/2024/02/024

## Potentially narrower research direction

The current Paper 3 prototype derives an exact marginal likelihood for one shared latent missing-galaxy Poisson point-process realization under a simplified uniform-with-replacement host assignment. It expands event assignments by set partitions, so multiple GW events may share the same missing host, while the random total-catalogue denominator is integrated exactly.

This is a candidate mathematical distinction, **not yet a novelty claim**. The literature above must be checked at the equation and implementation level to establish whether equivalent shared-realization marginalization is already present in GP/field-reconstruction or standard-siren pipelines.

A potentially useful extension is weighted host assignment. If a galaxy has host weight w(z), the total host normalization is random:
W = W_obs + sum_j w(Z_j).
The exact marginalization may be represented with a Laplace transform of W^{-K} and the PPP Laplace functional. This could generalize the set-partition likelihood to mass- or rate-weighted hosts. It is a research derivation to validate, not a result already implemented.

## Required next literature work

- Read full methods and appendices of all five papers, not abstracts alone.
- Compare their latent population representation, catalogue likelihood, selection normalization, host weights, and whether the same missing catalogue is shared across GW events.
- Inspect the public implementations where available and reproduce a minimal published baseline.
- Search specifically for PPP/Cox-process formulations, factorial moment expansions, shared latent point-process marginalization, and Laplace-functional methods in standard-siren inference.
- Only then formulate a narrow contribution and write a defensible novelty statement.

## Current conclusion

**Novelty status: unresolved / high overlap risk.** The general subject is timely and scientifically relevant, but broad Bayesian reconstruction of missing galaxies is not new. The exact shared-latent PPP derivation is the current candidate distinction and must be compared directly with the existing literature before it can be presented as novel.
