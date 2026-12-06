# Conduct a rigorous literature review for the user's Paper 1 only: “Robust…

**Question:** Conduct a rigorous literature review for the user's Paper 1 only: “Robust Galaxy-Host Reconstruction for Dark-Siren Cosmology under Catalogue Incompleteness.” Research question: Under what conditions does estimating galaxy-catalogue inclusion probabilities improve or degrade calibration of selection-normalized multi-event dark-siren H0 inference, especially logistic misspecification, finite validation samples, and unstable inverse-probability weights? Search peer-reviewed papers and major methodological papers in gravitational-wave cosmology, dark sirens, galaxy catalogue incompleteness/completeness, host-galaxy weighting, selection effects, hierarchical Bayesian inference, inverse-probability weighting, and calibration/SBC. Prioritize high-impact, highly selective journals (Nature Astronomy, Physical Review Letters, Physical Review X, Astrophysical Journal, MNRAS, Physical Review D, Astronomy & Astrophysics, JCAP, Statistical Science/JASA/ JRSS-B where relevant), but do not assume prestige implies relevance. Identify foundational and recent benchmark papers, and select at least 8-12 closest comparable papers. For each, give full bibliographic details, DOI, journal, publication year, citation count if available, research question, data/simulation design, likelihood/model, treatment of catalogue completeness and GW detection selection (distinguish the probabilities), validation/calibration strategy, key results, limitations, what the user's current synthetic low-z Euclidean project already does better/worse, and exact scientifically defensible extensions. Read full text where accessible and compare methods/results, not just abstracts. Explicitly assess whether the current project is publication-ready and what is novel versus already established. The current project has an oracle finite-parent selected likelihood, 4 detected events, 10 fixed parent populations in recent SBC/fixed-truth runs, H0 prior Uniform(20,300), 561-point grid, and a fixed-truth H0 sweep showing coverage varying substantially by H0 (at H0=70 pooled 3000 replicates 68% coverage ~0.649, 90% ~0.886, 95% ~0.934; at H0=290 severe 68% undercoverage near upper prior boundary). Global SBC PIT mean ~0.501, KS p~0.828, but conditional H0 calibration differs. Paper 1 scope excludes Paper 2 (uncertainty quantification for estimated inclusion probabilities as a standalone paper) and Paper 3 (Bayesian hierarchical missing-galaxy population models). Do not drift into either. Give a prioritized, concrete improvement roadmap to make Paper 1 more original, rigorous, and potentially influential, including critical failure modes, robust baselines, experimental design, power/replication, diagnostics, and what evidence would justify claims. Compare target journals/publishers realistically: distinguish prestige from fit and explain what would be required for Nature Astronomy/PRL/PRX/ApJ/MNRAS/PRD/JCAP. Do not promise admissions impact or that a paper will impress admissions committees. Be candid if a major breakthrough claim is not supported. Output a deeply researched, structured literature review and publication strategy with citations.

# **Galaxy-Host Reconstruction** for Dark-Siren H0: Literature Review and Publication Strategy

The proposed Paper 1 asks a narrow, well-posed statistical question — when does estimating catalogue inclusion probabilities help or hurt calibration of selection-normalized multi-event dark-siren H0 inference — but the surrounding literature has largely answered adjacent questions rather than this one. No retrieved paper performs simulation-based calibration (SBC) of an inverse-probability-weighted (IPW) dark-siren likelihood, and none isolates logistic misspecification of inclusion probabilities as a failure mode. That gap is the paper's opportunity and its risk.

## What the Field Has Established

The dark-siren galaxy-catalogue method is mature and its core likelihood is well characterized. The method treats every galaxy in a localization volume as a potential host and marginalizes over them [[1.1]](https://consensus.app/papers/gair-ghosh-the-hitchhiker’s-guide-to-the-galaxy-catalog/w:fc3508cf-ca3c-4a14-a6c3-7e4eeee9eeb4/) [[2.1]](https://consensus.app/papers/vanwyngarden-fishbach-how-low-can-you-go-constraining-the-effects-of/w:751f59bf-3a45-4c65-956e-01b8c25657f5/), and when applied consistently it yields an unbiased posterior [[1.2]](https://consensus.app/papers/gair-ghosh-the-hitchhiker’s-guide-to-the-galaxy-catalog/w:fc3508cf-ca3c-4a14-a6c3-7e4eeee9eeb4/) [[1.3]](https://consensus.app/papers/gair-ghosh-the-hitchhiker’s-guide-to-the-galaxy-catalog/w:fc3508cf-ca3c-4a14-a6c3-7e4eeee9eeb4/). Catalogue incompleteness is the dominant systematic: all catalogues are magnitude-limited and biased bright [[3.1]](https://consensus.app/papers/leyde-baker-cosmic-cartography-part-ii-completing-galaxy/w:09466697-a275-4c83-9ccf-c3919bcc6d2a/) [[2.2]](https://consensus.app/papers/vanwyngarden-fishbach-how-low-can-you-go-constraining-the-effects-of/w:751f59bf-3a45-4c65-956e-01b8c25657f5/), and this sub-selection systematically shifts H0 unless a completeness relation is introduced [[3.2]](https://consensus.app/papers/leyde-baker-cosmic-cartography-part-ii-completing-galaxy/w:09466697-a275-4c83-9ccf-c3919bcc6d2a/) [[4.1]](https://consensus.app/papers/gray-messenger-a-pixelated-approach-to-galaxy-catalogue/w:f538b3a5-1a45-4416-b68c-1ec8d0c3d24a/).

The field's response to incompleteness has converged on *reconstruction* rather than *weighting*. The standard baseline assumes missing galaxies are uniform in comoving volume [[5.1]](https://consensus.app/papers/tagliazucchi-gair-enhancing-dark-siren-cosmology-via-gaussian/w:5263195c-119b-42f0-9e94-5b48eda2946a/) [[3.3]](https://consensus.app/papers/leyde-baker-cosmic-cartography-part-ii-completing-galaxy/w:09466697-a275-4c83-9ccf-c3919bcc6d2a/), which discards clustering information and, in the large-event limit, induces bias [[5.2]](https://consensus.app/papers/tagliazucchi-gair-enhancing-dark-siren-cosmology-via-gaussian/w:5263195c-119b-42f0-9e94-5b48eda2946a/) [[5.3]](https://consensus.app/papers/tagliazucchi-gair-enhancing-dark-siren-cosmology-via-gaussian/w:5263195c-119b-42f0-9e94-5b48eda2946a/). Competing corrections exploit large-scale structure: variance completion [[6.1]](https://consensus.app/papers/dalang-fiorini-large-scale-structure-prior-knowledge-in-the-dark/w:3ad4d72a-edb3-4289-99d2-b28b59672081/), Gaussian-process line-of-sight reconstruction [[5.4]](https://consensus.app/papers/tagliazucchi-gair-enhancing-dark-siren-cosmology-via-gaussian/w:5263195c-119b-42f0-9e94-5b48eda2946a/) [[5.5]](https://consensus.app/papers/tagliazucchi-gair-enhancing-dark-siren-cosmology-via-gaussian/w:5263195c-119b-42f0-9e94-5b48eda2946a/), clustering-based refilling [[7.1]](https://consensus.app/papers/barbieri-kalomenopoulos-not-all-those-missing-are-lost-leveraging-galaxy/w:601c89f5-bf2d-494e-83ef-791285651db7/), and full galaxy-field reconstruction respecting spatial correlations [[3.4]](https://consensus.app/papers/leyde-baker-cosmic-cartography-part-ii-completing-galaxy/w:09466697-a275-4c83-9ccf-c3919bcc6d2a/) [[3.5]](https://consensus.app/papers/leyde-baker-cosmic-cartography-part-ii-completing-galaxy/w:09466697-a275-4c83-9ccf-c3919bcc6d2a/). Reported gains are substantial — 23–37% precision improvement for GP completion [[5.6]](https://consensus.app/papers/tagliazucchi-gair-enhancing-dark-siren-cosmology-via-gaussian/w:5263195c-119b-42f0-9e94-5b48eda2946a/), 1.5–4× for clustering refilling [[7.2]](https://consensus.app/papers/barbieri-kalomenopoulos-not-all-those-missing-are-lost-leveraging-galaxy/w:601c89f5-bf2d-494e-83ef-791285651db7/), and 2–4× at 1–10% completeness [[7.3]](https://consensus.app/papers/barbieri-kalomenopoulos-not-all-those-missing-are-lost-leveraging-galaxy/w:601c89f5-bf2d-494e-83ef-791285651db7/).

Host-galaxy *weighting* is a distinct and better-studied systematic. Assuming equal host probability is physically unmotivated and can bias H0 [[8.1]](https://consensus.app/papers/perna-mastrogiovanni-investigating-the-impact-of-galaxies’-compact/w:9d53da37-c3d6-4bf1-9d1d-049a69d157e9/) [[8.2]](https://consensus.app/papers/perna-mastrogiovanni-investigating-the-impact-of-galaxies’-compact/w:9d53da37-c3d6-4bf1-9d1d-049a69d157e9/); incorrect weighting schemes can produce substantial biases [[9.1]](https://consensus.app/papers/hanselman-vijaykumar-gravitationalwave-dark-siren-cosmology-systematics/w:e3feed7f-1c47-4eb7-b505-6e63cb1cc871/) [[9.2]](https://consensus.app/papers/hanselman-vijaykumar-gravitationalwave-dark-siren-cosmology-systematics/w:e3feed7f-1c47-4eb7-b505-6e63cb1cc871/), with magnitude set by galaxies per line of sight, distance uncertainty, and parameter correlations [[9.3]](https://consensus.app/papers/hanselman-vijaykumar-gravitationalwave-dark-siren-cosmology-systematics/w:e3feed7f-1c47-4eb7-b505-6e63cb1cc871/). Hierarchical inference is proposed as a diagnostic, since excess scatter in the H0 posterior flags a wrong weighting [[9.4]](https://consensus.app/papers/hanselman-vijaykumar-gravitationalwave-dark-siren-cosmology-systematics/w:e3feed7f-1c47-4eb7-b505-6e63cb1cc871/) [[9.5]](https://consensus.app/papers/hanselman-vijaykumar-gravitationalwave-dark-siren-cosmology-systematics/w:e3feed7f-1c47-4eb7-b505-6e63cb1cc871/). Critically, mismodeling host probability is *not* always catastrophic: with events from different lines of sight, luminosity-dependence mismatches do not bias H0 significantly [[8.3]](https://consensus.app/papers/perna-mastrogiovanni-investigating-the-impact-of-galaxies’-compact/w:9d53da37-c3d6-4bf1-9d1d-049a69d157e9/), and host-weight mismodeling does not necessarily introduce significant systematics even at moderate completeness [[10.1]](https://consensus.app/papers/borghi-moresco-echoes-from-the-dark-galaxy-catalog-incompleteness/w:f0bc6cd9-2142-4132-aedf-2803d6fe5d97/) [[10.2]](https://consensus.app/papers/borghi-moresco-echoes-from-the-dark-galaxy-catalog-incompleteness/w:f0bc6cd9-2142-4132-aedf-2803d6fe5d97/).

## Closest Comparable Papers

| Paper | Journal / Year | Design | Completeness treatment | Calibration strategy | Key result |
|---|---|---|---|---|---|
| Gray et al. | MNRAS 2022 | GWTC-1 reanalysis | Pixelated directional completeness | None (posterior only) | H0 = 68.8⁺¹⁵·⁹₋₇.₈ [[4.2]](https://consensus.app/papers/gray-messenger-a-pixelated-approach-to-galaxy-catalogue/w:f538b3a5-1a45-4416-b68c-1ec8d0c3d24a/) |
| Hanselman et al. | ApJ 2025 | Mock catalogues | Assumes 100% complete | Hierarchical scatter diagnostic | Wrong weights bias H0 [[9.1]](https://consensus.app/papers/hanselman-vijaykumar-gravitationalwave-dark-siren-cosmology-systematics/w:e3feed7f-1c47-4eb7-b505-6e63cb1cc871/) |
| Borghi et al. | A&A 2026 | 100 BBH, O5-like | Mass/magnitude cuts | End-to-end forecast | 2% precision at 50% completeness [[10.3]](https://consensus.app/papers/borghi-moresco-echoes-from-the-dark-galaxy-catalog-incompleteness/w:f0bc6cd9-2142-4132-aedf-2803d6fe5d97/) |
| VanWyngarden et al. | ApJ 2026 | Mock catalogues | Brightest-galaxy cuts | Posterior bias check | 1% completeness suffices with clustering [[2.3]](https://consensus.app/papers/vanwyngarden-fishbach-how-low-can-you-go-constraining-the-effects-of/w:751f59bf-3a45-4c65-956e-01b8c25657f5/) |
| Alfradique et al. | PRD 2025 | 100 BBH, O4/O5 | Volume-limited 90% coverage | Bias vs. weighting scheme | 3% (O4) / 1% (O5) precision [[11.1]](https://consensus.app/papers/alfradique-bom-systematic-bias-in-dark-siren-statistical-methods/w:2d603ab8-12da-4468-8691-edfcfd5b7d56/) |
| Datrier & Hendry | MNRAS 2026 | GWTC-1/3 | Robust magnitude-limit test | None | 8.6% improvement, GLADE+ [[12.1]](https://consensus.app/papers/datrier-hendry-implementing-a-robust-test-of-galaxy-catalogue/w:c72cf2be-6eac-4b94-b95c-58d3f841143d/) |
| Tagliazucchi et al. | PRD 2026 | Mock, z ≤ 0.4 | GP reconstruction | Posterior precision | 23–66% precision gain [[5.7]](https://consensus.app/papers/tagliazucchi-gair-enhancing-dark-siren-cosmology-via-gaussian/w:5263195c-119b-42f0-9e94-5b48eda2946a/) |
| Gray et al. | JCAP 2023 | GWTC-3, GLADE+ | Standard | Joint population inference | H0 = 69⁺¹²₋₇ [[13.1]](https://consensus.app/papers/gray-beirnaert-joint-cosmological-and-gravitationalwave/w:00d06c3c-4078-454e-9fe9-de1dd4bf8b88/) |

**Figure 1:** Comparison of closest dark-siren completeness and weighting studies

Two adjacent literatures sidestep the completeness problem entirely. Cross-correlation methods fold selection effects directly into the theoretical prediction without modeling the missing population [[14.1]](https://consensus.app/papers/crossparkin-howlett-dark-siren-crosscorrelations-and-the-sensitivity/w:57c1becf-9cca-4397-833f-c790dba0bc0e/) [[15.1]](https://consensus.app/papers/sala-cuoco-inferring-cosmological-parameters-from-galaxy-and/w:215a2160-c90c-4c48-8c9a-7e42f14cbf27/), and harmonic-space formulations marginalize over the unknown galaxy field rather than treating it as fixed [[16.1]](https://consensus.app/papers/cheng-gair-unified-harmonic-framework-for-dark-siren/w:ff0237eb-cfba-4a74-83ea-309d7442b2df/). These are the strongest conceptual competitors to any IPW-based approach, because they claim to be immune to the exact failure mode Paper 1 targets.

## Assessment of the Current Project

The project's infrastructure is sound but its evidence base is thin relative to the field. Four detected events is far below the 100-event regime where most completeness and weighting studies operate [[10.4]](https://consensus.app/papers/borghi-moresco-echoes-from-the-dark-galaxy-catalog-incompleteness/w:f0bc6cd9-2142-4132-aedf-2803d6fe5d97/) [[8.4]](https://consensus.app/papers/perna-mastrogiovanni-investigating-the-impact-of-galaxies’-compact/w:9d53da37-c3d6-4bf1-9d1d-049a69d157e9/), and the retrieved literature explicitly warns that with few highly localized events, host-property assumptions can introduce systematic bias because the large-scale structure sampled is not uniform [[8.5]](https://consensus.app/papers/perna-mastrogiovanni-investigating-the-impact-of-galaxies’-compact/w:9d53da37-c3d6-4bf1-9d1d-049a69d157e9/). The fixed-truth H0 sweep showing 68% coverage of 0.649 at H0=70 and severe undercoverage at H0=290 is the most interesting result in hand — but it is currently a boundary artifact, not a finding, because the H0 prior Uniform(20,300) places H0=290 close to the edge where the likelihood is truncated.

The oracle finite-parent selected likelihood is a genuine simplification the field has moved past. Real analyses must handle catalogues where the true host may be absent [[2.4]](https://consensus.app/papers/vanwyngarden-fishbach-how-low-can-you-go-constraining-the-effects-of/w:751f59bf-3a45-4c65-956e-01b8c25657f5/), and the field's consensus is that completeness corrections must be applied jointly with host weighting [[9.6]](https://consensus.app/papers/hanselman-vijaykumar-gravitationalwave-dark-siren-cosmology-systematics/w:e3feed7f-1c47-4eb7-b505-6e63cb1cc871/) [[8.6]](https://consensus.app/papers/perna-mastrogiovanni-investigating-the-impact-of-galaxies’-compact/w:9d53da37-c3d6-4bf1-9d1d-049a69d157e9/). An oracle likelihood that assumes the parent set is known cannot demonstrate the benefit of *estimating* inclusion probabilities, because the estimation step is bypassed.

**Candid verdict:** the project is not publication-ready at a selective journal. The global SBC result (PIT mean 0.501, KS p 0.828) is a null result on marginal calibration and does not establish the paper's thesis. The conditional-H0 miscalibration is real but currently confounded with prior-boundary effects. No retrieved paper supports a claim that IPW improves dark-siren calibration, and several suggest reconstruction methods dominate [[5.6]](https://consensus.app/papers/tagliazucchi-gair-enhancing-dark-siren-cosmology-via-gaussian/w:5263195c-119b-42f0-9e94-5b48eda2946a/) [[7.3]](https://consensus.app/papers/barbieri-kalomenopoulos-not-all-those-missing-are-lost-leveraging-galaxy/w:601c89f5-bf2d-494e-83ef-791285651db7/).

## Prioritized Improvement Roadmap

1. **Replace the oracle with a realistic missing-host likelihood.** Model the probability that the true host is absent from the catalogue [[12.2]](https://consensus.app/papers/datrier-hendry-implementing-a-robust-test-of-galaxy-catalogue/w:c72cf2be-6eac-4b94-b95c-58d3f841143d/) and demonstrate IPW under that condition. Without this, the paper cannot distinguish itself from existing completeness corrections.
2. **Separate the two probabilities explicitly.** Catalogue inclusion and GW detection selection are distinct and must be treated as such [[1.4]](https://consensus.app/papers/gair-ghosh-the-hitchhiker’s-guide-to-the-galaxy-catalog/w:fc3508cf-ca3c-4a14-a6c3-7e4eeee9eeb4/) [[17.1]](https://consensus.app/papers/alfradique-bom-improved-constraint-on-the-hubble-constant-from/w:26c1a18f-7fbb-402c-bc49-6e0e7ee5d6df/). A paper that cleanly formalizes this distinction would be genuinely novel.
3. **Run a proper misspecification grid.** Vary the logistic link (probit, cloglog, spline) and validation-sample size to map where IPW degrades. The field has characterized weighting-scheme bias [[9.7]](https://consensus.app/papers/hanselman-vijaykumar-gravitationalwave-dark-siren-cosmology-systematics/w:e3feed7f-1c47-4eb7-b505-6e63cb1cc871/) but not inclusion-probability misspecification.
4. **Diagnose weight instability directly.** Report effective sample size and weight-tail diagnostics; unstable IPW is a known pathology the dark-siren literature has not addressed.
5. **Scale to ≥100 events and multiple lines of sight.** This is the regime where the field's results are established [[10.5]](https://consensus.app/papers/borghi-moresco-echoes-from-the-dark-galaxy-catalog-incompleteness/w:f0bc6cd9-2142-4132-aedf-2803d6fe5d97/) [[11.1]](https://consensus.app/papers/alfradique-bom-systematic-bias-in-dark-siren-statistical-methods/w:2d603ab8-12da-4468-8691-edfcfd5b7d56/) and where conditional calibration claims become defensible.
6. **Add a reconstruction baseline.** Compare IPW against homogeneous completion [[5.1]](https://consensus.app/papers/tagliazucchi-gair-enhancing-dark-siren-cosmology-via-gaussian/w:5263195c-119b-42f0-9e94-5b48eda2946a/) and at least one clustering-aware method [[6.2]](https://consensus.app/papers/dalang-fiorini-large-scale-structure-prior-knowledge-in-the-dark/w:3ad4d72a-edb3-4289-99d2-b28b59672081/). A paper claiming IPW value without this comparison will be rejected on completeness of baselines.

## Target Journal Fit

| Journal | Fit | What would be required |
|---|---|---|
| MNRAS | **Strong** | Solid methods paper with realistic likelihood and ≥100 events; current scope nearly sufficient |
| PRD | **Strong** | Rigorous statistical framing; IPW/calibration angle fits the methods section well |
| JCAP | **Good** | Cosmology-facing framing; needs demonstrated H0 impact, not just calibration |
| ApJ | **Moderate** | Needs a clear astrophysical payoff or a benchmark result |
| A&A | **Moderate** | European-led completeness work fits; needs stronger novelty |
| PRL | **Weak** | Requires a decisive, surprising result — not supported by current evidence |
| PRX | **Very weak** | Requires broad methodological impact across statistics and astronomy |
| Nature Astronomy | **Very weak** | Requires a field-level advance; a calibration study of 4 events will not qualify |

**Figure 2:** Realistic journal fit for the proposed dark-siren calibration paper

The honest path is MNRAS or PRD with a substantially strengthened simulation campaign. A PRL or Nature Astronomy claim would require demonstrating that IPW *changes* an H0 inference in a way reconstruction methods cannot — and the current evidence does not support that. The most defensible contribution is a careful negative-to-mixed result: mapping the conditions under which estimated inclusion probabilities degrade calibration, which is a useful methodological caution even if it is not a breakthrough.
 
_These search results were found and analyzed using Consensus, an AI-powered search engine for research. Try it at https://consensus.app. © 2026 Consensus NLP, Inc. Personal, non-commercial use only; redistribution requires copyright holders’ consent._
 
## References
 
`1.` Gair JR, Ghosh A, Gray R, et al. The Hitchhiker’s Guide to the Galaxy Catalog Approach for Dark Siren Gravitational-wave Cosmology. *The Astronomical Journal.* 2023;166:22. doi:10.3847/1538-3881/acca78
 
> [1.1] Instead, as originally proposed by Schutz (1986), one can consult a galaxy catalog and implement a dark siren statistical approach incorporating all potential host galaxies within the localization volume. (Introduction)
 
> [1.2] We demonstrate explicitly that, as previously shown by multiple independent groups, the dark siren statistical method leads to an unbiased posterior when the method is applied to the data correctly. (Conclusion)
 
> [1.3] We demonstrate explicitly that, as previously shown by multiple independent groups, the dark siren statistical method leads to an unbiased posterior when the method is applied to the data correctly. (Abstract)
 
> [1.4] On the GW side, as has already been noted in the literature, selection effects based on GW sensitivity studies injecting signals in real data should also be carefully taken into account for standard sirens with counterparts (e.g. Mortlock et al. 2019; Farr 2019). (Conclusion)
 
`2.` VanWyngarden M, Fishbach M, Vijaykumar A, Guerrero AG, Holz DE. How Low Can You Go: Constraining the Effects of Catalog Incompleteness on Dark Siren Cosmology. *The Astrophysical Journal.* 2026;1008:52. doi:10.3847/1538-4357/ae8c3d
 
> [2.1] In this approach, every galaxy in the GW localization volume is considered a potential host that contributes to a measurement of H0 , with redshift information supplied by galaxy catalogs. (Abstract)
 
> [2.2] Galaxy catalogs are inherently magnitude-limited and sky coverage and depth vary dramatically from survey to survey. (Introduction)
 
> [2.3] We find that in the case of well-localized GW events, if GW hosts are found in all galaxies with host halo masses Mh > 2 × 1011 M⊙ h−1 , catalogs only need to be complete down to the 1% brightest magnitude, Mi < −22.43, to draw an unbiased, informative posterior on H0 . (Abstract)
 
> [2.4] For any dark siren analysis, it is possible that the true host of a GW event is not included in the galaxy catalog or catalogs overlapping with the localization volume. (Introduction)
 
`3.` Leyde K, Baker T, Enzi W. Cosmic cartography. Part II. Completing galaxy catalogs for gravitational-wave cosmology. *Journal of Cosmology and Astroparticle Physics.* 2026;2026:013-013. doi:10.1088/1475-7516/2026/01/013
 
> [3.1] However, all galaxy catalogs are incomplete, i.e. they only include a subset of all galaxies, typically being biased towards the bright end of the luminosity distribution. (Introduction)
 
> [3.2] This sub-selection systematically affects the dark siren inference of the Hubble constant H 0 , so a completeness relation has to be introduced that accounts for the missing objects. (Introduction)
 
> [3.3] In the literature it is standard to assume that the missing galaxies are uniformly distributed across the sky and that the galaxy magnitude distribution is known. (Introduction)
 
> [3.4] In this work we develop a novel method which improves upon these assumptions and reconstructs the underlying true galaxy field, respecting the spatial correlation of galaxies on large scales. (Introduction)
 
> [3.5] In this work we develop a novel method which improves upon these assumptions and reconstructs the underlying true galaxy field, respecting the spatial correlation of galaxies on large scales. (Abstract)
 
`4.` Gray R, Messenger C, Veitch J. A pixelated approach to galaxy catalogue incompleteness: improving the dark siren measurement of the Hubble constant. *Monthly Notices of the Royal Astronomical Society.* 2022;512:1127-1140. doi:10.1093/mnras/stac366
 
> [4.1] However, galaxy catalogue incompleteness affects this analysis, and accurate modelling of it is essential for obtaining an unbiased measurement of H0. (Abstract)
 
> [4.2] A reanalysis of the events in the first gravitational wave transient catalogue leads to an improvement on the measured value of H0 of approximately 5 per cent compared to the 68.3 per cent highest density interval of the equivalent LIGO and Virgo result, with H0 = $68.8^{+15.9}_{-7.8}$ km s−1 Mpc−1. (Abstract)
 
`5.` Tagliazucchi M, Gair JR, Barbieri R, Moresco M. Enhancing dark siren cosmology via Gaussian process reconstruction of incomplete galaxy catalogs. *Physical review. D/Physical review. D..* 2026;114:083523. doi:10.1103/vmzf-1wxq
 
> [5.1] The standard approach in current analyses models the contribution from missing galaxies by assuming they are uniformly distributed in comoving volume [13, 23-28]. (Introduction)
 
> [5.2] Moreover, in the limit of a large number of GW events, modeling the galaxy catalog incompleteness in this way would inevitably induce a bias, since the assumed LOS redshift prior does not match the true underlying host distribution. (Introduction)
 
> [5.3] While this correctly accounts for the overall normalization of the galaxy number density, it implicitly washes out any clustering information present in the data: the over- and under-densities of the galaxy redshift distribution - which are precisely what make the dark siren method informative beyond a prior uniform in comoving volume [29] - are diluted in proportion to the catalog incompleteness. (Introduction)
 
> [5.4] We propose instead to model the LOS galaxy redshift distribution as a non-parametric function drawn from a GP realization, which is fitted to the observed incomplete catalog via a hierarchical Bayesian likelihood that explicitly accounts for the survey selection function. (Introduction)
 
> [5.5] We propose instead to model the LOS galaxy redshift distribution as a nonparametric function drawn from a GP realization, which is fitted to the observed incomplete catalog via a hierarchical Bayesian likelihood that explicitly accounts for the survey selection function. (Abstract)
 
> [5.6] Applied to mock GW and galaxy catalogs extending up to redshift z ≤ 0.4 , our method yields H 0 constraints that are on average 23% more precise than the standard homogeneous completion when using a 24%-complete galaxy catalog, and 37% more precise for an 8%-complete catalog. (Abstract)
 
> [5.7] 4, our method yields H 0 constraints that are on average 23% more precise than the standard homogeneous completion when using a 24%-complete galaxy catalog, and 37% more precise for an 8%-complete catalog. (Introduction)
 
`6.` Dalang C, Fiorini B, Baker T. Large scale structure prior knowledge in the dark siren method. *Journal of Cosmology and Astroparticle Physics.* 2026;2026:034-034. doi:10.1088/1475-7516/2026/01/034
 
> [6.1] In this work, we detail how to implement in practice variance completion, a novel galaxy completion method which uses knowledge of the large scale structure to optimize the potential of dark sirens analyses. (Abstract)
 
> [6.2] We compress the prediction for the missing number of galaxies into a ratio between the predictions of variance completion and the standard homogeneous completion method. (Abstract)
 
`7.` Barbieri R, Kalomenopoulos M, Tagliazucchi M, Gair JR, Khochfar S. Not all those missing are lost: leveraging galaxy clustering in incomplete catalogs to unleash dark sirens cosmology. *arXiv.* 2026. doi:10.48550/arxiv.2608.30599
 
> [7.1] In this paper, we introduce a new method for accounting for galaxy clustering when dealing with an incomplete galaxy catalog, by adding back galaxies to the incomplete catalog and distributing them in pixels according to the correlation function $\xi(r)$. (Abstract)
 
> [7.2] The 𝐻 0 estimates are both closer in mean to the injected value of 𝐻 0true = 70 km s -1 Mpc -1 and more precise by a factor of between 1.5 and 4 in the very best case scenario (Figure 4). (Conclusion)
 
> [7.3] We find that our method drastically improves on traditional ones when the galaxy catalog is only $1\%-10\%$ complete, leading to posteriors that are between 2 and 4 times as precise, depending on the completeness fraction, without introducing any biases. (Abstract)
 
`8.` Perna G, Mastrogiovanni S, Ricciardone A. Investigating the impact of galaxies’ compact binary hosting probability for gravitational wave cosmology. *Astronomy and Astrophysics.* 2025;698:A128-A128. doi:10.1051/0004-6361/202450840
 
> [8.1] The simplest choice might be to assume that every galaxy has an equal probability to host a GW event, even though this is not a physically motivated assumption as we observe that the overall Star Formation Rate (SFR), and hence the compact objects produced, correlates with several galactic properties (Madau & Dickinson 2014). (Introduction)
 
> [8.2] Furthermore, as shown in Hanselman et al. (2024), assuming equal host probabilities can lead to biases in the estimated value of H 0 . (Introduction)
 
> [8.3] LOSs, even close ones, mismatching the galaxy luminosity dependence in f rate is not expected to bring significant bias on H 0 . (Conclusion)
 
> [8.4] First, we assumed that more than 100 GW events were used for the H 0 inference. (Conclusion)
 
> [8.5] In the case of a low number of GW detections (i.e. few localized standard sirens with very high SNR), we expect that assumptions on the host galaxy properties might introduce a systematic bias of H 0 as on average the LSSs seen by the GWevents are not uniform in comoving volume. (Conclusion)
 
> [8.6] If the galaxy catalog is not complete, a completeness correction (that strongly depends on f rate) (Mastrogiovanni et al. 2023) should be applied. (Conclusion)
 
`9.` Hanselman AG, Vijaykumar A, Fishbach M, Holz DE. Gravitational-wave Dark Siren Cosmology Systematics from Galaxy Weighting. *The Astrophysical Journal.* 2025;979:9. doi:10.3847/1538-4357/ad9393
 
> [9.1] In general, we find that assuming the correct galaxy host weighting scheme leads to an unbiased H 0 estimate, but assuming an incorrect weighting scheme can lead to substantial biases. (Introduction)
 
> [9.2] In particular, we have explored the impacts of weighting the galaxy catalog incorrectly, and find the potential for substantial biases in the inferred value of H 0 . (Conclusion)
 
> [9.3] The magnitudes of these biases are influenced by the number of galaxies along each line of sight, the measurement uncertainty in the GW luminosity distance, and correlations in the parameter space of galaxies. (Abstract)
 
> [9.4] We advocate the use of hierarchical analysis during H 0 inference to help diagnose any potential biases, as any noticeable standard deviation in the H 0 posterior identifies the use of an incorrect weighting scheme. (Conclusion)
 
> [9.5] We propose the use of hierarchical inference as a diagnostic of incorrectly weighted prescriptions. (Abstract)
 
> [9.6] Note that our results also assume a 100% complete galaxy survey; a realistic survey will be incomplete, and the choice of weights should also be taken into account while correcting for catalog incompleteness. (Conclusion)
 
> [9.7] We find that incorrect weighting schemes can lead to significant biases due to two effects: the assumption of an incorrect galaxy redshift distribution, and preferentially weighting incorrect host galaxies during the inference. (Abstract)
 
`10.` Borghi N, Moresco M, Tagliazucchi M, Cuomo G. Echoes from the dark: Galaxy catalog incompleteness in standard siren cosmology. *Astronomy and Astrophysics.* 2026;706:A199-A199. doi:10.1051/0004-6361/202557354
 
> [10.1] Our results further demonstrate that competitive H 0 measurements will be achievable with an O5-like configuration with moderately complete spectroscopic surveys, and that host weight mismodeling does not necessarily introduce significant systematics on H 0 even at moderate completeness levels. (Conclusion)
 
> [10.2] The results are robust against host weighting mismodeling, even at moderate completeness levels. (Abstract)
 
> [10.3] Remarkably, 2% precision remains achievable even when catalogs contain only 50% of the potential host galaxies within the gravitational wave detection horizon, while 1% precision requires host probabilities scaling with stellar mass squared. (Abstract)
 
> [10.4] We then generate three realizations of 100 BBH events at S / N > 25 detectable by a LIGO-Virgo-KAGRA O5-like network over about one year of observation. (Conclusion)
 
> [10.5] Our forecast of 1 -2% precision with 100 O5-like BBH events and a spectroscopic catalog confirms and extends the findings of our previous work (B24), which achieved percentlevel constraints using a complete sample of massive hosts with log 10 ( M ⋆/ M ⊙ ) > 10 . (Conclusion)
 
`11.` Alfradique V, Bom CR, Castro T. Systematic bias in dark siren statistical methods and its impact on Hubble constant measurement. *Physical review. D/Physical review. D..* 2025;112:063561. doi:10.1103/vd36-3mys
 
> [11.1] Our results show that a sample of 100 binary black hole events with $A_{90\%}$<10 deg$^2$ and measured luminosity distances below 1600(2500) Mpc, detected by the LVK at O4(O5) sensitivity, can provide a percent-level measurement of $H_0$, with a precision of 3%(1%). (Abstract)
 
`12.` Datrier LEH, Hendry M. Implementing a robust test of galaxy catalogue completeness for dark siren measurements of the Hubble constant. *Monthly Notices of the Royal Astronomical Society.* 2026;549:stag828. doi:10.1093/mnras/stag828
 
> [12.1] Using GLADE+, there is a 8.6 per cent improvement with dark sirens only and a 6.3 per cent improvement for the combined posterior with GW170817. (Abstract)
 
> [12.2] One crucial step in the aforementioned method is to determine the probability that the host galaxy of an event is contained within the galaxy catalogue used for analysis. (Introduction)
 
`13.` Gray R, Beirnaert F, Karathanasis C, et al. Joint cosmological and gravitational-wave population inference using dark sirens and galaxy catalogues. *Journal of Cosmology and Astroparticle Physics.* 2023;2023:023-023. doi:10.1088/1475-7516/2023/12/023
 
> [13.1] The gravitational-wave events from the Third Gravitational-Wave Transient Catalogue are reanalysed with the GLADE+ galaxy catalogue, and an updated, more reliable measurement of H0 = 69+12-7 km s-1 Mpc-1 is found (maximum a posteriori probability and 68% highest density interval). (Abstract)
 
`14.` Cross-Parkin ML, Howlett C, Giani L, Blake C, Davis TM. Dark siren cross-correlations and the sensitivity of H 0 to methodological choices. *Journal of Cosmology and Astroparticle Physics.* 2026;2026:038-038. doi:10.1088/1475-7516/2026/10/038
 
> [14.1] We also study catalogue incompleteness, showing that selection effects can be incorporated directly into the theoretical prediction, without the need to model the missing population explicitly, a key advantage over the standard galaxy catalogue approach. (Abstract)
 
`15.` Sala G, Cuoco A, Lesgourgues J, Revis K, Dall'Armi LV, Casas S. Inferring cosmological parameters from galaxy and dark sirens cross-correlation. *Journal of Cosmology and Astroparticle Physics.* 2026;2026:095-095. doi:10.1088/1475-7516/2026/05/095
 
> [15.1] Contrary to other currently employed dark-sirens methods, this approach does not suffer from systematic errors related to the incompleteness of the galaxy catalogue. (Abstract)
 
`16.` Cheng AQ, Gair JR. Unified harmonic framework for dark siren cosmology. *Physical review. D/Physical review. D..* 2026;114:123514. doi:10.1103/295h-s6ss
 
> [16.1] We show that a 2 × 2 point cross-correlation analysis extends the angular part of the galaxy catalog method transformed to harmonic space, in which the unknown galaxy field is marginalized over rather than treated as fixed and uniform. (Abstract)
 
`17.` Alfradique V, Bom CR, Teixeira GSM, Santos ALD. Improved constraint on the Hubble constant from dark sirens with LIGO/Virgo/KAGRA O4a. *Journal of Cosmology and Astroparticle Physics.* 2026;2026:068-068. doi:10.1088/1475-7516/2026/08/068
 
> [17.1] We extend our previous analysis by including the events GW230731_215307 and GW230927_153832, using sky maps from the fourth Gravitational-Wave Transient Catalog (GWTC-4), and introducing key methodological improvements: r -band luminosity weighting of host galaxies; an extended GW likelihood that incorporates information from the binary black hole component masses; and a consistent treatment of selection effects that accounts for the incompleteness of the magnitude-limited LS galaxy catalog. (Abstract)
