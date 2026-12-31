# Paper 1 Final Completion and Contribution Assessment

Date: 2026-12-29. Scope: finite-catalogue uncertainty in dark-siren `H0` inference. This report completes the requested prior-art, small-catalogue bias, clustered-variance, real-data feasibility, review and contribution reassessment. All new work is preserved in this final package. Old Paper 1 files were not modified. Paths beginning `code/`, `results/` or `fulltexts/` refer to `research_materials/code/`, `research_materials/results/` and `research_materials/fulltexts/` here.

## 0. Mission map

**Original research question.** For a finite parent galaxy catalogue with incomplete inclusion, what uncertainty does the realised catalogue add to dark-siren `H0` inference, how does it depend on catalogue size and event count, and do standard design-based uncertainty estimators remain reliable under realistic catalogue sampling designs?

**Work already completed before the finalisation pass.** Independent implementation of the weighted score-root estimator; scaling experiments (`N_p` and `n_e`); Bernoulli, stratified and clustered design comparisons; initial synthetic stress tests; catalogue-versus-event variance analysis; an independent numerical reproduction; and a first prior-art and originality audit. These are preserved under `finite-catalogue-research/` and were not repeated unnecessarily.

**New work completed in this mission.** Full-text inspection of the closest 2026 prior art; a higher-replicate small-catalogue scan and parent-allocation counter-test; a higher-replicate cluster variance recheck at `m=2,4,8`; full failure accounting for those runs; real catalogue access probes; and the six-question contribution assessment. No new estimator, theorem or observational validation emerged.

**Reading guide.** Sections 1–2 give the decision and prior art. Sections 3–4 give new numerical evidence. Sections 5–6 cover data access and review. Section 7 gives the explicit derivation boundary and contribution assessment. Sections 8–9 give deliverables and blockers.

## 1. Final decision

**NO-GO** for Paper 1 as the proposed statistical-methodology manuscript. The existing NO-GO is retained. New evidence strengthens two parts of the assessment: the direct prior art has now been read in full, and the old `N_p=400` small-catalogue bias is shown to be strongly dependent on the parent-bin allocation scheme. Neither change supplies the missing novelty, general theory, validated cluster estimator or observational validation.

## 2. Prior-art full-text access and findings

Full texts downloaded and inspected in this mission are in `fulltexts/` with extracted text and hashes recorded in `results/preflight_key_hashes.txt` and the bibliography ledger `results/bibliography_verification.csv`.

### 2.1 Kalomenopoulos et al. (2026) — most direct prior art

Reference: Kalomenopoulos, Barbieri, Khochfar, Gair & McGibbon, MNRAS 552(1), stag1662 (2026), DOI `10.1093/mnras/stag1662`, arXiv:2511.12334v2, CC BY 4.0. Full text inspected.

Findings:
- Uses high-resolution cosmological simulations with clustering and magnitude-cut incompleteness.
- Performs multiple catalogue realizations and explicitly compares "New GWs, New Catalogues", "New GWs, Fixed Catalogues" and "Fixed GWs, Fixed Catalogues".
- Default `N_real=15`; studies completeness levels `25%, 50%, 75%, 100%` and convergence with event/realization count.
- Reports that clustering improves constraints and that incomplete clustered catalogues can rival complete ones; says posteriors converge with more realizations.
- Does **not** derive a design-based thinning-noise variance decomposition or the Paper 1 event-only/catalogue-variance crossing formula. The specific linearised estimator is not simply reproduced there, but the broad claim that catalogue realization effects matter is anticipated.

### 2.2 CHIMERA / Borghi et al. (2026)

Reference: Borghi, Moresco, Tagliazucchi & Cuomo, A&A 706, A199 (2026), DOI `10.1051/0004-6361/202557354`, arXiv:2509.18243v2. Full text inspected.

Findings:
- Presents a self-consistent framework for galaxy-catalog incompleteness and host weighting in CHIMERA.
- Uses homogeneous completion and pixel/redshift-bin completeness modelling; studies precision degradation following a sigmoid trend and host-weighting effects with 100 O5-like BBH events.
- Does not provide the Paper 1 design-based finite-catalogue realization variance decomposition. It is strong prior art for "completeness and host weighting matter" and for host-weighting methodology.

### 2.3 VanWyngarden et al. (2026) — "How Low Can You Go"

Reference: VanWyngarden, Fishbach, Vijaykumar, Guerrero & Holz, ApJ 1008, 52 (2026), DOI `10.3847/1538-4357/ae8c3d`, arXiv:2511.04786v1. Full text inspected.

Findings:
- Uses mock catalogues with and without clustering to study catalogue incompleteness.
- Finds that with well-localized GW events and hosts in halos above a mass threshold, catalogues only need to be complete down to the brightest ~1% magnitude; this is caused by clustering of fainter galaxies around brighter/more massive galaxies.
- Without clustering, or with large localization volumes, bright-only catalogues bias `H0`.
- This is direct prior art for clustering and completeness effects; it does not derive the design-based thinning-noise decomposition or crossing formula.

### 2.4 Other full texts and remaining access gaps

Full texts downloaded (and relevant sections inspected, not necessarily every line):
- Gair et al. (2023), AJ 166, 22, arXiv:2212.08694.
- Fishbach et al. (2019), ApJL 871, L13, arXiv:1807.05667.
- Gray, Messenger & Veitch (2022), MNRAS 512, 1127–1140, arXiv:2111.04629.
- Essick & Farr (2022), arXiv:2204.00461.
- Ma & Wang (2020), JASA 115, 1851–1860, arXiv:1810.11397.

Still metadata/abstract/search-excerpt only, not full-text inspected: Farr (2019), Farr et al. (2019), Gray et al. (2020), Golomb & Talbot (2023), Essick (2023), Palmese et al. (2020), Datrier et al. (2026, MNRAS stag828), Des Y6/GWTC-4 (2026), Barbieri et al. (2026, MNRAS stag2358), Leyde et al. (2026), the 2025 dark-siren systematics papers, and classical survey-statistics books/papers (HT, Isaki–Fuller, Binder, Demnati–Rao, Rao–Wu). No full-text claim is made for these. Saegusa & Wellner (2013) was located and downloaded as a full text (relevant sections inspected), but it is two-phase weighted-likelihood background rather than Paper 1 prior art.

## 3. Small-catalogue nonlinear bias

The old Stage IV result at `N_p=400` was `H*` bias `-0.8087` with `R=300` (MCSE about `0.087`). New higher-replicate scan (`code/paper1_smallN.py`, `R=1000`, fixed-quota parent bins, `pi=0.4`, `K=32`) gives:

| N_p | bias fixed quota | MCSE | mean occupied bins | P(empty bin) | N_p × Var(H*) |
|---:|---:|---:|---:|---:|---:|
| 160 | +0.637 | 0.100 | 29.49 | 0.0784 | 1594 |
| 240 | −1.045 | 0.073 | 31.24 | 0.0237 | 1279 |
| 320 | +0.030 | 0.058 | 31.80 | 0.0062 | 1070 |
| 400 | −0.644 | 0.049 | 31.93 | 0.0022 | 975 |
| 480 | +0.009 | 0.045 | 31.99 | 0.00025 | 961 |
| 600 | −0.566 | 0.043 | 32.00 | 3.1e-5 | 1088 |
| 800 | +0.022 | 0.035 | 32.00 | 0 | 961 |
| 1600 | −0.041 | 0.025 | 32.00 | 0 | 979 |

The old `N_p=400` negative bias replicates under the same fixed-quota scheme (`-0.803 ± 0.078` in a separate `R=400` run). However, the bias oscillates with `N mod K`: when `N` is a multiple of 32, the bias is near zero except at the smallest `N`; when `N mod 32` is 16 or 24, the fixed-quota scheme puts extra galaxies in the low-redshift bins and the bias is negative. The new parent-allocation test (`code/paper1_parent_allocation.py`, `R=400`) compares fixed quotas with multinomial random parent bins:

| N_p | fixed-quota bias | multinomial bias | multinomial MCSE |
|---:|---:|---:|---:|
| 160 | +0.510 | +0.810 | 0.194 |
| 240 | −0.950 | +0.297 | 0.147 |
| 320 | +0.120 | −0.064 | 0.129 |
| 400 | −0.803 | +0.230 | 0.099 |
| 480 | +0.107 | +0.056 | 0.091 |
| 600 | −0.482 | −0.001 | 0.084 |

Conclusion: the large negative `N_p=400` bias is partly a parent-allocation/histogram-occupancy artifact, not a robust intrinsic nonlinearity at `N=400`. A smaller positive bias remains at very small `N` (`160–240`) under multinomial allocation, consistent with empty-bin effects, but it is not a clean `1/N` nonlinear-bias law. The original claim of a robust `N=400` small-catalogue bias is therefore **not supported as stated**. This removes an earlier argument for a dedicated nonlinear-bias section; it does not create a new contribution.

## 4. Clustered-design variance estimators

Existing Stage V (`m=4`, `R=200`, `B=60`, `N_p=512`, `pi=0.5`, `n_e=500`) found:

| method | coverage | variance ratio | bias of `H_hat` |
|---|---:|---:|---:|
| diagonal Bernoulli | 0.775 | 0.124 | +0.505 |
| whole-block (estimated `phi`) | 0.900 | 0.503 | +0.505 |
| whole-block oracle `phi` | 0.890 | 0.437 | +0.505 |
| cluster jackknife | 0.925 | 0.916 | +0.505 |
| cluster bootstrap FPC | 0.940 | 0.750 | +0.505 |
| cluster bootstrap raw | 0.965 | 1.499 | +0.505 |

Raw bootstrap overstates variance by about 50% and gets 0.965 coverage; FPC bootstrap understates by 25% and gets 0.940. Jackknife is closest (variance 8% low) but still below nominal. Whole-block linearisation understates by about half; diagonal ignores clustering by ~8x. There is no reliable estimator among these methods at `R=200`.

Higher-replicate recheck (`code/paper1_cluster_recheck.py`) was run with fresh seeds for `m=4` at `R=600`, and for `m=2`/`m=8` at `R=300`; results are in `results/paper1_cluster_recheck.csv` and summarized here:

| m | method | coverage (R) | variance ratio | bias of `H_hat` | empirical variance |
|---:|---|---:|---:|---:|---:|
| 4 | diagonal | 0.770 (600) | 0.124 | +0.523 | 11.27 |
| 4 | whole-block | 0.903 (600) | 0.502 | +0.523 | 11.27 |
| 4 | whole-block oracle `phi` | 0.887 (600) | 0.440 | +0.523 | 11.27 |
| 4 | cluster jackknife | 0.937 (600) | 0.969 | +0.523 | 11.27 |
| 4 | cluster bootstrap FPC | 0.942 (600) | 0.778 | +0.523 | 11.27 |
| 4 | cluster bootstrap raw | 0.972 (600) | 1.555 | +0.523 | 11.27 |
| 2 | diagonal | 0.837 (300) | 0.236 | +0.545 | 11.39 |
| 2 | whole-block | 0.903 (300) | 0.479 | +0.545 | 11.39 |
| 2 | cluster jackknife | 0.933 (300) | 0.892 | +0.545 | 11.39 |
| 2 | cluster bootstrap FPC | 0.937 (300) | 0.744 | +0.545 | 11.39 |
| 2 | cluster bootstrap raw | 0.983 (300) | 1.488 | +0.545 | 11.39 |
| 8 | diagonal | 0.737 (300) | 0.065 | +0.527 | 10.65 |
| 8 | whole-block | 0.903 (300) | 0.530 | +0.527 | 10.65 |
| 8 | cluster jackknife | 0.947 (300) | 1.092 | +0.527 | 10.65 |
| 8 | cluster bootstrap FPC | 0.937 (300) | 0.823 | +0.527 | 10.65 |
| 8 | cluster bootstrap raw | 0.983 (300) | 1.646 | +0.527 | 10.65 |

The higher-replicate run qualifies the old Stage V picture slightly: at `m=4`, `R=600`, jackknife variance ratio is `0.969` and coverage `0.937`, closer than the old `R=200` estimate `0.916`/`0.925`. But jackknife is not stable in `m`: at `m=2` it understates variance (`0.892`), at `m=8` it overstates (`1.092`), with coverage `0.933` and `0.947`. Whole-block stays near half the variance; diagonal collapses with `m`; bootstrap FPC stays around `0.74–0.82`; raw bootstrap overstates by `1.49–1.65`. The bias is about `+0.52` in all cases. Therefore no estimator is validated across cluster sizes, even though jackknife is the best of the tested set at `m=4`.

The higher-replicate run confirms the qualitative Stage V finding: the diagonal and whole-block estimators remain badly calibrated; jackknife and bootstrap remain close but not exactly nominal; no method is validated across `m`. This is a negative methodological result, not a new estimator.

## 5. Real astronomical data access and observational-validation blocker

**What is accessible.** SDSS SkyServer DR18 SQL endpoint returned HTTP 200 and real galaxy rows for a sky box (RA 180–181, Dec 0–1). The response is JSON; the top-500 output is saved at `fulltexts/sdss_test.csv`. Thus a real optical galaxy catalogue can be queried.

**What is blocked.**
- GWOSC v2 catalogue/event probes returned HTTP 404/HTML for several endpoints; the exact working event API was not resolved.
- GLADE+ public ASCII is about 6 GB (`http://elysium.elte.hu/~dalyag/GLADE+.txt`); VizieR TAP and direct CDS endpoints timed out or returned 404. The GLADE+ table itself is documented (VizieR `VII/291/gladep`, ~23M galaxies).
- More importantly, no processed GW event selection, sky-map, distance-posterior, host-association or catalogue-selection pipeline was available. A real SDSS table alone cannot validate dark-siren `H0` inference.

**Precise reason observational validation is impossible here:** the workspace lacks a complete, reproducible GW-event/catalogue likelihood pipeline and the event/sky-map data products needed to connect real galaxies to real dark-siren measurements. The SDSS check establishes catalogue access only; it is **not** observational validation. No result in this report claims real-data validation of the estimator.

## 6. Independent review

No independent human statistical or mathematical review was obtained. AI computation, code checks and comparison against old outputs are not human review. The required independent-review item remains unresolved and is documented as a blocker.

## 7. Reassessment of the six original contribution questions

**Q1. Is the mathematical contribution genuinely new?**
No. The full-text prior art now confirms that multiple catalogue realizations, completeness and clustering effects are studied directly (Kalomenopoulos et al. 2026; Borghi et al. 2026; VanWyngarden et al. 2026). The linearisation, influence function, variance decomposition and cluster replication methods are standard survey statistics. The specific Paper 1 variance decomposition/crossing formula was not found verbatim in the inspected papers, but it is a direct application of established theory, not a new theorem.

**Q2. Does the method solve a practical problem?**
Not demonstrated. Under ideal independent Bernoulli thinning the design intervals work in synthetic tests; under clustered selection and realistic misspecification they fail; no real GW+catalogue analysis was performed.

**Q3. Is it more than a routine application of established survey-sampling theory?**
No. The useful part is an independent numerical verification and applied scaling/crossing evidence for this particular dark-siren estimator; that is incremental.

**Q4. Does it work beyond independent Bernoulli inclusion?**
No. Stage V and the higher-replicate recheck show that diagonal, whole-block, jackknife and bootstrap all have finite-sample problems; whole-block understates variance by about half, and no method is validated across `m`. Stage VI (spatial tiles, magnitude misspecification, photo-z, combined misspecification) degrades further.

**Q5. Are uncertainty estimates and intervals reliable?**
Only conditionally in the simplest synthetic regime. The new small-`N` result adds a caution: the apparent `N_p=400` bias is allocation-dependent, so even the synthetic nonlinear-bias evidence is less robust than previously stated. The ideal-design interval coverage remains 0.93–0.97, but that is not a general guarantee.

**Q6. Is the contribution sufficient for a serious statistical methodology journal?**
No. There is no new statistical method, no new theorem, no reliable non-Bernoulli estimator, no observational validation, and the main broad claims are anticipated by existing dark-siren simulation and completeness work. A narrow applied cautionary note might be possible only after real-data validation and a clearer negative-result framing; that is not the existing Paper 1.

## 7A. Mathematical derivation, proof boundary and failure accounting

Let `psi_i(H; pi_hat)` be the contribution of catalogue unit `i` to the weighted score, and let `A = E[∂_H psi]` be the non-singular slope at the limiting root `H*`. A first-order expansion of the estimating equation gives

```
H_hat - H* = -A^{-1} [ event_score_mean + catalogue_score_mean + validation_score_mean ] + R_n,
```

where `R_n` is the nonlinear remainder. In the ideal independent-thinning design, the event term has variance of order `1/n_e` and the catalogue thinning term has variance of order `1/N_p`. Equating the two leading terms gives a crossover `n_e^*(N_p) = c(pi, design) N_p` when bin occupancy is stable. This is the Paper 1 crossing relation. It is a first-order approximation, not an exact finite-sample identity.

The mission asked for a second-order expansion and remainder bound where justified. A general second-order remainder theorem is **not established**. The reasons are explicit: the score root is nonlinear in the empirical bin weights; the bin occupancy changes discretely with `N_p`; and the fixed-quota and multinomial parent-allocation schemes produce different occupancy distributions. The numerical scan shows that the old `N_p=400` negative bias is strongly allocation-dependent (about `-0.80` under fixed quotas and `+0.23` under multinomial allocation). The honest conclusion is therefore a validated first-order empirical approximation and a documented failure boundary, not a proved nonlinear-bias law.

**Failure accounting.** In the main cluster comparison and the higher-replicate recheck, primary fits, delete-one-cluster fits and bootstrap resamples all converged: failure rate `0.000` in every cell. In Stage VI, no fit failed across the reported synthetic cells. These zero observed failures do not prove that failure is impossible; they mean conditional and unconditional summaries coincide in these runs. Rare boundary, empty-bin or separation failures remain possible in other designs.

## 8. New deliverables

- `code/paper1_smallN.py`; `results/paper1_smallN_summary.csv`, `results/paper1_smallN_meta.json`, `results/paper1_smallN_stdout.txt`
- `code/paper1_parent_allocation.py`; `results/paper1_parent_allocation.csv`, `results/paper1_parent_allocation_meta.json`, `results/paper1_parent_allocation_stdout.txt`
- `code/paper1_cluster_recheck.py`; `results/paper1_cluster_recheck.csv`, `results/paper1_cluster_recheck_meta.json`, `results/paper1_cluster_recheck_stdout.txt`
- `fulltexts/` new PDFs/extracted texts for CHIMERA and VanWyngarden 2026, plus earlier prior-art full texts.
- `results/bibliography_verification.csv`, `results/claim_to_evidence_ledger.csv`

## 9. Contribution assessment and remaining external dependencies

**Contribution classification.** The variance decomposition, influence function, crossing calculation, cluster jackknife and bootstrap are standard applications of survey-sampling and estimating-equation theory. The dark-siren application is specific, but the broad claim that catalogue realisation and completeness matter is already present in Kalomenopoulos et al. (2026), CHIMERA/Borghi et al. (2026), VanWyngarden et al. (2026) and Dalang & Baker (2024). The new numerical findings are negative or qualifying: the `N_p=400` bias is partly an allocation artifact, and no tested cluster variance estimator is reliable across `m`. They do not create a new theorem or a validated correction.

**Remaining external dependencies.** (1) Independent human statistical review. (2) A complete real GW-event, sky-map, distance-posterior, host-association and catalogue-selection pipeline. (3) Full-text inspection of the remaining secondary references. (4) A validated clustered-design variance estimator and, if pursued, a rigorous second-order nonlinear-bias analysis.

**Final decision: NO-GO** for Paper 1 as the proposed statistical-methodology manuscript. A narrow applied cautionary note is conceivable only after real-data validation and external review, and it would be a different, smaller paper.
