# Paper 1 — Independent artifact and same-event parent-oracle audit

**Audit date:** 2026-12-05  
**Scope:** Paper 1 only — *Robust Galaxy-Host Reconstruction for Dark-Siren Cosmology under Catalogue Incompleteness*.  
**Data class:** Synthetic low-redshift Euclidean benchmark; no LVK/GWTC or observational data.  
**Branch:** `research/paper1-independent-artifact-audit-20261205`

## Executive result

Two existing GitHub Actions artifacts were downloaded and inspected. The 100-replicate fixed-truth experiment artifact was independently hash-checked (all 14,106 aggregate-manifest entries matched), its 600-cell ledger and summary were inspected, and a new same-event finite-parent oracle reconstruction was computed from its truth-only parent redshifts and observable GW distances.

The key Paper 1 finding is a **serious calibration warning**: on the exact same 100 event sets, a discrete full-parent oracle likelihood has 68% equal-tailed interval coverage of **54/100 = 0.54** (Wilson 95% interval 0.443–0.634). At the correctly specified γ=0 inclusion condition, estimated-IPW coverage is 0.51 for both validation sizes, while the same-event parent oracle is 0.54. Thus the low coverage is not explained solely by finite-validation estimation or inclusion-model misspecification. The oracle comparison is a discrete finite-parent mixture (no KDE), so it is a deliberately different, transparent benchmark; it must not be conflated with the production KDE arms.

This is a diagnostic, not proof that the selected-event likelihood is wrong. It does mean the paper cannot claim calibrated H0 inference from the current campaign.

## 1. GitHub artifacts inspected

### 100-replicate fixed-truth calibration campaign

- Workflow run: `44411667480`
- Job: `paired-fixed-truth-calibration`
- GitHub job conclusion: `success`
- Artifact ID: `14485703115`
- Artifact name: `h0-100rep-calibration-precision-py3.12`
- Size: 475,742,896 bytes
- GitHub artifact digest: `sha256:0d6141e8efda49aacba713f1be77548ae61002680461f8585c8d13cb96aad864`
- Artifact expiry reported by GitHub: 2027-02-16
- The artifact contains the full 600-cell planned ledger, per-replicate files, truth-only inputs, observable inputs, child audit reports, quadrature outputs, summaries, and manifests.

The independent orchestration audit inside the artifact reports:
- 600 planned cells and 600 child audits verified.
- 599 SUCCESS, 1 NON_EVALUABLE, 0 FAILED, 0 NOT_RUN.
- 300 nested-validation blocks and 200 paired-validation blocks checked.
- 14,106 aggregate-manifest entries verified.
- Aggregate summary metrics recomputed.
- Audit interpretation explicitly limited to arithmetic, pairing, nested design, and artifact integrity — **not calibration evidence**.

I independently recomputed SHA-256 for all 14,106 files listed in the aggregate manifest: **zero missing files and zero hash mismatches**. I also opened all 600 per-replicate `audit_report.json` files; all 600 report `status: PASS`.

### Full-parent fixed-count baseline

- Workflow run: `44417807075`
- Job: `full-parent-baseline`
- Job conclusion: `success`
- Artifact ID: `14479644393`
- Artifact name: `full-parent-fixed-count-h0-baseline-2000`
- Artifact size: 165,252 bytes
- All three entries in its aggregate manifest independently re-hashed with zero mismatches.

I independently recomputed all 2,000 replicate-level rows and matched the saved summary exactly: mean posterior-median bias +6.420 km s⁻¹ Mpc⁻¹, RMSE 19.581, 68% coverage 0.672 (Wilson 95%: 0.651–0.692), 90% coverage 0.884, and 95% coverage 0.943. It uses 10 fixed parent populations and 200 newly generated detected-event sets per parent. It is a separate repeated-sampling experiment, not the same 100 event sets analysed below.

## 2. 100-replicate estimated-inclusion results

The campaign has six γ-by-validation-size cells. All intervals below are empirical equal-tailed intervals; coverage uncertainty is material at n=99 or 100.

| γ | Validation n | Successful / planned | Mean median bias | RMSE | 68% coverage | 90% coverage | 95% coverage | Median minimum Kish ESS | Median max normalized weight |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| -1 | 100 | 99/100 | +2.020 | 17.455 | 0.545 | 0.727 | 0.798 | 19.70 | 0.155 |
| -1 | 500 | 100/100 | +2.255 | 17.215 | 0.510 | 0.740 | 0.780 | 60.89 | 0.078 |
| 0 | 100 | 100/100 | +6.428 | 19.930 | 0.510 | 0.790 | 0.860 | 13.91 | 0.198 |
| 0 | 500 | 100/100 | +6.768 | 19.843 | 0.510 | 0.770 | 0.850 | 42.41 | 0.095 |
| +1 | 100 | 100/100 | +10.396 | 21.587 | 0.560 | 0.820 | 0.880 | 13.30 | 0.162 |
| +1 | 500 | 100/100 | +11.114 | 22.071 | 0.540 | 0.720 | 0.880 | 34.53 | 0.091 |

The γ=0 condition is the correctly specified reference for the degree-one fitted inclusion model. Its 68% coverage is only 0.51 (Wilson 95%: 0.413–0.606) at both validation sizes. Increasing validation size raises the median minimum Kish ESS and reduces maximum normalized weight, but does not materially repair 68% coverage or the positive median bias in this campaign.

The single NON_EVALUABLE cell is `gm1_n100_r057`: its inclusion quadrature did not converge at orders 3, 5, 7, or 9. Its minimum catalogue Kish ESS was 8.40 and its maximum normalized weight was 0.316. The cell was correctly retained as NON_EVALUABLE rather than silently counted as a successful posterior result.

## 3. New same-event discrete full-parent oracle reconstruction

### Method

For each of the 100 replicate indices, I used:
- the truth-only full-parent redshift list (1,200 galaxies);
- the observable four-event distance list;
- the declared host/base weight \(b(z)=1+1.5(z-z_{\min})/(z_{\max}-z_{\min})\);
- the declared Gaussian distance model with \(\sigma=140\) Mpc;
- the one-sided detection threshold \(d_{\rm th}=250\) Mpc;
- a uniform H0 prior on [20, 300] km s\u207b\u00b9 Mpc\u207b\u00b9.

The discrete full-parent selected likelihood is proportional to

\[
L(H_0)=\prod_{j=1}^{4}
\frac{\sum_g b_g\,\mathcal N(d_j;cz_g/H_0,140^2)}
{\sum_g b_g\,\Phi((cz_g/H_0-250)/140)}.
\]

This is the exact finite-parent mixture for the declared toy model; it avoids KDE smoothing and uses no catalogue inclusion weights. The calculation was evaluated on a 561-point H0 grid. I also compared the 281- and 561-point median estimates: the maximum absolute median shift over the 100 replicates was 0.00797 km s\u207b\u00b9 Mpc\u207b\u00b9.

I checked that, within each replicate, the full-parent redshift coordinates and observed event distances are exactly shared across γ=-1, 0, +1 and validation sizes 100 and 500. This makes the oracle comparison paired on the same event data. The inclusion-probability and retention columns naturally differ across γ; only the underlying parent redshift coordinates are held fixed.

### Oracle results

| Quantity | Same-event parent oracle |
|---|---:|
| Replicates | 100 |
| Mean posterior-median bias | +7.048 km s\u207b\u00b9 Mpc\u207b\u00b9 |
| RMSE | 19.327 km s\u207b\u00b9 Mpc\u207b\u00b9 |
| 68% coverage | 0.540 (54/100) |
| 68% Wilson 95% interval | [0.443, 0.634] |
| 90% coverage | 0.830 (83/100) |
| 95% coverage | 0.910 (91/100) |
| Monte Carlo SE of mean median bias | 1.809 |

### Paired estimated-IPW versus parent-oracle median-bias contrasts

The difference is estimated-IPW bias minus same-event parent-oracle bias. Intervals are paired t 95% intervals.

| γ | Validation n | Paired n | Estimated bias | Oracle bias | Difference | 95% interval |
|---:|---:|---:|---:|---:|---:|---:|
| -1 | 100 | 99 | +2.020 | +6.925 | -4.905 | [-5.746, -4.064] |
| -1 | 500 | 100 | +2.255 | +7.048 | -4.793 | [-5.588, -3.999] |
| 0 | 100 | 100 | +6.428 | +7.048 | -0.620 | [-1.475, +0.234] |
| 0 | 500 | 100 | +6.768 | +7.048 | -0.280 | [-1.035, +0.475] |
| +1 | 100 | 100 | +10.396 | +7.048 | +3.348 | [+2.432, +4.264] |
| +1 | 500 | 100 | +11.114 | +7.048 | +4.066 | [+3.301, +4.831] |

At γ=0, the estimated-IPW versus oracle median-bias contrasts include zero at both validation sizes. The two methods also have similar 68% coverage (0.51 versus 0.54). Under γ=-1 and +1, the estimated-IPW bias shifts in opposite directions relative to the parent oracle, consistent with curvature misspecification effects in this design.

## 4. Interpretation for Paper 1

1. **The correctly specified inclusion reference still undercovers in the 100-replicate campaign.** At γ=0, estimated-IPW 68% coverage is 0.51, while the same-event discrete parent oracle is 0.54. This rules out a claim that finite validation or logistic misspecification alone explains the observed undercoverage.
2. **The parent-oracle result is an essential baseline.** The estimated-IPW arm is not being compared only against a theoretical ideal; it is compared against the exact finite parent mixture for the same four observed GW events.
3. **Validation n=500 improves weight concentration but not calibration in this run.** This separates a weight-stability improvement from downstream posterior calibration.
4. **Misspecification appears to move median bias directionally.** The γ=-1 and +1 contrasts are substantial and opposite in sign, whereas the γ=0 contrasts are small and statistically unresolved.
5. **Do not overstate cross-campaign consistency.** The separate 2,000-event full-parent baseline reports 68% coverage 0.672, while the same-event 100-replicate parent oracle gives 0.54. They use different parent/event realizations and campaign designs. The discrepancy needs a formal design and sampler reconciliation before a unified calibration claim.

## 5. Required next Paper 1 work

**Priority 1 — reconcile the two full-parent calibration campaigns.**
- Compare the parent-population generation and event-sampling algorithms in the 100-replicate workflow and the 2,000-event full-parent baseline.
- Confirm the selected-event conditioning, event-count treatment, parent host weights, H0 prior, numerical grid, and interval calculation are identical.
- Reproduce both results with one shared implementation and report parent-cluster uncertainty.

**Priority 2 — extend the same-event oracle comparison to the production KDE convention.**
- Reconstruct full-parent oracle KDE densities with exactly the production redshift grid, reflection, bandwidth, merger-weight placement, and selection-normalization implementation.
- Compare discrete-parent and KDE-parent oracles to isolate smoothing approximation from inclusion correction.

**Priority 3 — preserve the distinction between fixed-truth coverage and SBC.**
- This campaign is fixed-truth repeated-sampling coverage, not joint simulation-based calibration.
- Do not call it SBC or claim posterior calibration.

**Priority 4 — test whether weight diagnostics predict failures.**
- The NON_EVALUABLE cell combines low ESS, a large maximum normalized weight, and non-converged coefficient quadrature. This is one observed failure, not a validated diagnostic threshold.
- Use held-out design conditions and a predeclared prediction target before claiming diagnostic predictive value.

## 6. Reproducibility and limitations

- The original 475.7 MB raw experiment artifact remains on GitHub Actions under artifact ID `14485703115`; GitHub currently reports expiry on 2027-02-16. It is not permanently archived by this commit.
- The full-parent baseline artifact is under ID `14479644393`.
- The independent reanalysis implementation is saved as `scripts/audit_paper1_same_event_parent_oracle.py`. It accepts the downloaded 100-replicate ZIP and writes replicate-level oracle CSV, paired contrasts, summary JSON, and SHA-256 manifest.
- The same discrete-oracle calculation was executed in the analysis session on all 100 replicates at 281 and 561 H0 grid points. The committed script is a reproducibility implementation; it has not yet been run as a repository CI job.
- The artifact's own child auditors independently reconstructed the production shared-node likelihood and selection efficiencies. That verifies their arithmetic and artifact integrity, not the scientific calibration of the posterior.
- The analysis is synthetic and Euclidean. It does not establish performance on real galaxy catalogues or real gravitational-wave observations.

## Evidence status

| Claim | Status |
|---|---|
| Workflow run and job succeeded | REMOTE-VERIFIED |
| 100-replicate artifact exists and is not expired | REMOTE-VERIFIED |
| All 14,106 aggregate-manifest hashes match | ARTIFACT-VERIFIED in this audit |
| 599 SUCCESS + 1 NON_EVALUABLE ledger states | ARTIFACT-VERIFIED |
| Six-cell metrics recomputed from ledger | INDEPENDENTLY RECONSTRUCTED |
| 100 same-event parent-oracle posteriors | INDEPENDENTLY RECONSTRUCTED |
| 281-to-561 grid median sensitivity | INDEPENDENTLY RECONSTRUCTED |
| Committed audit script passes CI | NOT RUN |
| Cause of cross-campaign coverage discrepancy | UNRESOLVED |
| Paper novelty / publication readiness | NOT ASSESSED IN THIS audit |

**Decision:** Continue Paper 1, but do not make a calibration or estimator-superiority claim. The next experiment should reconcile the full-parent oracle baseline before expanding the campaign.


## 7. Reconciliation: exact replay and 2,000-event same-parent follow-up

The earlier 54% same-event oracle coverage was not an artifact of an approximate event sampler. I reconstructed the original 100 parent and GW event streams exactly from the fixed-truth pilot's seed mapping and generator sequence:

- Analysis seed for replicate r: `SeedSequence([2026111927, r, 0])`.
- Parent redshift generation: same 20,001-point latent-intensity CDF sampler.
- Catalogue-retention random draw: consumed before GW event generation, exactly as in the original generator.
- GW events: same host-weight sampling, Gaussian distance draws, one-sided threshold, and first-four-detected acceptance rule.
- Oracle likelihood: discrete finite-parent mixture, selection-normalized, evaluated on the original 281-point H0 grid.

The exact replay reproduced:
- 100/100 replicate rows.
- Mean posterior-median bias: +7.047514 km s⁻¹ Mpc⁻¹ (previous independent reconstruction: +7.048072; difference is numerical/rounding scale).
- 68% coverage: 54/100 = 0.540.
- 90% coverage: 0.830.
- 95% coverage: 0.910.
- Maximum absolute median shift between 281- and 561-point grids: 0.007967 km s⁻¹ Mpc⁻¹.

This confirms the original low-coverage outcome is reproducible from the exact original random streams and is not explained by a mistaken parent/event pairing in the prior reconstruction.

### New 2,000-event follow-up on the same 100 parent populations

I then held the same 100 analysis-parent RNG seeds fixed and generated 20 new independent detected-event sets per parent (2,000 event sets total). These are **new event draws**, not a replay of the original event realizations. The same finite-parent selected likelihood, 4 events per set, H0 prior [20, 300], 281-point grid, σ=140 Mpc, and 250 Mpc threshold were used.

| Metric | New same-parent follow-up |
|---|---:|
| Parent populations | 100 |
| Event sets per parent | 20 |
| Total event sets | 2,000 |
| Mean posterior-median bias | +6.5240 km s⁻¹ Mpc⁻¹ |
| RMSE | 20.6437 km s⁻¹ Mpc⁻¹ |
| Mean 68% interval width | 23.9390 km s⁻¹ Mpc⁻¹ |
| 68% coverage | 0.6545 |
| 90% coverage | 0.8790 |
| 95% coverage | 0.9320 |

Parent-cluster bootstrap intervals (20,000 resamples of the 100 parent clusters) are:
- Mean median bias: [5.7479, 7.2833] km s⁻¹ Mpc⁻¹.
- 68% coverage: [0.6350, 0.6745].
- 90% coverage: [0.8645, 0.8935].
- 95% coverage: [0.9200, 0.9435].

The 68% coverage interval includes the separate archived 10-parent baseline's 0.672. The new same-parent follow-up therefore supports a coverage level around 65–67%, not 54%, under this repeated-sampling design.

### How unusual was the original 54/100 result?

Using the empirical per-parent 68% coverage rates from the 2,000-event follow-up, I simulated 200,000 one-event-per-parent coverage totals. The lower-tail probability of obtaining 54 or fewer covered intervals was 0.010185 (about 1.02%). This is an unusually low realization, but it is not impossible under the estimated parent-specific coverage distribution.

**Updated interpretation:** the apparent 54% versus 67.2% discrepancy is plausibly explained by Monte Carlo variation from having only one event realization per parent in the original 100-replicate check. This is now a supported explanation, not a proven causal decomposition. The 100-replicate result remains valid and should not be discarded; it is a noisy diagnostic realization. The larger same-parent follow-up gives a more stable estimate.

### Reproducibility files committed

- `scripts/replay_paper1_original_parent_oracle.py` — exact original stream replay plus 281/561 grid check.
- `scripts/run_paper1_same_parent_oracle_replication.py` — new 2,000-event same-parent follow-up.
- `research/paper1/data/2026-12-05_exact_replay_original_100_parent_oracle.csv` — exact 100-row replay output.
- `research/paper1/data/2026-12-05_same_parent_oracle_replicates.csv.gz.base64` — compressed 2,000-row raw follow-up output.
- `research/paper1/data/2026-12-05_same_parent_oracle_parent_summary.csv` — 100 parent-level summaries.
- `research/paper1/data/2026-12-05_same_parent_oracle_replication_summary.json` — aggregate metrics and cluster-bootstrap intervals.
- `research/paper1/data/README_same_parent_oracle_replication.md` — raw-data decoding instructions and checksum.

### Updated decision

The immediate baseline-reconciliation blocker is **substantially resolved**. The parent-oracle selected likelihood is now independently reproduced on the exact original event streams, and the 2,000-event same-parent follow-up explains why the 100-event realization was unusually low.

However, the full-parent oracle still shows positive median bias of approximately +6.5 km s⁻¹ Mpc⁻¹ and 68% coverage below nominal. Paper 1 must now investigate the source of this baseline bias and undercoverage before claiming that catalogue inclusion correction is calibrated. The next priority is a controlled decomposition of the finite-parent oracle likelihood, event-generation conditioning, prior-boundary effects, and host-rate weighting. This remains Paper 1 work.


## 8. Extended follow-up: 4,000 new event realizations across the same 100 parents

To reduce Monte Carlo uncertainty further, I ran a second independent 2,000-event stream on the same 100 parent populations. Each parent now has 40 newly generated event realizations across two independent event-seed ranges (8,000,000-series and 9,000,000-series; specifically bases 8,810,000 and 9,910,000).

The pooled 4,000-event results are:

| Metric | Pooled result |
|---|---:|
| Parent populations | 100 |
| Event sets per parent | 40 |
| Total event sets | 4,000 |
| Mean posterior-median bias | +6.84885 km s⁻¹ Mpc⁻¹ |
| RMSE | 20.40764 km s⁻¹ Mpc⁻¹ |
| Mean 68% interval width | 24.06656 km s⁻¹ Mpc⁻¹ |
| 68% coverage | **0.64475** |
| 90% coverage | 0.88100 |
| 95% coverage | 0.93200 |

Parent-cluster bootstrap intervals (20,000 resamples of the 100 parent populations):
- Mean median bias: [6.29911, 7.41603] km s⁻¹ Mpc⁻¹.
- 68% coverage: **[0.63025, 0.65925]**.
- 90% coverage: [0.87075, 0.89100].
- 95% coverage: [0.92400, 0.94000].

The 68% parent-cluster interval is below the nominal 0.68 target. This is evidence of undercoverage in the full-parent oracle toy likelihood, not merely a noisy 100-event anomaly. The 10-parent archived baseline's parent-cluster bootstrap interval was [0.648, 0.697]; it overlaps the new 100-parent interval only over approximately [0.648, 0.659], and its 10 parent clusters provide a much less stable estimate of parent-population variation.

Using the pooled empirical parent-specific coverage rates, 200,000 one-event-per-parent predictive simulations gave a probability of 0.018155 (1.82%) for obtaining 54 or fewer covered intervals out of 100. Thus the original exact 54/100 result remains a low-tail outcome, but the more stable estimate is approximately 64.5%, not 68%.

### Second-stream consistency

The second independent 2,000-event stream alone gave:
- Mean median bias: +7.17366 km s⁻¹ Mpc⁻¹.
- RMSE: 20.16877 km s⁻¹ Mpc⁻¹.
- 68% coverage: 0.635.
- 90% coverage: 0.883.
- 95% coverage: 0.932.

The first and second streams therefore agree on the direction and approximate magnitude of the undercoverage.

### Updated scientific conclusion

The original 100-replicate oracle undercoverage is exactly reproducible, but its 54% coverage is an unusually low one-event-per-parent realization. More importantly, the 4,000-event follow-up shows that the underlying full-parent selected likelihood itself has approximately 64.5% 68%-interval coverage under this synthetic design, with a parent-cluster uncertainty interval below 68%.

**Paper 1 must now treat full-parent oracle bias and undercoverage as a primary scientific result to explain, not as a nuisance to be ignored.** Catalogue IPW cannot be credited with fixing or causing this baseline defect until the oracle likelihood's repeated-sampling behaviour is understood.

### Additional raw files and workflow

- `research/paper1/data/2026-12-05_same_parent_oracle_replicates_seed9910000.csv.gz.base64` — second 2,000-row raw follow-up.
- `research/paper1/data/2026-12-05_same_parent_oracle_seed9910000_summary.json` — second-stream summary.
- `research/paper1/data/2026-12-05_same_parent_oracle_4000_summary.json` — pooled 4,000-event summary.
- `research/paper1/data/2026-12-05_same_parent_oracle_4000_parent_summary.csv` — 100 parent-level summaries for all 4,000 event sets.
- `.github/workflows/paper1-same-parent-oracle-replication.yml` — exact 100-stream replay plus both 2,000-event streams; artifact retention 90 days.

The notebook execution completed the 4,000 posterior reconstructions and 20,000-resample parent-cluster bootstrap analyses. The committed command-line scripts and workflow preserve a reproducible rerun path; GitHub Actions execution of the newly added workflow has not yet been confirmed in this session.


## 9. Mandatory data-quality correction and authoritative GitHub Actions rerun

A later seed audit found a flaw in the notebook-only follow-up that had been used for the provisional 64.475% pooled result in Section 8. The first 2,000-event stream assigned each event RNG seed as

`seed = 8,810,000 + 10 × parent_replicate + event_replicate`

while `event_replicate` ranged from 0 through 19. The stride between parent populations was only 10, so seeds collided across parent populations (for example, parent 0/event 10 and parent 1/event 0 received the same seed). This violates the intended independent-stream design. **That first notebook-only stream and every pooled result that included it are invalid for primary inference.** The raw file remains in GitHub for audit transparency; its summary file has been marked invalid.

The second notebook-only stream used unique per-event seeds and remains a valid exploratory run, but it is superseded by the reproducible GitHub Actions implementation.

### Authoritative GitHub Actions execution

The expanded workflow completed successfully:

- Workflow run: `47487272674`
- Run number: 2
- Job: `same-parent-oracle`
- Conclusion: **success**
- Artifact ID: `15919121026`
- Artifact digest: `sha256:d01a4e7d8b6f01853b74522ed497783a6c905bc961baea3a631f1ac74c6e555f`
- Artifact expiry: 2027-03-05
- Artifact includes exact original replay, both 2,000-event streams, replicate-level data, parent summaries, summaries and manifests.

The workflow independently compiled both committed runners, replayed the original 100 parent/event streams, ran the two new 2,000-event follow-ups, and uploaded the outputs. All steps succeeded.

### Corrected authoritative results

The two GitHub Actions streams use one sequential RNG stream per parent, seeded as `event_seed_base + parent_replicate × events_per_parent`. The seed ranges do not overlap across parent populations.

| Stream | Event sets | Mean median bias | RMSE | 68% coverage | 90% coverage | 95% coverage |
|---|---:|---:|---:|---:|---:|---:|
| Seed base 8,810,000 | 2,000 | +6.46375 | 19.00945 | 0.6645 | 0.8885 | 0.9395 |
| Seed base 9,910,000 | 2,000 | +5.99748 | 18.42706 | 0.6715 | 0.8950 | 0.9445 |
| **Pooled** | **4,000** | **+6.23061** | **18.72052** | **0.6680** | **0.89175** | **0.9420** |

Pooled 20,000-resample parent-cluster bootstrap intervals:
- Mean median bias: [5.63309, 6.84803] km s⁻¹ Mpc⁻¹.
- 68% coverage: **[0.6520, 0.6840]**.
- 90% coverage: [0.8820, 0.90125].
- 95% coverage: [0.9345, 0.94925].

The 68% parent-cluster interval includes nominal 0.68, and the 90% interval also includes nominal 0.90. The 95% coverage estimate is 0.942 with parent-cluster interval [0.93475, 0.94925], a small shortfall whose upper bound is just below 0.95. Thus the current evidence does **not** establish material 68% or 90% undercoverage, but it raises a borderline signal of mild 95% undercoverage that should be checked with a larger or independently seeded campaign. The positive median-bias tendency around +6.2 km s⁻¹ Mpc⁻¹ remains a Paper 1 issue to explain.

### Reassessment of the original 54/100 result

The exact replay still reproduces the original 54/100 68% coverage result. Using the parent-specific rates estimated from the authoritative 4,000-event run, 200,000 one-event-per-parent predictive draws gave a probability of **0.004475 (0.4475%)** for 54 or fewer covered intervals. This is an unusually low-tail outcome. It should be reported as such, not discarded or used alone as the calibration estimate.

### Corrected status of earlier conclusions

- Section 8's 64.475% coverage and [63.025%, 65.925%] interval came from a seed-collided exploratory stream and are **superseded / invalid for inference**.
- The authoritative GitHub Actions estimate is 66.8%, with parent-cluster interval [65.2%, 68.4%].
- The exact original 100-event replay remains valid and independently reproduced.
- The earlier 10-parent, 2,000-event baseline's 67.2% coverage is consistent with the authoritative 100-parent follow-up.
- Do not claim proven full-parent 68% undercoverage from the current evidence.
- Positive median bias remains visible across the exact replay and both new streams; its cause is unresolved.

### Next work

The expanded workflow now adds 8-, 16-, and 32-detected-event sensitivity runs, each with non-overlapping per-parent RNG streams, in addition to the exact replay and two 4-event follow-ups. This tests whether low event counts explain the positive median bias and any coverage variation. Treat those runs as unverified until the new workflow finishes successfully.


## 10. Exact-replay estimator and prior-support diagnostics

I used the exact original 100 parent/event streams to calculate three posterior point summaries on the same 281-point grid: posterior mean, posterior median, and grid MAP.

| Point summary | Mean bias over 100 replicates |
|---|---:|
| Posterior mean | +6.8960 km s⁻¹ Mpc⁻¹ |
| Posterior median | +7.0475 km s⁻¹ Mpc⁻¹ |
| Grid MAP | +7.2300 km s⁻¹ Mpc⁻¹ |

All three point summaries show a similar positive shift. Therefore, the positive median bias is not merely a consequence of choosing the posterior median from a skewed posterior. The MAP is grid-dependent at the 1 km s⁻¹ Mpc⁻¹ resolution of this calculation, so it is a diagnostic rather than a high-precision estimator.

I also widened the H0 prior from [20, 300] to [5, 500] km s⁻¹ Mpc⁻¹ for the exact 100 original event sets, comparing equal 561-point grids. The maximum absolute median shift was 0.0182 km s⁻¹ Mpc⁻¹, and 68% coverage remained 0.54 under both supports. This check indicates that the prior upper boundary is not the main source of the observed positive shift.

Saved:
- `research/paper1/data/2026-12-05_exact_replay_point_estimator_comparison.csv`
- `research/paper1/data/2026-12-05_exact_replay_point_estimator_summary.json`
- `research/paper1/data/2026-12-05_prior_support_sensitivity_summary.json`
- `research/paper1/data/2026-12-05_prior_support_sensitivity_exact100.csv`

The point-estimator results are exact-replay diagnostics from 100 replicates; do not interpret their Monte Carlo precision as equivalent to the 4,000-event follow-up.


## 11. Event-count sensitivity: first GitHub Actions results

The first reproducible event-count sensitivity workflow completed successfully (run `47488442308`, artifact `15919742396`). It used the same 100 parent populations, H0=70, σ=140 Mpc, threshold=250 Mpc, [20,300] H0 support, and 281-point grid. Each condition used independent per-parent RNG streams.

| Detected events per set | Event sets | Mean median bias | RMSE | 68% coverage | Parent-cluster 95% interval | Mean 68% width |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 4,000 | +6.231 | 18.721 | 0.668 | [0.652, 0.68375] | 23.815 |
| 8 | 600 | +2.257 | 8.775 | 0.702 | [0.665, 0.737] | 15.076 |
| 16 | 600 | +1.239 | 6.076 | 0.620 | [0.582, 0.658] | 10.354 |
| 32 | 400 | +0.526 | 3.632 | 0.708 | [0.660, 0.753] | 7.156 |

The median bias and RMSE decrease as the number of detected events increases, and posterior intervals become narrower. The 16-event condition has unexpectedly low 68% coverage (0.62; parent-cluster interval below 0.68), while the 8- and 32-event conditions are near or above nominal. This is not a monotone coverage pattern and should not be explained away.

**Required check:** the 16-event result is being repeated with a second independent event-seed stream on the same 100 parent populations. If it reproduces, investigate interval undercoverage at intermediate event counts; if it does not, quantify the Monte Carlo/parent heterogeneity. Do not infer a general event-count law from the first sensitivity grid alone.

The event-count runs are fixed-truth repeated-sampling diagnostics, not SBC. They test the full-parent oracle before adding catalogue inclusion correction. This remains within Paper 1 because it establishes the oracle reference against which IPW host reconstruction must be judged.


## 12. Focused Paper 1 regression suite and full-raw artifact

The expanded workflow with the current raw-output runners completed successfully:

- Workflow run: `47488870242`
- Job: `same-parent-oracle`
- Job conclusion: **success**
- Focused Paper 1 regression tests: **92 passed in 5.29 seconds**.
- Both runners compiled successfully.
- Exact original replay, two four-event 2,000-set streams, and 8-, 16-, and 32-event sensitivity runs all completed successfully.
- Artifact ID: `15920175448`
- Artifact size: 10,729,362 bytes.
- Artifact digest: `sha256:25bc971544bdcebad01a2086124fcdea3d94eba0a23999193defc61c078dfbc9`.
- Artifact expiry: 2027-03-05.

The artifact contains 36 files, including full `parent_population.csv`, `event_observations.csv`, `replicates.csv`, `parent_summary.csv`, `summary.json`, and `manifest.json` for each experiment directory. I downloaded the artifact and independently verified all six per-experiment manifests: **zero missing files and zero hash mismatches**.

This is a focused Paper 1 regression suite, not the entire repository test suite. It covers catalogue density, generative selection, selection normalization, five-arm comparison/likelihood, KDE grid and quadrature convergence, full-parent H0 baseline, known-inclusion oracle sensitivity, and fixed-truth coverage audits.


## 13. Code-level audit of the five-arm selected likelihood

I re-inspected the Paper 1 implementation on this research branch.

1. For each host-density arm and each GW event, the code computes the KDE-integrated event-distance numerator and the corresponding detection efficiency:
   [
   ell_{j}(H_0;p)=logint p(d_jmid z,H_0)p(z),dz
   -logint P(D_{m GW}=1mid z,H_0)p(z),dz.
   ]
   The joint log likelihood is the sum of these event-level selected log likelihoods.
2. The selection normalization is therefore applied once per event, inside the event product, not once to the whole catalogue.
3. For Arm E, every validation-posterior coefficient node produces its own inverse-probability host density and its own complete multi-event log likelihood. The code then computes
   [
   logsum_k q_kexpleft{sum_jell_j(H_0;p_{eta_k})ight},
   ]
   integrating the shared inclusion coefficient after the product over events. It does **not** use the incorrect product of event-wise marginal likelihoods.
4. The host-rate factor is applied once in the KDE construction, with an explicit code comment warning against double application.
5. The fitted inclusion model sees only validation redshifts and retention labels; true catalogue inclusion probabilities are passed only to the known-probability diagnostic arm.

The existing implementation therefore has the intended shared-coefficient and per-event selection-normalization structure. This is a code-level structural audit, not proof that every scientific modelling assumption is correct.

I added `test_arm_e_integrates_one_shared_inclusion_node_after_joint_event_product` to `tests/test_five_arm_kde_likelihood.py`. It independently reconstructs each node/event likelihood, checks the production marginal against integration after the joint event product, and asserts that this differs from the incorrect event-wise marginalization. The updated test is scheduled in the next Paper 1 workflow run; its result is not yet known.


## 14. Finite-parent oracle generator–likelihood consistency

I compared the new oracle runner's event generator with its finite-parent selected likelihood.

For parent galaxy i with base host weight b_i, redshift z_i, and distance mean μ_i(H0)=cz_i/H0, the detection probability is
[
s_i(H_0)=Phi!left(rac{mu_i(H_0)-d_{m th}}{sigma}ight).
]
The generator samples detected hosts with probability proportional to b_i s_i(H0), then samples the measured distance from the Gaussian distribution truncated below at d_th. The likelihood for one detected event is
[
p(dmid H_0,D_{m GW}=1)
=
rac{sum_i b_i,mathcal N(d;mu_i(H_0),sigma^2)}
{sum_i b_i,s_i(H_0)}.
]
The four-event likelihood is the product of these four selected-event densities.

The generator's host selection and truncated-distance sampling therefore match the declared finite-parent conditional likelihood. The exact replay uses the original rejection sampler to preserve the historical random stream; the follow-up uses direct conditional sampling, which is distributionally equivalent and more efficient.

This audit supports internal generator–likelihood consistency for the synthetic oracle benchmark. It does not validate the broader astrophysical assumptions or establish a real-data likelihood.


## 15. Exact replay seed and generator audit

I checked the original 100-replicate orchestration script and generator implementation against `replay_paper1_original_parent_oracle.py`.

- The original orchestration derives the analysis seed as `SeedSequence([master_seed, replicate, 0])`; the replay uses the same mapping.
- The original generator first samples the parent redshifts from the same tabulated redshift intensity, consumes the disposable floor-logistic catalogue-retention draw, then generates detected GW events from the parent using the same base host weights and rejection sampler.
- In the quadratic-logit arm, the catalogue generated by the floor-logistic helper is replaced by the quadratic-logit catalogue, but the parent redshifts and GW event stream are deliberately retained. The replay reproduces this exact parent/event stream; the gamma-specific catalogue is irrelevant to the full-parent oracle likelihood.
- The replay uses the same n_parent=1,200, n_detected=4, H0 truth=70, σ=140 Mpc, and 250 Mpc detection threshold.

This supports the claim that the 54/100 result is an exact replay of the original event streams, not merely a new simulation with similar settings.


## 16. Independent replication of the 16-event coverage anomaly

A second independent 16-event stream completed in workflow run `47489692856`, artifact `15919374364`.

| 16-event stream | Event sets | Mean median bias | RMSE | 68% coverage | 90% coverage | 95% coverage |
|---|---:|---:|---:|---:|---:|---:|
| First stream (seed base 12,020,000) | 600 | +1.239 | 6.076 | 0.620 | 0.865 | 0.933 |
| Second stream (seed base 13,020,000) | 600 | +1.285 | 5.651 | 0.697 | 0.883 | 0.942 |
| **Pooled** | **1,200** | **+1.262** | **5.867** | **0.658** | **0.874** | **0.938** |

Pooled parent-cluster bootstrap intervals:
- 68% coverage: [0.6292, 0.6867] — includes nominal 0.68.
- 90% coverage: [0.8550, 0.8925] — below nominal 0.90.
- 95% coverage: [0.9225, 0.9517] — includes nominal 0.95.
- Mean median bias: [0.9335, 1.5886] km s⁻¹ Mpc⁻¹.

The first stream's 68% coverage of 0.62 did not replicate; the second stream was 0.697. The pooled 68% coverage is close to nominal, with a cluster interval that includes 0.68. However, 90% interval coverage is below nominal in both streams and remains below 0.90 in the pooled cluster interval. This is a more stable calibration concern than the first-stream 68% anomaly, but it remains specific to this 16-event synthetic condition.

A third independent 16-event stream (seed base 14,020,000) has been added to the workflow to test whether the 90% interval shortfall persists. Do not generalize this result beyond the current toy benchmark until that replication and broader event-count checks finish.

Saved:
- `2026-12-05_event_count_16_seed13020000_summary.json`
- `2026-12-05_event_count_16_pooled_1200_summary.json`
- `2026-12-05_event_count_16_pooled_1200_parent_summary.csv`


## 17. Latest Paper 1 regression and artifact status

The latest complete same-parent workflow is run `47489692856` (run number 8). It includes the shared-beta regression test added in Section 13.

- Focused Paper 1 regression suite: **93 passed in 5.52 seconds**.
- Exact replay and all event-count experiments completed.
- Artifact ID: `15919374364`.
- Artifact size: 12,535,388 bytes.
- Artifact digest: `sha256:cdca420758a41428f7b0d792f1fe9ef71d8198a94ce06024bc02cbef56732b5c`.
- Expiry: 2027-03-05.

I downloaded the artifact and verified all seven experiment manifests, including the independent 16-event stream: **zero missing files and zero hash mismatches**.


## 18. Exploratory scaling of positive median bias with event count

Using the parent-level means from the authoritative four-event streams and the first 8-, 16-, and 32-event streams, I fit a descriptive log–log relationship between event count J and mean posterior-median bias.

- Mean biases: J=4: +6.231; J=8: +2.257; J=16: +1.262 (two streams pooled); J=32: +0.526 km s⁻¹ Mpc⁻¹.
- Descriptive log–log slope: -1.154.
- Parent-cluster bootstrap (20,000 resamples) conditional on positive bootstrap means: 95% interval [-1.587, -0.924]; 19,980 of 20,000 bootstrap draws had positive means in all four conditions.

This suggests the positive finite-event median bias decreases approximately like an inverse power of the number of detected events in this benchmark. It is **exploratory only**: there are four event-count conditions, unequal numbers of event sets per parent, and only one stream for 8 and 32 events. Do not present the slope as an established asymptotic law. Independent 8- and 32-event streams would be needed before making a stronger statement.

Saved:
- `2026-12-05_event_count_bias_scaling_exploratory.json`
- `2026-12-05_event_count_bias_parent_means.csv`


## 19. Selected-event probability-integral-transform validation

Using the complete raw parent and event observations in workflow run `47489692856` (artifact `15919374364`), I computed the marginal selected-event PIT for 16,000 detected distances across 100 parent populations and two independent four-event streams.

For each parent, the selected-event CDF was evaluated as
[
F(dmid H_0,D=1)=
rac{sum_i b_ileft[Phi!left(rac{d-mu_i}{sigma}ight)
-Phi!left(rac{d_{m th}-mu_i}{sigma}ight)ight]}
{sum_i b_iPhi!left(rac{mu_i-d_{m th}}{sigma}ight)}.
]

Results:
- Pooled PIT mean: 0.49956.
- Pooled PIT variance: 0.08328 (uniform target 1/12 = 0.08333).
- Decile counts: [1620, 1613, 1553, 1560, 1650, 1553, 1640, 1644, 1586, 1581].
- Parent-cluster bootstrap 95% interval for mean PIT: [0.49562, 0.50353].
- Parent-cluster bootstrap 95% interval for PIT variance: [0.08225, 0.08431].

Both independent streams were similarly close to uniform. The naive pooled KS p-value is 0.789, but it is descriptive only because observations share parent clusters. The cluster-bootstrap intervals are the primary uncertainty summary.

This supports the internal consistency of the finite-parent detected-event generator and selected likelihood in the synthetic benchmark. It does not establish calibration of the estimated-IPW arms or validate real-data astrophysical assumptions.

Saved summaries: `research/paper1/data/2026-12-05_selected_event_pit_summary.json` and `research/paper1/data/2026-12-05_selected_event_pit_parent_summary.csv`. Reproducibility script: `scripts/audit_paper1_selected_event_pit.py`.


## 20. Third 16-event stream and pooled three-stream result

The third independent 16-event stream completed in workflow run `47490719784`, artifact `15920259030`. Its 600 event sets gave:
- Mean median bias: +1.314 km s⁻¹ Mpc⁻¹.
- RMSE: 5.650.
- 68% coverage: 0.662.
- 90% coverage: 0.895.
- 95% coverage: 0.947.

Pooling all three independent streams gives 1,800 event sets across the same 100 parent populations (18 event sets per parent):

| Interval level | Empirical coverage | Parent-cluster bootstrap 95% interval | Nominal |
|---:|---:|---:|---:|
| 68% | 0.6594 | [0.6344, 0.6839] | 0.68 |
| 90% | 0.8811 | [0.8656, 0.8967] | 0.90 |
| 95% | 0.9406 | [0.9283, 0.9522] | 0.95 |

Pooled mean median bias is +1.280 km s⁻¹ Mpc⁻¹ (parent-cluster 95% interval [1.024, 1.539]); RMSE is 5.796.

The 90% interval shortfall is consistent across the three streams (0.865, 0.883, 0.895) and the pooled parent-cluster interval remains just below 0.90. The 68% and 95% coverage intervals include their nominal levels. This is a modest, event-count-specific calibration signal in the synthetic benchmark. It is not a universal claim; the non-monotonic results at 8, 16, and 32 events require further explanation.

The third stream's artifact contains eight experiment directories. All eight aggregate manifests were independently verified: zero missing files and zero hash mismatches. The permanent archive workflow independently recomputed the pooled three-stream summary with 20,000 parent-cluster bootstrap resamples; its results are saved under `raw_archive/workflow_run_47490719784/derived_pooled_sixteen_event/`.

Saved:
- `2026-12-05_event_count_16_seed14020000_summary.json`
- `2026-12-05_event_count_16_pooled_1800_summary.json`
- `2026-12-05_event_count_16_pooled_1800_parent_summary.csv`


## 21. Original 600-cell estimated-IPW campaign paired with its exact same-event oracle

A post-hoc GitHub Actions workflow downloaded the original 100-replicate IPW artifact (run `44411667480`) and the exact parent/event replay artifact (run `47489692856`), then paired all 600 gamma-by-validation cells with the full-parent oracle for the same 100 event realizations.

Pairing validation:
- Status: **PASS**.
- 600/600 cells verified.
- 599 SUCCESS, 1 NON_EVALUABLE, 0 FAILED.
- Parent-redshift mismatches: 0; event-distance mismatches: 0; analysis-seed mismatches: 0.
- Maximum parent-redshift serialization difference: (5.0\times10^{-11}).
- Maximum event-distance serialization difference: (5.0\times10^{-7}) Mpc, within the declared CSV precision tolerance.

### Paired posterior-median bias

Difference = estimated-IPW median bias minus same-event parent-oracle median bias. Parent/event pairing is exact up to the recorded CSV precision tolerance.

| γ | Validation n | IPW mean bias | Oracle mean bias | Paired difference | Parent-bootstrap 95% interval |
|---:|---:|---:|---:|---:|---:|
| -1 | 100 | +2.020 | +6.924 | -4.904 | [-5.735, -4.082] |
| -1 | 500 | +2.255 | +7.048 | -4.793 | [-5.586, -4.037] |
| 0 | 100 | +6.428 | +7.048 | -0.620 | [-1.430, +0.232] |
| 0 | 500 | +6.768 | +7.048 | -0.280 | [-1.019, +0.468] |
| +1 | 100 | +10.396 | +7.048 | +3.349 | [+2.443, +4.232] |
| +1 | 500 | +11.114 | +7.048 | +4.066 | [+3.305, +4.811] |

The correctly specified γ=0 reference has no statistically resolved median-bias difference from the parent oracle. Under γ=-1 and +1, the estimated-IPW posterior median shifts in opposite directions relative to the oracle, with bootstrap intervals excluding zero. This is direct evidence that the direction of logistic inclusion-model misspecification can materially alter downstream H0 bias in this synthetic design.

### Paired interval-coverage differences

Coverage difference = estimated-IPW coverage minus parent-oracle coverage. Bootstrap intervals resample the 99 or 100 paired replicate units.

| γ | Validation n | 68% difference (95% CI) | 90% difference (95% CI) | 95% difference (95% CI) |
|---:|---:|---:|---:|---:|
| -1 | 100 | 0.000 [-0.091, +0.091] | -0.111 [-0.192, -0.030] | -0.111 [-0.192, -0.030] |
| -1 | 500 | -0.030 [-0.120, +0.060] | -0.090 [-0.180, -0.010] | -0.130 [-0.210, -0.060] |
| 0 | 100 | -0.030 [-0.100, +0.040] | -0.040 [-0.110, +0.030] | -0.050 [-0.110, +0.010] |
| 0 | 500 | -0.030 [-0.110, +0.050] | -0.060 [-0.130, 0.000] | -0.060 [-0.120, -0.010] |
| +1 | 100 | +0.020 [-0.060, +0.100] | -0.010 [-0.090, +0.060] | -0.030 [-0.080, +0.010] |
| +1 | 500 | 0.000 [-0.080, +0.080] | -0.110 [-0.190, -0.030] | -0.030 [-0.070, 0.000] |

The 68% coverage differences are unresolved in all six groups. At 90% and 95%, several groups show lower coverage under estimated IPW than under the same-event parent oracle. The largest paired deficits occur under γ=-1 and validation n=500, and at γ=+1, validation n=500 for 90% intervals.

### Interval-width contrasts

The width results show that coverage changes are not explained by a single uniform narrowing mechanism. For example, under γ=+1 and n=100, the estimated-IPW 90% and 95% intervals are wider than the oracle intervals on average, yet coverage remains slightly lower. Under γ=-1 and n=500, all three interval levels are narrower, with clear paired width reductions. Posterior location shifts and shape changes therefore matter alongside interval width.

### Interpretation and limitation

This is the strongest paired evidence so far for Paper 1:
- Correctly specified γ=0: estimated-IPW median bias is statistically indistinguishable from the same-event parent oracle, although some interval-coverage deficits remain.
- Misspecified γ=-1 and +1: median bias moves significantly in opposite directions.
- Increasing validation size raises ESS and reduces maximum normalized weights, but does not remove the misspecification-related bias or all higher-level coverage deficits.

The 100-event sample itself has low oracle coverage (54% at the 68% level, 83% at 90%, 91% at 95%), unlike the larger 4,000-event oracle follow-up. Therefore, absolute coverage rates in this paired campaign should not be generalized. The paired differences are the more defensible comparison because every IPW arm uses the same parent and GW event realizations as its oracle.

Saved derived files:
- `2026-12-05_original_seed_paired_coverage_contrasts.csv`
- `2026-12-05_original_seed_paired_width_contrasts.csv`

Successful pairing workflow: run `47491713633`, artifact `15920304567` (66,574 bytes; SHA-256 `d56f10d4fdac0beed0723f671bb56ddb5f52e2b6d26c8b2abbc4806612f0fb10`).


## 22. Interval-width decomposition of the paired coverage changes

The updated paired analysis also compares the 68%, 90%, and 95% posterior interval widths against the same-event parent oracle.

Key examples:
- γ=-1, validation n=500: estimated-IPW intervals are narrower by 1.339 (68%), 2.050 (90%), and 2.166 (95%) km s⁻¹ Mpc⁻¹; all three parent-bootstrap intervals exclude zero.
- γ=0, validation n=100: estimated-IPW 90% and 95% intervals are actually wider by 0.766 and 1.473 km s⁻¹ Mpc⁻¹, yet their coverage is still lower than the oracle by 0.04 and 0.05. The width increases are statistically resolved.
- γ=+1, validation n=100: 90% and 95% intervals are wider by 1.466 and 2.125 km s⁻¹ Mpc⁻¹, while coverage is slightly lower.

Therefore, the coverage deficits cannot be attributed solely to systematically narrow intervals. Depending on misspecification direction and validation size, IPW can shift the posterior, change its width, or do both. The posterior location and shape must be assessed together.

The complete width contrasts and parent-bootstrap intervals are saved in `2026-12-05_original_seed_ipw_oracle_group_summary.csv` and `2026-12-05_original_seed_paired_width_contrasts.csv`.


## 23. Do weight diagnostics predict downstream H0 bias?

Using the paired 600-cell artifact, I computed within-stratum Spearman correlations between catalogue minimum Kish ESS and the absolute estimated-IPW-minus-oracle median-bias difference. Bootstrap intervals use 2,000 resamples of the 99 or 100 replicate units.

| γ | Validation n | ESS vs absolute bias difference: Spearman ρ | Bootstrap 95% interval |
|---:|---:|---:|---:|
| -1 | 100 | +0.615 | [+0.477, +0.724] |
| -1 | 500 | +0.694 | [+0.554, +0.798] |
| 0 | 100 | +0.073 | [-0.128, +0.271] |
| 0 | 500 | +0.084 | [-0.126, +0.283] |
| +1 | 100 | -0.357 | [-0.508, -0.180] |
| +1 | 500 | -0.579 | [-0.699, -0.427] |

The association changes direction with the sign of the inclusion-model curvature misspecification:
- Under γ=-1, higher minimum ESS is associated with a larger absolute median-bias difference.
- Under γ=+1, higher minimum ESS is associated with a smaller absolute median-bias difference.
- Under the correctly specified γ=0 condition, the association is weak and unresolved.

Maximum normalized weight shows the opposite rank association, as expected from its relationship with ESS. Correlations with interval noncoverage are less stable across strata.

**Paper 1 implication:** ESS and maximum normalized weight are useful descriptions of weight concentration, but they are not universal stand-alone predictors of downstream H0 error under model misspecification. A diagnostic rule needs to account for the inclusion-model form and should be validated on held-out conditions. These are exploratory within-sample associations, not causal effects or validated thresholds; multiple comparisons were not adjusted.

Saved data: `2026-12-05_weight_diagnostic_correlations.csv`. Reproducibility script: `scripts/audit_paper1_weight_diagnostic_predictive_value.py`.


## 24. Reproducible weight-diagnostic analysis archived

The exploratory weight-diagnostic analysis was rerun from the archived paired cell-level artifact using `scripts/audit_paper1_weight_diagnostic_predictive_value.py` in workflow run `47492887071`.

- 48 within-stratum diagnostic/outcome associations.
- 2,000 bootstrap resamples per association.
- Output status: `EXPLORATORY_DESCRIPTIVE`.
- Source paired-cell CSV SHA-256: `7358053a270ef103cb2764a3c039e07febb04ca85c5f1b2464b4f3ab01353c2b`.
- Recomputed output is permanently committed under `raw_archive/workflow_run_47492103132/derived_weight_diagnostics/`.

The recomputed CSV matches the manually prepared summary up to numeric serialization precision.


## 25. Complementary host-density reconstruction evidence from the three-floor pilot

The earlier three-floor density pilot is part of Paper 1 because it directly measures galaxy-host density reconstruction error. I independently verified all three original artifacts (floor 0.00, 0.10, 0.25), each with 244 root-manifest files plus child manifests and zero hash mismatches. The complete ZIPs are now permanently archived under `raw_archive/density_pilot/`.

Across 180 paired contrasts (3 floors × 3 validation sizes × 5 fixed bandwidths × 4 arm contrasts), the key result is that the MAP estimated-IPW versus catalogue-only IAE contrast has a stable sign across all five bandwidths at validation n=1,000:
- Floor 0.00: estimated IPW improves IAE (D−A from −0.323 to −0.273).
- Floor 0.10: estimated IPW improves IAE modestly (D−A from −0.082 to −0.053).
- Floor 0.25: estimated IPW worsens IAE (D−A from +0.057 to +0.060).

The MAP estimated-IPW versus known-probability-IPW contrast (D−C) is unresolved at floor 0.00, but positive and statistically resolved across all five bandwidths at floors 0.10 and 0.25. This indicates that, in this pilot, the estimated inclusion model introduces a reconstruction penalty under the two more misspecified floor conditions, even with validation size 1,000.

This density-only pilot is a distinct synthetic configuration from the later H0 calibration campaigns. Do not combine their numerical metrics as if they were one experiment. Together, however, they support the Paper 1 hypothesis that inclusion-model misspecification can affect both host-density reconstruction and downstream H0 inference.

Full results are saved in `2026-12-05_density_pilot_full_bandwidth_paired_contrasts.csv` and `2026-12-05_density_pilot_full_bandwidth_summary.json`. The original readout is updated in `docs/corrected_three_floor_density_pilot_readout_2026-11-14.md`.


## 26. Full validation-size weight-concentration versus density-error comparison

The reproducible density-pilot workflow also extracted MAP-arm weight diagnostics for all 20 replicates at validation sizes 100, 300, and 1,000.

| Floor | Validation n | Mean Kish ESS | ESS fraction | Mean maximum normalized weight | Mean top-5% weight mass |
|---:|---:|---:|---:|---:|---:|
| 0.00 | 100 | 559 | 0.254 | 0.01464 | 0.351 |
| 0.00 | 300 | 554 | 0.252 | 0.01325 | 0.340 |
| 0.00 | 1,000 | 536 | 0.245 | 0.01282 | 0.338 |
| 0.10 | 100 | 786 | 0.331 | 0.00664 | 0.325 |
| 0.10 | 300 | 800 | 0.337 | 0.00599 | 0.308 |
| 0.10 | 1,000 | 813 | 0.343 | 0.00569 | 0.298 |
| 0.25 | 100 | 1,399 | 0.530 | 0.00272 | 0.224 |
| 0.25 | 300 | 1,476 | 0.560 | 0.00241 | 0.207 |
| 0.25 | 1,000 | 1,430 | 0.542 | 0.00250 | 0.213 |

At validation size 1,000, mean IAE averaged across all five fixed bandwidths is:

| Floor | Catalogue-only A | Parent oracle B | Known-probability IPW C | MAP estimated IPW D |
|---:|---:|---:|---:|---:|
| 0.00 | 0.5270 | 0.1993 | 0.2161 | 0.2199 |
| 0.10 | 0.3784 | 0.1993 | 0.2020 | 0.3057 |
| 0.25 | 0.2250 | 0.1993 | 0.1969 | 0.2845 |

This directly demonstrates that lower weight concentration does not guarantee better host-density reconstruction. Moving from floor 0.00 to 0.25 more than doubles mean ESS and substantially reduces the maximum normalized weight and top-5% mass, yet MAP estimated-IPW IAE rises from 0.220 to 0.284 and becomes worse than catalogue-only IAE (0.225). The known-probability IPW remains close to the parent oracle.

The result reinforces a central Paper 1 distinction: weight stability is not the same as inclusion-model correctness. Weight diagnostics must be paired with probability-model diagnostics and direct held-out host-density error.

Reproducible outputs are under `raw_archive/density_pilot/derived_full_bandwidth_audit/`:
- `weight_diagnostic_summary.csv`
- `density_iae_by_floor.csv`
- `summary.json`


## 27. Verification of the paired catalogue-floor data-generating mechanism

The raw truth files confirm that all three density-pilot floors share exactly the same parent redshifts and validation-frame realizations in all 20 replicate IDs. The true inclusion probabilities obey (pi_f(z)=f+(1-f)pi_0(z)) to a maximum absolute discrepancy of (3.33\times10^{-16}), and retention indicators are monotone across floors for every parent object. Thus the floor comparison is paired and the nonzero-floor conditions introduce a controlled affine transformation of the base logistic inclusion curve. In `src/dark_siren_robustness/five_arm_comparison.py`, the floor is passed to the true-probability calculation for arm C, but the posterior fitter receives no floor parameter; estimated-probability arms D/E therefore use an ordinary degree-one logistic model. The transformed nonzero-floor curve is not itself an ordinary logistic curve, confirming the controlled functional-form mismatch. Full detail is documented in the updated three-floor pilot readout.


The explicit inclusion-model contrast is `pi_f(z)=f+(1-f) expit((0.22-z)/0.05)` for the truth and `pi_hat(z; beta)=expit(beta_0+beta_1(z-0.205)/0.195)` for the fitted degree-one logistic model. At floor zero the truth is exactly representable (`beta=(0.3,-3.9))); at nonzero floors the affine floor transform is not an ordinary logistic curve. This establishes the intended misspecification mechanism mathematically and in the implementation.


## 7. Follow-up: fixed-parent 2,000-replicate reconciliation run

After the initial 100-replicate same-event audit, I ran an additional fixed-parent repeated-sampling experiment locally.

### Design

- Selected the first 10 fixed parent populations from the `gp0_n100` cells of the 100-replicate campaign.
- Each parent contains 1,200 galaxies.
- Generated 200 new four-event detected samples per parent (2,000 total).
- Used the exact truncated-normal sampler conditional on the GW detection threshold.
- Used the same discrete finite-parent host mixture, selection normalization, Gaussian distance uncertainty (140 Mpc), detection threshold (250 Mpc), true H0 (70), and 281-point H0 grid on [20, 300].
- Random seed for parent replicate r: `990000 + r`.

### Results

| Metric | Result |
|---|---:|
| Replicates | 2,000 |
| Mean posterior-median bias | +6.754 km s⁻¹ Mpc⁻¹ |
| RMSE | 20.047 km s⁻¹ Mpc⁻¹ |
| 68% coverage | 0.642 |
| 68% Wilson 95% interval | [0.621, 0.663] |
| Parent-cluster SE of 68% coverage | 0.00757 |
| 90% coverage | 0.8765 |
| 95% coverage | 0.9295 |
| Mean 68% interval width | 23.855 km s⁻¹ Mpc⁻¹ |

The 10 parent-level 68% coverage estimates range from 0.595 to 0.675. Full parent-level results are in `research/paper1/data/2026-12-05_fixed_parent_reconciliation_parent_summary.csv`; the aggregate is in `research/paper1/data/2026-12-05_fixed_parent_reconciliation_summary.json`.

### Revised interpretation of the apparent 54% versus 67.2% discrepancy

The original 100-replicate same-event oracle estimate was 0.54 (54/100; Wilson 95% interval [0.443, 0.634]). The new 2,000-replicate fixed-parent estimate is 0.642 (Wilson 95% interval [0.621, 0.663]). The separate historical 2,000-replicate full-parent campaign reported 0.672 (Wilson 95% interval [0.651, 0.692]).

The 100-replicate interval overlaps the lower edge of the larger-run interval. The two 2,000-replicate estimates differ by 0.030; their respective parent-cluster standard errors are approximately 0.00757 and 0.01309. This difference is not negligible, but it is not evidence by itself of a likelihood defect. The historical campaign uses a different set of fixed parent populations; parent-frame variation and Monte Carlo variation are plausible contributors.

**Revised decision:** the dramatic-looking 54% versus 67.2% discrepancy is substantially reduced by increasing the same design to 2,000 repeated samples. The current evidence is consistent with a baseline coverage problem around the mid-60% range, but the two 2,000-replicate campaigns still need a common-parent paired comparison before being treated as one calibration estimate.

### Reproducibility status

The 2,000-replicate run completed locally in the analysis environment. The committed script `scripts/run_paper1_parent_oracle_reconciliation.py` reproduces it and writes all 2,000 replicate-level rows, parent summaries, aggregate JSON and SHA-256 manifest. A GitHub Actions workflow has also been committed at `.github/workflows/paper1-parent-oracle-reconciliation.yml`; it downloads the original source artifact and archives the complete outputs. The workflow was **not observed to trigger automatically** from the API-created commit, so the full 2,000-row output is not yet present as a GitHub Actions artifact. The summary and parent-level data are committed now. Do not describe the replicate-level CSV as already archived on GitHub until the workflow has actually run.

