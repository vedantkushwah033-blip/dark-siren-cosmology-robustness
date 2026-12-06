# Paper 1 — Current Research Status

**Date:** 2026-12-05  
**Working title:** Robust Galaxy-Host Reconstruction for Dark-Siren Cosmology under Catalogue Incompleteness  
**Scope:** Paper 1 only. No independent Paper 2 or Paper 3 work is being performed.

## Research question

How reliably can galaxy-host distributions be reconstructed for dark-siren cosmology when galaxy catalogues are incomplete and catalogue inclusion probabilities must be estimated from finite validation samples?

## Working branch

`research/paper1-independent-artifact-audit-20261205`

The default/main branch has not been modified. All new scripts, reports, summaries, and workflows are on this research branch.

## Completed computational work

### A. Full-parent oracle baseline

- Exact replay of the original 100 parent/event streams.
- Two independent follow-up streams of 2,000 detected-event sets each, for 4,000 total four-event realizations.
- Parent-cluster bootstrap with 20,000 resamples.
- Exact H0 prior-support sensitivity on equal 561-point grids.
- Posterior mean/median/MAP comparison for the original exact 100-event replay.
- Generator–likelihood consistency audit.

Authoritative 4,000-event result:
- Mean posterior-median bias: +6.2306 km s⁻¹ Mpc⁻¹.
- RMSE: 18.7205 km s⁻¹ Mpc⁻¹.
- 68% coverage: 0.668 (parent-cluster 95% interval 0.652–0.684).
- 90% coverage: 0.89175 (cluster interval 0.882–0.90125).
- 95% coverage: 0.942 (cluster interval 0.93475–0.94925).

Interpretation: 68% and 90% coverage are close to nominal; 95% coverage has a small shortfall. Positive median bias persists, but declines with larger event counts.

### B. Event-count sensitivity

First reproducible sensitivity run:
- 8 events/set: 600 sets, 68% coverage 0.702, mean median bias +2.257.
- 16 events/set, first stream: 600 sets, 68% coverage 0.620, mean median bias +1.239.
- 32 events/set: 400 sets, 68% coverage 0.708, mean median bias +0.526.

Independent second 16-event stream:
- 600 sets, 68% coverage 0.697, mean median bias +1.285.
- Pooled 16-event sample: 1,200 sets, 68% coverage 0.658 (parent-cluster 95% interval 0.629–0.687), 90% coverage 0.874 (interval 0.855–0.893), 95% coverage 0.938 (interval 0.923–0.952).

A third independent 16-event stream is running to assess the 90% interval shortfall.

### C. Five-arm likelihood code audit

- Per-event selection normalization is applied inside the event product.
- Arm E integrates the shared inclusion coefficient after forming the complete multi-event likelihood.
- The code does not use the incorrect product of event-wise marginal likelihoods.
- Host-rate weights are applied once.
- A dedicated regression test was added to verify shared-coefficient integration.

### D. Focused regression tests

Latest completed same-parent workflow:
- 93 Paper 1 regression tests passed in 5.52 seconds.
- All seven experiment manifests in the artifact were independently verified: zero missing files, zero hash mismatches.

## Current running experiments

1. **Third independent 16-event stream:** workflow run `47490719784`.
2. **Fresh 100-replicate IPW campaign:** workflow run `47490289867`, using seed `2026120505`, 600 cells across gamma {-1,0,+1} and validation sizes {100,500}.
3. A second paired-IPW workflow run is queued after a CSV-precision tolerance correction. The first run's exact-array pairing check is too strict for a 10-significant-digit oracle CSV export; the corrected check uses a tight absolute tolerance of 5e-10. The underlying parent/event streams are expected to match.

The paired-IPW workflow verifies all 600 cells against the same-event full-parent oracle before reporting IPW-versus-oracle contrasts.

## Data integrity correction

An earlier notebook-only 4,000-event aggregate was invalid because its first 2,000-event stream reused event RNG seeds across parent replicates (stride 10 with 20 event sets per parent). It is retained only as an audit trail and must not be used for inference.

The authoritative 4,000-event result comes from GitHub Actions run `47487272674`, artifact `15919121026`. The later complete raw-output artifact is run `47489692856`, artifact `15919374364`.

## Next scientific priorities

1. Finish the third 16-event replication and update pooled calibration estimates.
2. Complete the fresh 600-cell IPW campaign and verify exact parent/event pairing.
3. Compare estimated IPW against the same-event full-parent oracle by curvature and validation size.
4. Assess whether weight diagnostics predict host-reconstruction error and downstream H0 calibration.
5. Only then expand to additional misspecification and validation conditions.

## Raw-data preservation

The scripts now export parent populations, event observations, replicate-level posterior summaries, parent-level summaries, and SHA-256 manifests. Full raw outputs are retained in GitHub Actions artifacts (90-day retention). A permanent repository archive of the completed artifact is the next storage task.

## Scope boundary

This project remains synthetic, low-redshift, Euclidean dark-siren methodology. It is not a real LVK/GWTC analysis and does not report an observational H0 measurement. Work on Paper 2 (finite-population uncertainty quantification) and Paper 3 (Bayesian missing-population hierarchy) is outside this branch's scope.

## Additional validation completed

- Selected-event PIT audit on 16,000 distances across two independent four-event streams: mean PIT 0.4996, variance 0.08328, with parent-cluster intervals containing Uniform(0,1) targets. This supports internal generator/selected-likelihood consistency.
- Exploratory event-count bias scaling: mean posterior-median bias falls from +6.23 at 4 events to +0.53 at 32 events. A descriptive log-log slope is -1.15, but this is not an established asymptotic law.
- A second 16-event stream raised 68% coverage from 0.62 in the first stream to 0.697; pooled 68% coverage is 0.658 (cluster interval includes 0.68). Pooled 90% coverage remains below nominal and a third stream is running.

### Third 16-event replication completed

A third independent 16-event stream completed in workflow run `47490719784`. Across three streams (1,800 event sets, 100 parent clusters), 68% coverage is 0.659 (cluster 95% interval 0.634–0.684), 90% coverage is 0.881 (0.866–0.896), and 95% coverage is 0.941 (0.928–0.952). The 90% interval shortfall is modest but consistent across the three streams; it remains a specific synthetic benchmark result.

## Major paired IPW-versus-oracle result completed

The original 600-cell IPW campaign was successfully paired with the exact same-event full-parent oracle (workflow run `47491713633`). All 600 cells passed parent/event pairing checks; 599 were successful and one was non-evaluable.

- At correctly specified γ=0, estimated-IPW median-bias differences from the oracle are unresolved at both validation sizes.
- Under γ=-1, estimated-IPW median bias is lower than oracle by about 4.8–4.9 km s⁻¹ Mpc⁻¹.
- Under γ=+1, estimated-IPW median bias is higher than oracle by about 3.3–4.1 km s⁻¹ Mpc⁻¹.
- Several 90% and 95% interval-coverage contrasts are negative relative to the oracle, particularly under misspecification and validation n=500.
- Increasing validation size improves ESS and weight concentration, but does not remove the directional misspecification effects.

See Section 21 of the full audit and the paired contrast CSVs for uncertainty intervals and limitations.

The paired interval-width analysis shows the coverage changes are not caused only by narrower intervals: under γ=0 and +1 with validation n=100, estimated-IPW 90%/95% intervals are wider on average but still cover less often than the parent oracle. This points to posterior location/shape changes as well as weight instability.

## Weight-diagnostic result

Within the paired IPW campaign, minimum catalogue ESS correlates positively with absolute H0 median-bias difference under γ=-1, negatively under γ=+1, and weakly under correctly specified γ=0. The direction reverses with misspecification sign, so ESS alone is not a universal predictor of downstream error. The correlation analysis is exploratory and has no validated diagnostic threshold yet.

## Permanent raw-data archive completed

The raw oracle/event-count artifact and the paired IPW-oracle comparison are now permanently committed under `research/paper1/raw_archive/`. The archive includes parent populations, event observations, replicate-level results, per-directory manifests, selected-event PIT values, and reproducible pooled summaries. The original 475.7 MB IPW campaign artifact remains available on GitHub Actions (90-day retention) because it is too large to commit as ordinary Git files.

The weight-diagnostic association analysis has also been rerun by GitHub Actions (workflow run `47492887071`) and permanently archived alongside the paired IPW-oracle cell-level results.

## Full-bandwidth host-density pilot reanalysis completed

The three-floor density pilot artifacts were independently downloaded and all root/child manifests verified. I recomputed 180 paired IAE contrasts across three validation sizes and five fixed bandwidths. At n=1,000, MAP estimated IPW improves on catalogue-only at floors 0.00 and 0.10 but worsens at floor 0.25, consistently across all five bandwidths. The gap between estimated-IPW and known-probability IPW is unresolved at floor 0.00 but positive across all bandwidths at floors 0.10 and 0.25. This strengthens the evidence that inclusion-model misspecification can damage host-density reconstruction even when weight concentration improves.

The three original density-pilot ZIP artifacts (floors 0.00, 0.10, 0.25; about 200 MB combined) have now been permanently committed under `research/paper1/raw_archive/density_pilot/`. Their original SHA-256 digests and ZIP integrity checks passed in GitHub Actions workflow run `47493280794`.

The archived density-pilot reanalysis now also reports ESS, ESS fraction, maximum normalized weight, top-1% and top-5% mass at all three validation sizes. Floor 0.25 has roughly 1,430 mean ESS at n=1,000 versus 536 at floor 0, yet its MAP-IPW IAE is worse than catalogue-only. This is direct evidence in the pilot that better weight concentration does not guarantee better host reconstruction.

The density-pilot floor conditions were verified as a paired data-generating design: all 20 parent and validation-frame realizations are identical across floors, the inclusion-probability transformation π_f=f+(1-f)π_0 holds to 3.33e-16, and retention is monotone across floors. This isolates the controlled functional-form mismatch from changes in the underlying parent population.

## New long-running experiment launched

A fresh 100-replicate host-density reconstruction campaign has started (GitHub Actions run `47494370392`), with 100 replicates at each catalogue floor 0.00, 0.10, and 0.25, using a new master seed `2026120501`. It expands the earlier 20-replicate pilot and will test whether the full-bandwidth density-error and ESS patterns persist with substantially more Monte Carlo replication.

## Current synthesis (provisional)

Across the separate density and H0 synthetic benchmarks, the emerging Paper 1 result is that inverse-probability correction has oracle potential, but estimated inclusion probabilities can introduce substantial reconstruction and inference error when their functional form is misspecified. The direction of the error depends on the misspecification; improved ESS or less concentrated weights do not guarantee better host reconstruction or H0 calibration. The 100-replicate density and H0 campaigns now running are intended to test whether these pilot findings persist with higher Monte Carlo precision.


## 2026-12-06 update — extended oracle identifiability audit

A 14,000-replicate fixed-truth sweep has been archived under `research/paper1/raw_archive/2026-12-06_oracle_calibration/fixed_truth_h0_sweep/` (1,000 replicates at each of 14 H0 values, ten fixed parent frames). It confirms that the finite-parent selection-normalized oracle behaves differently across H0:
- H0=70: 68% coverage 0.670, 90% 0.872, 95% 0.929; mean posterior-median bias +5.98.
- H0=150: 68% coverage 0.654, mean bias +17.33.
- H0=230: 68% coverage 0.890 (overcoverage under the bounded prior).
- H0=290: 68% coverage 0.135, mean bias −45.38.

A 1,000-event-set-per-H0 paired prior-support sensitivity audit at H0=70 and 290 is also archived under `raw_archive/2026-12-06_oracle_calibration/prior_upper_bound_sensitivity/`. Expanding the uniform prior upper bound from 300 to 500 or 1,000 has negligible effect at H0=70, but changes H0=290 coverage from 0.126 to 0.776 and then 0.499. The full audit is in `2026-12-06_extended_conditional_calibration_audit.md`.

The cause is analytically characterized: as H0→∞, the conditional-on-detection likelihood tends to a finite positive constant,
\\[
\\log L_\\infty=\\sum_j\\log\\mathcal N(d_j;0,\\sigma^2)-J\\log\\Phi(-d_{\\rm th}/\\sigma).
\\]
Thus an unbounded flat prior would yield an improper posterior under this likelihood; finite upper support materially shapes the high-H0 tail. This is a limitation of the current conditional-on-detection toy model, not automatically a coding error. It does not materially affect the H0=70 anchor, but high-H0 stress tests must be reported separately.

A nested event-count pilot (4/10/20 detections) indicates that more events suppress the asymptotic tail, though the 20-event H0=290 case remains weakly separated. These pilots are exploratory; they are not final calibration claims.

## 2026-12-06 update — expanded Paper 1 IPW replication launched

A new 300-replicate paired fixed-truth campaign has been launched in GitHub Actions:
- Run: `47657482050`
- 1,800 planned IPW cells: gamma ∈ {−1, 0, +1} × validation n ∈ {100, 500} × 300 paired parent/event realizations.
- H0 truth 70; four detected events; prior Uniform(20,300); same-event full-parent oracle replay.
- Quadrature order ladder 3,5,7,9 with independent child-artifact audits.
- The workflow is configured to upload all raw replicate artifacts to GitHub Actions and commit compact summaries/manifests to this research branch.

This campaign is intended to improve precision on the already observed directional misspecification effects. Until it completes and pairing/audits pass, no new estimator-performance claim is made. The default/main branch remains untouched.


## 2026-12-06 update — grouped validation of weight diagnostics

A five-fold grouped cross-validation was run on the 599 successful rows from the 100-replicate paired IPW/oracle campaign. Entire parent/event replicate groups were held out together. Adding log minimum catalogue Kish ESS and log maximum normalized weight to condition indicators increased out-of-sample AUC for 68% noncoverage by 0.094 (replicate-cluster bootstrap 95% interval [0.012, 0.174]); the 90% AUC gain was 0.081 ([−0.003, 0.168]) and the 95% gain was 0.047 ([−0.033, 0.134]). Brier and log-loss improvements were small and their cluster-bootstrap intervals included zero. Prediction of absolute IPW-minus-oracle median-bias error did not improve materially (MAE difference −0.009, 95% interval [−0.063, 0.044]).

Interpretation: these two diagnostics may help rank 68% interval failure risk, but they are not calibrated risk estimators and do not replace posterior coverage/calibration checks. This is exploratory 100-replicate evidence; the larger 300-replicate campaign should be used for replication. Results and raw grouped-CV predictions are archived under `raw_archive/2026-12-11_weight_diagnostic_grouped_cv_100rep/`.


## 2026-12-06 implementation correction — replicate-count generalization

During preparation of the 300-replicate campaign, I found that the existing same-event comparator had hard-coded assumptions of 100 oracle replicates and 600 IPW cells. The 300-replicate workflow was already running when this was identified, so its in-flight pairing step may fail on that old assumption even if both simulations complete. I have now generalized `compare_paper1_ipw_to_same_event_oracle.py` to infer the replicate count and expected cell count from the ledger, and generalized the oracle replay filename for future runs.

A recovery workflow, `.github/workflows/paper1-ipw-pairing-recovery-300rep.yml`, is prepared to download the completed 300-replicate run artifact, perform the corrected 1,800-cell pairing, run grouped diagnostic cross-validation, and archive compact paired evidence. The 300-replicate result will not be treated as validated until this recovery workflow reports PASS with zero parent/event mismatches.


## Live GitHub Actions runs (2026-12-06)

- `47655344872`: high-replication oracle campaign; currently running the paired prior-upper-bound sensitivity after completing the 14,000-replicate H0 sweep and the SBC/grid/PIT checks.
- `47657901884`: extended conditional calibration run; currently running the 7,000-replicate H0 sweep, followed by prior-support, event-count and exact likelihood-asymptote audits. Its archival step was corrected to rebase against the latest research branch and upload artifacts even if archival fails.
- `47657482050`: 300-replicate paired IPW/oracle campaign (1,800 cells); currently running the IPW simulation campaign. Its original pairing comparator had a 100-replicate hard-code, now fixed in the branch; a separate recovery workflow will verify pairing from the uploaded campaign artifact.
- `47658216876`: completed grouped five-fold diagnostic cross-validation on the 100-replicate paired IPW/oracle data; raw predictions, metrics and bootstrap intervals are archived in the research branch.

All work remains confined to `research/paper1-independent-artifact-audit-20261205`; `main` has not been modified.


## 2026-12-06 update — gamma-specific diagnostic cross-validation

A second five-fold grouped-CV experiment compared condition-only, global diagnostic, and gamma-specific diagnostic models on the 599 successful paired rows. The gamma-interaction model (allowing ESS/maximum-weight slopes to differ by curvature regime) reduced out-of-sample absolute IPW-minus-oracle median-bias MAE from 2.496 to 2.231 (replicate-cluster bootstrap 95% difference interval [−0.360, −0.176]) and RMSE from 3.191 to 2.855 ([−0.452, −0.228]). It increased noncoverage AUC by 0.083 for 68% intervals and 0.105 for 90% intervals, with bootstrap intervals excluding zero; Brier/log-loss improvements were not conclusive. The 95% noncoverage AUC improvement was not distinguishable from zero.

This suggests that weight diagnostics can be useful when their relationship with calibration error is allowed to depend on the misspecification regime, but no universal ESS/max-weight threshold is supported. Evidence remains exploratory at 100 replicate groups and requires replication on the 300-replicate campaign. Raw predictions and cluster-bootstrap draws are archived under `raw_archive/2026-12-13_weight_diagnostic_interaction_cv_100rep/`.
