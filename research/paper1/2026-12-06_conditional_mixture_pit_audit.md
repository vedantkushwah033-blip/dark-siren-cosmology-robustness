# Paper 1 — Conditional detected-distance PIT audit

**Date:** 2026-12-06  
**Branch:** `research/paper1-independent-artifact-audit-20261205`  
**Workflow run:** `47644900720`  
**Job:** `146067465956` (`reconcile`, success)  
**Head commit:** `f907d2289b42a7f598d360d9bd7f04ba8c05ebae`

## Question

Does the detected-distance generator actually produce observations from the same finite-parent, selection-conditioned mixture represented by the oracle likelihood?

This is a data-generator/likelihood consistency check at the known true H0, not a posterior SBC test and not an inclusion-model test.

## Method

For each of the 10 fixed parent populations, I generated 200 independent detected four-event sets using the same seed rule as the 2,000-replicate parent-oracle experiment. This yields 8,000 detected distances.

For each generated distance d, I evaluated the exact conditional mixture CDF at true H0:

[
F(dmid H_0,D=1)=
rac{sum_i b_i{Phi[(d-mu_i)/sigma]-Phi[(d_{m th}-mu_i)/sigma]}}
{sum_i b_iPhi[(mu_i-d_{m th})/sigma]},
quad mu_i=cz_i/H_0.
]

If the sampler and conditional mixture likelihood agree, these PIT values should be Uniform(0,1), subject to Monte Carlo variation.

## Results

| Diagnostic | Result |
|---|---:|
| Detected distances | 8,000 |
| PIT mean | 0.49816 |
| PIT variance | 0.08296 |
| Uniform target mean / variance | 0.5 / 0.08333 |
| Overall KS statistic | 0.00802 |
| Overall KS p-value | 0.67889 |
| Minimum / maximum parent-specific KS p-value | 0.01016 / 0.91769 |

The overall PIT quantiles are close to uniform quantiles: 1% = 0.00930, 5% = 0.04884, 16% = 0.15852, median = 0.49984, 84% = 0.83542, 95% = 0.94846, and 99% = 0.99063.

One of ten parent-specific KS tests has p=0.0102. These are unadjusted exploratory tests; with ten parent-level tests, this isolated result is not strong evidence of a systematic parent-specific failure. The pooled PIT test shows no detectable departure from uniformity.

## Interpretation

The conditional detected-distance generator and the exact finite-parent mixture CDF are empirically consistent in this 8,000-event diagnostic. This makes a gross mismatch between the event sampler and the selection-conditioned distance distribution less likely as the cause of the 4-event posterior undercoverage.

Combined with the 281-versus-561 grid audit (identical coverage classifications and maximum median shift 0.0139), two simple explanations are now disfavoured:
1. coarse H0-grid resolution;
2. an obvious mismatch between the detected-distance sampler and the stated conditional mixture distribution.

This does **not** prove posterior calibration. The 68% posterior interval coverage remains 0.642 in the 2,000-replicate experiment. Further Paper 1 work should examine finite-event Bayesian coverage under the chosen H0 prior, event-count conditioning, parent-frame effects, and host-rate assumptions. Do not label this PIT check as SBC.

## GitHub artifact and checksums

Artifact:
- ID: `15986101274`
- Name: `paper1-parent-oracle-reconciliation-2026-12-05`
- Size: 518,944 bytes
- GitHub SHA-256: `66f057154121a170f7615d486aa7789c6065d35b218e31e3211e1acf14c8025d`
- Expiry: 2027-03-06

I downloaded the artifact and independently verified all three output manifests. The PIT files contain 8,000 event rows and 10 parent summaries. Their hashes are:
- `conditional_mixture_pit_events.csv`: `f8e5011ed82a222368f15e3772d34008d571a92716da4533b9b9aa3a248b3503`
- `conditional_mixture_pit_parent_summary.csv`: `bbbc4a7ec413d3e83a0f701302bb7b3d906055ab7742bc16862042fae5f1535d`
- `conditional_mixture_pit_summary.json`: `d62d08c3550399c88ea6c05dbe6226fcedb7bcb233e8af455dff4d0a8d26c817`

The complete event-level PIT output is archived in the GitHub Actions artifact for 90 days. Summary JSON and parent summary are committed separately.

## Reproducibility

- Script: `scripts/audit_paper1_conditional_mixture_pit_2000.py`
- Workflow: `.github/workflows/paper1-parent-oracle-reconciliation.yml`
- Artifact download, row counts, and checksums: verified.
- No changes to `main`.
