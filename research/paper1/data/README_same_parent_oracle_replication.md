# Paper 1 — same-parent oracle replication data

Files in this directory preserve the new 2,000-realization follow-up and exact replay outputs.

## 2,000 new event realizations

- `2026-12-05_same_parent_oracle_replicates.csv.gz.base64` is a base64-encoded gzip-compressed CSV.
- Decode and decompress with:

```python
import base64, gzip
from pathlib import Path
encoded = Path("2026-12-05_same_parent_oracle_replicates.csv.gz.base64").read_text()
Path("2026-12-05_same_parent_oracle_replicates.csv").write_bytes(
    gzip.decompress(base64.b64decode(encoded))
)
```

- The decompressed CSV has 2,000 rows and columns: parent_replicate, event_replicate, median_bias, covered68, covered90, covered95, width68.
- CSV SHA-256 (rounded to four decimal places): `a94d8d44b93faf9b36ea6ebc0317a106ea41b7f1c0ef460a574c3cb17843a9d6`.

## Parent-level and aggregate data

- `2026-12-05_same_parent_oracle_parent_summary.csv`: 100 parent-level summaries.
- `2026-12-05_same_parent_oracle_replication_summary.json`: aggregate metrics and parent-cluster bootstrap intervals.
- `2026-12-05_exact_replay_original_100_parent_oracle.csv`: exact replay of the original 100 parent/GW streams.

## Reproduction scripts

- `scripts/run_paper1_same_parent_oracle_replication.py`: generate the 2,000 new event realizations.
- `scripts/replay_paper1_original_parent_oracle.py`: replay the exact original 100 parent and event streams, and compare 281- and 561-point H0 grids.

All analyses are synthetic and belong exclusively to Paper 1. The new 2,000-event follow-up uses the same parent seed mapping but new event draws; it is not a replay of the original event samples.

## Second independent 2,000-event stream and pooled 4,000-event results

- `2026-12-05_same_parent_oracle_replicates_seed9910000.csv.gz.base64` stores the second independent 2,000-row follow-up. Decode it with the same Python snippet above.
- Its decompressed CSV SHA-256 (rounded to four decimal places): `a634c06f57ee360451be819861870eed59d028e1f3a1be08745ed3d521d644b0`.
- `2026-12-05_same_parent_oracle_seed9910000_summary.json` stores the second stream's metrics.
- `2026-12-05_same_parent_oracle_4000_summary.json` stores pooled results from both 2,000-event streams.
- `2026-12-05_same_parent_oracle_4000_parent_summary.csv` stores the 100 parent-cluster summaries for all 4,000 event sets.
- The GitHub Actions workflow is configured to rerun the exact 100-stream replay and both 2,000-event streams and upload all raw artifacts (90-day artifact retention).

## Data-quality correction — 2026-12-05

**Use GitHub Actions run 47487272674 / artifact 15919121026 as the authoritative 4,000-event follow-up.**

An earlier notebook-only first 2,000-event stream used event seeds `8810000 + parent_replicate*10 + event_replicate` for 20 events per parent. Because the parent stride was 10 but the within-parent index ran 0–19, event RNG seeds collided across different parent populations. The associated notebook-only first-stream raw file and its earlier pooled 4,000-event aggregate are retained as an audit trail but are **invalid for primary inference**. The file `2026-12-05_same_parent_oracle_replication_summary.json` has been updated to mark that run invalid.

The earlier notebook-only second stream used unique per-event seeds and is an exploratory independent run, but it is superseded by the reproducible GitHub Actions stream with one sequential RNG stream per parent.

The authoritative GitHub Actions artifact contains:
- exact original 100-event-stream replay;
- 2,000 event sets with stream seed base 8,810,000;
- 2,000 event sets with stream seed base 9,910,000;
- replicate-level CSVs, parent summaries, aggregate summaries and SHA-256 manifests.

The reproducible pooled result is 66.8% 68% coverage (parent-cluster bootstrap 95% interval 65.2%–68.4%), not the invalid notebook-only 64.475% result. Do not use the latter.

The event-count sensitivity files for 8, 16 and 32 events per set were generated with non-overlapping event RNG seeds, but remain exploratory until reproduced by the expanded GitHub Actions workflow.

## Full raw synthetic inputs and observations

The current versions of both reproducibility runners also write:
- `parent_population.csv`: every parent galaxy redshift and base host weight for each parent replicate.
- `event_observations.csv`: every detected event distance, event index, and (for new follow-ups) latent host index/redshift.
- `replicates.csv`: posterior summaries and interval-coverage indicators.
- `parent_summary.csv`, `summary.json`, and `manifest.json`.

The expanded workflow uploads these files for the exact original replay, both four-event follow-ups, and the 8-, 16-, and 32-event sensitivity experiments. These complete raw outputs are retained in GitHub Actions artifacts; the source scripts and derived aggregate summaries are committed on the research branch.

## Event-count sensitivity

The first GitHub Actions event-count sensitivity run is `47488442308`, artifact `15919742396`. It contains the exact original replay, both four-event follow-ups, and 8-, 16-, and 32-event-per-set experiments. The summary table committed at `2026-12-05_event_count_sensitivity_summary.csv` includes parent-cluster bootstrap intervals. The 16-event coverage result (0.62) is being independently replicated with a second event-seed stream before interpretation.

## Derived reproducible diagnostics

- `scripts/audit_paper1_selected_event_pit.py` computes the marginal selected-event PIT from parent populations and detected distances, with parent-cluster bootstrap intervals.
- `scripts/summarize_paper1_event_count_streams.py` pools independent event-count streams and computes parent-cluster uncertainty.
- `2026-12-05_selected_event_pit_summary.json` records the 16,000-event PIT audit.
- `2026-12-05_event_count_bias_scaling_exploratory.json` and `2026-12-05_event_count_bias_parent_means.csv` record an explicitly exploratory bias-versus-event-count analysis.
- `2026-12-05_event_count_16_pooled_1200_summary.json` records the pooled first and second 16-event streams. A third independent 16-event stream is currently running.

## Permanent GitHub raw archive

The full raw oracle and event-count artifact from workflow run `47490719784` (artifact `15920259030`) is permanently committed under:
`research/paper1/raw_archive/workflow_run_47490719784/`

This archive contains all raw parent populations, detected-event observations, replicate-level posterior summaries, the selected-event PIT values, and reproducible pooled four-event and three-stream 16-event summaries.

The paired original IPW-oracle comparison from workflow run `47492103132` (artifact `15920439827`) is permanently committed under:
`research/paper1/raw_archive/workflow_run_47492103132/`

The original 475.7 MB IPW campaign artifact (run `44411667480`, artifact `14485703115`) remains available as a GitHub Actions artifact; it is not copied into Git history due to its size.
