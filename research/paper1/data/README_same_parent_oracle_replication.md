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
