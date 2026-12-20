# Replication A′ — results (executed 20 Dec 2026, after freeze commit 9db7ed38)

**Label: fresh re-implementation (new source code written from the protocol text and code listings in the owner's handover). It is not the original source.** See `PROTOCOL_FROZEN.md` for the pre-declared design, runs, hypotheses, comparison rule and deviations.

## Runs (both executed once; settings R=10000, F=100, S=100; Python 3.13.18, numpy 2.5.3, scipy 1.18.1, 2 cores)
| Run | Master seed | Role | Wall time | Failures |
|---|---|---|---|---|
| A′-1 | 20261221 (fresh) | primary | ≈5 min (one sandbox-induced restart at task 66/75, logged in `results_A1_seed20261221/restart_log.txt`; resumable runner skipped completed tasks, no code/design change) | 0 in all tasks (360,000 regen fits; fixed-frame and census fits; nested) |
| A′-2 | 20261210 (the seed recorded for the original) | comparison | 279 s | 0 |

## Verdicts on the pre-specified hypotheses (identical thresholds to the original)
| Hypothesis | A′-1 (new seed) | A′-2 (original seed) | Original (handover) |
|---|---|---|---|
| H1a regen HC0 within 0.02 of 0.95 | Supported 36/36 | Supported 36/36 | Supported 36/36 |
| H1b regen HC3 | Supported 36/36 | Supported 36/36 | Supported 36/36 |
| H2 regen FPC×HC0 <0.90 (f≥0.3) | Not supported 21/27 | Not supported 20/27 | Not supported 20/27 |
| H3a fixed, θ_F, FPC×HC0 | Not supported 33/36 | Not supported 32/36 | Not supported 32/36 |
| H3b fixed, θ_F, iid HC0 >0.97 | Not supported 26/27 | Not supported 26/27 | Not supported 26/27 |
A′-1 (independent seed) reproduces every qualitative conclusion; the H2/H3a failure counts differ by 1 (boundary cells, threshold at the analytic prediction — an inherited weakness of H2, kept unchanged on purpose).

## Comparison with the transcribed original table (rule: flag if |diff|>max(3 SE, 0.0006))
- A′-1: 14/288 comparisons flagged (4.9%); max |diff| 0.034 (fixed-frame cluster-SE quantity). With two independent runs each carrying MC error, ≈3–4% flags are expected by chance; consistent with sampling noise.
- A′-2: **0/288 flagged; max |diff| 0.0000 for all coverage columns (0.0005 for the variance ratio, a rounding of the transcription).** Nested covariance ratios averaged over the four evaluation points: 1.107 (misspecified), 1.148 (correct γ=0), 1.183 (correct γ=1) — the same as the handover (1.107, 1.148, 1.183).

## Hash-level evidence (what is and is not established)
- `results_A2…/cells.csv` SHA-256 begins **132e007de4d681ff** — equal to the hash recorded in the handover/manuscript Table 14 for the original `cells.csv`.
- `sha256sum *.npz | sha256sum` over the 75 A′-2 raw files begins **614b79684b47e250** — equal to the recorded hash of the original raw manifest.
Interpretation (careful): these are 64-bit prefixes quoted in the owner's text, not the original files; but a coincidence is negligible (~2⁻⁶⁴ each). They indicate that the new code, run with the original seed, regenerates byte-identical artefacts to those the original run recorded, i.e. the original computation is **reproducible**, and the recorded hashes are consistent with this code. Not matched / undetermined: `verdicts.txt` (my evaluator adds a nested section and a different header, hash e160eb49…) and the unit-test output file (38b6321f…; text formatting of the original unknown). The original source files themselves, `FREEZE.sha256`, protocol file and backup tarball remain unavailable, so the **code** is still labelled a re-implementation.

## Files
`results_A1_seed20261221/`, `results_A2_seed20261210/`: `cells.csv`, `verdicts.txt`, `run_log.txt`, `raw_manifest.sha256` (75 files each), `comparison_with_transcribed_original.txt`. Raw .npz (165 MB per run) are on branch `research/fpc-replication-A-raw-20261220` (if the push succeeded; see master report). `environment.txt`, `unit_tests_output.txt`, `FREEZE.sha256` (frozen before any run).
## Not claimed
No claim about real catalogues, Design I, penalised MAP, weight-level (Theorem 7) behaviour, or any novelty. Results are for one generator, one β, four evaluation points, synthetic data.
