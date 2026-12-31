# Paper 3 Original File Recovery Ledger

## 1. Search performed

Exhaustive search of all Git refs/objects across three repositories and worktrees. Full output: `results/p3_recovery_search.txt`.

## 2. What was searched

- `dark-siren-cosmology-robustness` (main, clean at c0b2e83).
- `dark-siren-worktree-61e97a54` (detached at 61e97a54, untracked audit dirs).
- `modular-calibration-worktree-5afeaa0d` (detached at 5afeaa0d, untracked audit dirs).
- All Git objects (including dangling) via `git fsck --unreachable` and `git rev-list --all --objects`.

## 3. What was found

| item | status |
|---|---|
| `p3_estimator_limits.py` | NOT FOUND |
| Original Paper 3 manuscript | NOT FOUND |
| `75/4000` output data | NOT FOUND |
| Dangling Git objects with these | NOT FOUND |
| Preserved Paper 3 audit (reports, CSVs, figures) | FOUND in worktree `programme_20261226/PAPER3_FINAL_COMPLETION_20261226/` |

## 4. Conclusion

Original Paper 3 files and `75/4000` result are missing and unrecoverable from the current workspace. Do not cite `75/4000` as reproduced. The new `81/4000` result is not a reproduction. Preserved audit material remains available for verification.