# Hash Verification Report

Repository: https://github.com/vedantkushwah033-blip/dark-siren-cosmology-robustness
Branch: `archive/dark-siren-freebuff-complete-20261231`

## Initial Phase 1/2 archive verification (2026-12-31)

- Commit: `5358e80951824e137cbeceae4dfd7ca5662dd864`
- Fresh clone path: `C:/Users/vedant/AppData/Local/Temp/dark_siren_archive_verify`
- Result: `MATCH 3085`, `MISMATCH 0`, `MISSING 0`
- Archive had 3,085 files in manifest (3,086 including the manifest), about 86.1 MB.
- Log: `FREEBUFF_DARK_SIREN_PHASE3/archival/remote_verify.txt`.
- Exclusions: 67 files (40 third-party fulltexts, 23 caches/pyc, 2 private session logs, 2 nested `.git`); 3 files redacted for personal email addresses.

## Phase 3 update verification

This update adds `PHASE3_COMPLETION/` and refreshes the thematic directories, manifest and index. After push, a fresh clone is made and `HASH_MANIFESTS/verify_archive_hashes.py` is run. The result is recorded in `FREEBUFF_DARK_SIREN_PHASE3/archival/remote_verify_final.txt` and in `PHASE3_FINAL_COMPLETION_REPORT.md`.

No mismatch or missing file is accepted. If any hash differs, the file is investigated before completion is claimed.
