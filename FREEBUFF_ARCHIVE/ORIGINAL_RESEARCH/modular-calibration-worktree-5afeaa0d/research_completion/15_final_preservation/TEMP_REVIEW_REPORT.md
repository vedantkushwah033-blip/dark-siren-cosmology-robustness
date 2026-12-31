# Review of the 8,371 flagged temporary files
Disposition in `TEMP_REVIEW_DISPOSITION.csv` (every file); archive manifest in `TEMP_UNIQUE_ARCHIVE_MANIFEST.csv`.
| Disposition | Files |
|---|---|
| Unique candidate, copied to `/root/external_backup_20261203/temp_unique_archive/` (my earlier audit/paper outputs outside the repo, plus this session's transcript) | 6,410 (6,409 hash-verified; 1 = the live session transcript, which grew while copying — not an error; a fixed snapshot is in `session_copy/`) |
| Same content already in the repo (by SHA-256) | 408 |
| pytest/tmp runtime output, regenerable, not archived | 1,114 |
| Tool/session logs under /tmp/claude-0 and /root/.claude/tasks, not archived | 425 |
| Earlier backup folder (already archived elsewhere) | 5 |
| Manually reviewed small files (`/tmp/cm.txt` COMPLEX_MATHS extract, `/tmp/v11*.json`, `/tmp/x.json`) — copied to `temp_unique_archive/tmp_manual/`; `/tmp/ruby-build*.log`, `/tmp/claude-code.log`, a synced skill file — unrelated | 9 |
Limits: the "unique" test is by byte hash against the repo and by path, not scientific judgement; many of the 6,410 are generated outputs of earlier ASA/FPC work, and none came from the Windows machine. Originals untouched; copies are in the backup area, not inside the repo.
