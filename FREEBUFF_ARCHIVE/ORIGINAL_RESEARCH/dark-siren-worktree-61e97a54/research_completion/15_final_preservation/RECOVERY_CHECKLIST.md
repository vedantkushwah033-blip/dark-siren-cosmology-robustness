# Recovery checklist — NOTHING BELOW IS PRESERVED YET
Run on the Windows computer (PowerShell), read-only; do not modify originals.
1. **events.jsonl / session.db / workspace.yaml / checkpoints:** `Copy-Item -Recurse "C:\Users\vedant\.copilot\session-state\4033116e-929d-41ab-9903-de14ac6aed80" D:\recovery\session_4033...` then `Get-FileHash -Algorithm SHA256` on events.jsonl and session.db, and save the output. Close Copilot first if the file is locked; copy the db with any `-wal`/`-shm` files alongside it.
2. **`research_completion\14_session_preservation\`** (all of it, including COMPLETE_ARTIFACT_INVENTORY.csv, PRESERVATION_VERIFICATION_REPORT.md, the 127-entry SHA256 manifest, patches, source snapshots): zip it and hash the zip.
3. **Editor buffers:** copy `%APPDATA%\Code\Backups`, `%APPDATA%\Code\User\workspaceStorage`, `%APPDATA%\Code\User\History`; list any VS Code windows with unsaved (dot) tabs and save them as new files (Save As, new names — do not overwrite).
4. **Windows temp / OpenCode worktrees:** `%TEMP%`, `%LOCALAPPDATA%\Temp`, and the OpenCode worktree folders — provide directory listings first (`Get-ChildItem -Recurse | Select FullName,Length,LastWriteTime | Export-Csv`).
5. **Git state on Windows:** `git rev-parse --show-toplevel; git branch -vv; git rev-parse HEAD; git status --porcelain; git worktree list; git log --oneline -10`.
6. Place everything in one folder and either attach it, or link the desktop app so I can read it.
