# Windows recovery report — status: PENDING (nothing received)
No Windows material has been provided, so every item below is **NOT PRESERVED / INACCESSIBLE** from this container.
| Item | Status | Needed from you |
|---|---|---|
| Copilot session folder `…\.copilot\session-state\4033116e-929d-41ab-9903-de14ac6aed80` (events.jsonl, session.db + -wal/-shm, workspace.yaml, checkpoints) | PENDING | folder copy + hashes |
| `research_completion\14_session_preservation\` (inventory, reports, 127-entry manifest, patches) | PENDING | zip + hash |
| VS Code `%APPDATA%\Code\Backups`, `User\workspaceStorage`, `User\History` | PENDING | copies; note unsaved tabs |
| OpenCode worktrees, `%TEMP%`, `%LOCALAPPDATA%\Temp` | PENDING | listings first, then selected files |
| Git: branch, HEAD, status, log, worktrees | PENDING | command output |
## Safe collection commands (read-only on originals; run with VS Code/Copilot closed if files are locked)
```
$d="C:\Preserve\windows_evidence"; New-Item -ItemType Directory $d
Copy-Item -Recurse "C:\Users\vedant\.copilot\session-state\4033116e-929d-41ab-9903-de14ac6aed80" "$d\copilot_session"
Get-ChildItem -Recurse "$d\copilot_session" -File | Get-FileHash -Algorithm SHA256 | Export-Csv "$d\copilot_session_hashes.csv"
Copy-Item -Recurse "<repo>\research_completion\14_session_preservation" "$d\14_session_preservation"
Copy-Item -Recurse "$env:APPDATA\Code\Backups" "$d\vscode_Backups"
Copy-Item -Recurse "$env:APPDATA\Code\User\workspaceStorage" "$d\vscode_workspaceStorage"
Copy-Item -Recurse "$env:APPDATA\Code\User\History" "$d\vscode_History"
Get-ChildItem -Recurse $env:TEMP,"$env:LOCALAPPDATA\Temp" -ErrorAction SilentlyContinue | Select FullName,Length,LastWriteTime | Export-Csv "$d\temp_listing.csv"
cd <repo>; git rev-parse --show-toplevel; git branch -vv; git rev-parse HEAD; git status --porcelain; git worktree list; git log --oneline -20 | Tee-Object "$d\git_state.txt"
Compress-Archive -Path $d -DestinationPath C:\Preserve\windows_evidence.zip; Get-FileHash C:\Preserve\windows_evidence.zip
```
Copy with `Copy-Item` only (never Move/Remove); copying SQLite files with their -wal/-shm companions preserves uncommitted writes. Send the zip (or link the desktop app) and the zip's hash.
