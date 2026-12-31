# Independent backup verification — 2026-12-03 15:45 IST
**Status: PENDING (container-side verified; independent copies NOT yet verified).**
- Container-side: `/root/external_backup_20261203.tar.gz` (9,293,754 B) and `.sha256` present; recomputed SHA-256 = `2900f0d1dcd8b973632d00a5b1cd8893cb179257e77d4c91b7e63a3b5d8e7308` — **matches** the expected value. Both files were delivered to you through chat.
- Windows copy hash: **not yet provided**. Second-storage copy hash: **not yet provided**. Independent preservation is therefore **NOT claimed**.
## Steps for you (PowerShell)
1. Download both files from the chat file cards into e.g. `C:\Preserve\`.
2. `Get-FileHash C:\Preserve\external_backup_20261203.tar.gz -Algorithm SHA256` — must equal the hash above.
3. Copy to separate storage (external drive and/or a cloud account): `Copy-Item C:\Preserve\external_backup_20261203.tar.gz* E:\Backup\`.
4. `Get-FileHash E:\Backup\external_backup_20261203.tar.gz -Algorithm SHA256` — must equal the same hash. Optional listing test: `tar -tzf E:\Backup\external_backup_20261203.tar.gz | Measure-Object -Line` (expect 7,251+ lines incl. directories).
5. Paste the hash outputs here; I will record them in this file as VERIFIED only if all three are identical.
