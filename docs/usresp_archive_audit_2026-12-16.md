# Archive audit of the uploaded original artifact ZIPs (16 Dec 2026)

Audit script: `usresp_darksiren/audit_archives.py` (read-only; run with `python -I`; extracted copies in the scratchpad, originals untouched). Independent likelihood: `usresp_darksiren/hh_model.py`.

## 1. What was received
| Uploaded file | SHA-256 | Recorded digest (repo provenance doc, GitHub metadata) | Match |
|---|---|---|---|
| `60d8a4f6-host-prior-support-factorial.zip` (5,802,372 B) | `0e82705ebc2cb6808bb320a0b3e7e9b94a4d8fa2bcb9dd51cf567366fdcc4fab` | artifact 12695694723: `0e82705e…cc4fab` | **Yes** |
| `91c3937a-host-prior-support-factorial.zip` (5,802,372 B) | identical to the line above | same | **Yes (byte-identical duplicate of the previous file)** |
| `b15e360d-hidden-host-assumption-sensitivity.zip` (7,156,136 B) | `ee684f9ee3b59717f62c6149ea15e05cb0ea3bf2ff1703294e0b7006dc4b9ff8` | artifact 12696226361: `ee684f9e…c4b9ff8` | **Yes** |
| host-misspecification-sensitivity-surface (artifact 12696905126, `c2c2c485…1974974`) | **not received** (the prior-support zip was uploaded twice) | | not audited |

## 2. Content checks (both received archives)
| Check | Prior-support factorial | Hidden-host assumptions |
|---|---|---|
| per_run.csv rows | 86,400 (as recorded) | 105,600 (as recorded) |
| summary rows / paired or arm contrasts | 432 / 1,296 arm + 1,728 prior | 528 / 2,880 paired |
| unique observations (cell × replicate) | 21,600 | 9,600 |
| summary.csv recomputed from per_run.csv | all 432 rows matched; max abs diff 2.1e-14 (widths), counts and coverages identical | all 528 rows matched; max abs diff 1.4e-14 |
| sigma_mpc vs noise_fraction·c·0.03/H0 | exact (diff 0.0) | exact (diff 0.0) |
| 3,000 random rows: posterior median and 68/95% limits recomputed with my independent model (all arms, including assumed-fraction arms and prior bounds) | max diff 1.7e-10 (upper 95%); coverage flags identical | max diff 5.9e-12; coverage flags identical |
Conclusion: for these two archives the files are the recorded ones (hash match), their summaries follow from their raw rows, and a random sample of their posterior fits is reproduced by an independent implementation to numerical precision. **Not shown:** that every one of the 192,000 rows was recomputed (3,000-row random sample per archive only), that the observations themselves were generated from the recorded seed (I did not regenerate these two experiments), or anything about the surface archive, which has not been uploaded. The pre-correction (historical) archives were not supplied.
