# 00 — Preflight audit and execution ledger

Date: 2026-12-29. Mission workspace: `finite-catalogue-research/mission_20261229/`.

## 1. What was found

- The Paper 1 development directory is `finite-catalogue-research/` (untracked, not a git repository). It contains an earlier research dossier numbered 00–14, old source code (`code/sim_core.py`, `code/run_experiments.py`, check scripts and logs) and old results under `results/`.
- The earlier dossier has **no mission-status file and no task list** for this thinning-noise title. That is a documentation gap in the prior work.
- A separate git branch exists at `origin/research/paper1-independent-artifact-audit-20261205` (read via `git show`, no branch switch). Its Paper 1 title is different: "Robust Galaxy-Host Reconstruction for Dark-Siren Cosmology under Catalogue Incompleteness". It is historical context only and is **not** merged or reused here.
- Repository state was recorded before work: main clone `dark-siren-cosmology-robustness`, branch `main`, HEAD `c0b2e83fdee072a5a26c56985d3b50d2c47e4069`, clean. Worktree `dark-siren-worktree-61e97a54` was detached at HEAD `61e97a54ff679d741fc32812eac2d9829d20ad76` with pre-existing untracked directories. Modular worktree `modular-calibration-worktree-5afeaa0d` was detached at `5afeaa0d...` with its earlier tier-0 outputs.
- Machine/environment and SHA-256 hashes of old top-level files, old code and status files are in `results/preflight_env.json`. Environment: Python 3.15.2, numpy 2.5.4, scipy 1.18.1, pandas 3.1.0, matplotlib 3.11.2.
- No observational galaxy catalogue or gravitational-wave data file was found that belongs to this thinning-noise analysis. All validation in this mission is **synthetic only**.
- Earlier output classification (from reading old dossier 00–14, old check logs and code):
  - **Verified within the old dossier (re-checked independently here):** formal model, score/influence algebra, old implementation internal checks (`check_core*.py` outputs), fixed-parent Bernoulli simulation results A/B/C/G, and the old failed-fit and coverage behaviour in E/H.
  - **Provisional / limited:** old superpopulation B2 result (R=4000) because it tests an FPC question with one replication setting; old nonlinear/linear ratios G have MCSE about 0.06 and cannot resolve differences below that.
  - **Known reproducibility gap:** an overwritten preliminary clustered-experiment run is not archived; old `log_C800.txt` is empty. Those values are treated as unverified and are not used as evidence.
  - **Superseded for this mission:** old NO-GO decision is treated as prior evidence, not as the new verdict; the new verdict must follow Stages IV–VII.
  - **Not independently verified before this mission:** no external prior-art full texts, no observational validation, no independent implementation.

## 2. Preservation rules followed

- No branch switch, no commit, no push, no merge/rebase, no file deletion/rename, no overwrite of old manuscripts or old results.
- New work lives only in `finite-catalogue-research/mission_20261229/` (`code/`, `results/`, reports at mission root).
- Random seeds and numerical tolerances are recorded in every script and result JSON.
- Failed fits are retained and counted as misses where coverage is reported.

## 3. Execution ledger (summary; machine-readable copy in `EXECUTION_LEDGER.csv`)

| Task | Status | Evidence |
|---|---|---|
| Preflight environment/hash capture | complete | `results/preflight_env.json` |
| Stage I literature and novelty audit | complete (with access limits) | `01_PRIOR_ART_AND_ORIGINALITY_AUDIT.md`, `01_LITERATURE_MATRIX.csv` |
| Stage II independent mathematics | complete | `02_INDEPENDENT_MATHEMATICAL_RECONSTRUCTION.md` |
| Stage III independent implementation | complete | `code/core.py`, `code/stage3_reproduction.py`, `results/stage3_reproduction.json` |
| Stage IV N_p x n_e experiment | running / then reported | `code/stage4_scaling.py`, `results/stage4_*` |
| Stage V clustered estimators | running / then reported | `code/stage5_clustered.py`, `results/stage5_*` |
| Stage VI synthetic stress tests | running / then reported | `code/stage6_stress.py`, `results/stage6_*` |
| Stage VII six questions and decision | pending | `07_FINAL_CONTRIBUTION_AND_GO_NO_GO_ASSESSMENT.md` |
| Stage VIII manuscript package | conditional on Stage VII | decision-dependent |

## 4. Next executable task

Run and inspect `stage4_scaling.py`, `stage5_clustered.py`, `stage6_stress.py`; check all failed fits and Monte Carlo errors; write reports 03–06; then Stage VII decision.
