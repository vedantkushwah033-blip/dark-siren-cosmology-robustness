# 00 — Audit of Existing Work

**Date:** 2026-12-26.  
**Workspace root:** `C:\Users\vedant\.config\freebuff-desktop\local-projects\26e914f2-a7a6-4da2-9bf5-1f81fe7160a8`.  
**New research directory:** `finite-catalogue-research/` (created by this programme).  
**Existing directories inspected:** `hamilton-astronomy/`, `hamilton-breakthrough-worktree/`, `hamilton-prototype-audit-worktree/`, `hamilton-v1-foundation-worktree/`.

---

## 1. Bottom line

**The manuscript named in the mission, its supplementary material, source code, simulation outputs, derivations, figures and tables do not exist anywhere in this workspace.**

What exists is a different, prior programme called **HAMILTON** (`hamilton-astronomy`) about reliable scientific discovery under imperfect astronomical observation. Its own closure audit (dated 2026-12-23) records that the dark-siren project is **separate and not included in this workspace**. The HAMILTON package contains no astronomical model, no dark-siren likelihood, no simulation, no result table and no figure.

Therefore:

1. No existing manuscript claim can be audited against code or results, because no manuscript or code exists.
2. The only inputs to this mission are the title, the central question and the variance formula stated in the mission text. They are treated as an **unpublished working-manuscript specification**, not as a verified file.
3. This programme builds the statistical model, theory, simulations and validation from scratch in a new directory. It does not overwrite, edit, delete or commit any existing file.

---

## 2. Search evidence

### 2.1 File inventory

| Check | Result |
|---|---|
| `glob **/*.tex` | 0 files |
| Files named or containing `thinning`, `does not average out`, `dark siren`, `design-based` | 0 manuscript/source matches |
| `glob **/*.py` | 3 files, all HAMILTON scaffold: `src/hamilton/__init__.py`, `tests/test_package.py`, `tests/test_registers.py` |
| `glob **/*.csv` | 14 CSV files, all HAMILTON registers or audit lists |
| `glob **/*.{R,ipynb,json,yaml,yml,log,out,png,pdf}` | 0 files (only `pyproject.toml`) |
| Figures / tables of a dark-siren analysis | none |
| Simulation outputs / seeds / replicate manifests | none |

### 2.2 Git history across all worktrees

All four worktrees share the same 24-commit HAMILTON history (`git log --all`). Branches:

| Worktree | Branch | HEAD |
|---|---|---|
| `hamilton-astronomy` | `research/hamilton-foundation-phase-01` | `2debc94` |
| `hamilton-breakthrough-worktree` | `research/hamilton-breakthrough-investigation-20261222` | `c4a954d` |
| `hamilton-prototype-audit-worktree` | `research/hamilton-prototype-audit-20261222` | `8a5ebac` |
| `hamilton-v1-foundation-worktree` | `research/hamilton-v1-foundation-20261222` | `a8c72b7` |

- `git log --all --name-only` contains **no** path with `manuscript`, `thinning`, `catalog`, `siren`, `h0`, `simulat`, or `figure`.
- `git stash list` is empty in every worktree.
- No tags.

### 2.3 Existing HAMILTON content

- `README.md` states: "It does **not** yet contain an astronomical model, a simulation, an experiment, or scientific results."
- `src/hamilton/__init__.py` contains only `__version__ = "0.1.0"`.
- `tests/` contains 5 scaffold tests (package import/metadata and CSV schema checks). Run result: **5 passed**.
- `docs/research/programme_closure_audit/00_FINAL_PROGRAMME_COMPLETION_REPORT.md` records: **NO-GO / BLOCKED**; no dark-siren protocol, code, likelihood, posterior, simulation, provenance or results exist.
- `docs/research/programme_closure_audit/dark_siren/DARK_SIREN_BASELINE_PROTOCOL.md` records that the only dark-siren mention is line 58 of `assignment_05/STATUS_AND_INPUT_REGISTER.md`: "Keep HAMILTON separate from the dark-siren project."
- `docs/research/breakthrough_investigation/` contains the D1 estimated-weight / conformal-selection work. Its strongest theorem is marked **PROVED (conditional)** but the novelty verdict is **NO SUFFICIENTLY ORIGINAL CONTRIBUTION** (low novelty, direct synthesis).

---

## 3. Classification of claims in existing work

The table below classifies the main existing claims. Full row-level detail is in `01_CLAIM_EVIDENCE_LEDGER.csv`.

| ID | Claim | Status | Evidence |
|---|---|---|---|
| H01 | The repository contains no astronomical model, simulation, experiment or scientific result | VERIFIED | README, package shell, closure report |
| H02 | No dark-siren baseline, code, outputs or results exist in the workspace | VERIFIED | repository-wide search; closure report |
| H03 | The D1 conditional FDR bound under uniform weight error and contamination holds | PROVED (conditional) | `02_STRONGEST_SURVIVING_THEOREM.md`; full proof in D1 reports |
| H04 | D1 is not a sufficiently original contribution | VERDICT | `FINAL_ESTIMATED_WEIGHT_NOVELTY_VERDICT.md` |
| H05 | No manuscript or journal submission is justified under the documented gates | VERDICT | `MANUSCRIPT_AND_JOURNAL_READINESS.md` |
| H06 | The Python scaffold compiles and 5 scaffold tests pass | COMPUTATIONALLY VERIFIED | rerun in this audit: 5 passed |
| H07 | No observational validation exists | VERIFIED | repository inventory |
| H08 | No certified numerical dark-siren result exists | VERIFIED | absence of code/output |

No existing claim is classified as *unsupported* except the global novelty claim recorded as `UNKNOWN` in `CLAIM_EVIDENCE_REGISTER.csv` (C010), which is already explicitly marked unresolved.

---

## 4. Inconsistencies found

1. **Mission vs workspace.** The mission refers to "the complete manuscript" and "the current variance correction". Neither is present. No file contains the displayed variance formula or the title phrase.
2. **Prior closure vs mission.** The existing closure report states that no dark-siren definitions, code or results exist. The mission therefore cannot be an audit of existing dark-siren work; it must be a new programme.
3. **No code-claim mismatch exists**, because there is no scientific code and no manuscript.

---

## 5. Preservation and governance

- No tracked file was modified, staged, committed, merged, rebased, deleted or force-pushed.
- No branch was switched.
- `git status --short` in `hamilton-astronomy` was unchanged after the audit (only the pre-existing untracked HAMILTON audit folders).
- All new work is confined to the new directory `finite-catalogue-research/`.
- The existing Python test suite was rerun: 5 passed.

---

## 6. What was reconstructed for this programme

Because no manuscript file exists, the mission's stated objects were reconstructed as a formal candidate model in `02_FORMAL_MODEL.md`:

- A finite parent galaxy population with a finite, randomly sampled, incomplete catalogue shared by all events.
- A dark-siren likelihood functional of the catalogue measure.
- An estimator `Hhat` solving a score equation, converging (with a fixed catalogue) to a catalogue-dependent limit `H*(P_hat)`.
- The stated variance correction interpreted as the diagonal Horvitz–Thompson/Taylor-linearized estimator of the linearized catalogue variance.

The reconstruction is explicitly labelled as *mission-derived*, not as content recovered from a file. All claims about it in this programme come from new proofs and new simulations.
