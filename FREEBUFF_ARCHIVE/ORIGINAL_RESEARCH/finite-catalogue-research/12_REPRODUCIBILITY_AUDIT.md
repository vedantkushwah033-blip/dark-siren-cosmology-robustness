# 12 — Reproducibility Audit

**Date:** 2026-12-26.  
**Scope:** `finite-catalogue-research/` (new work only). Existing HAMILTON files were not modified.  
**Rule:** results are reproducible only from the files listed here; earlier overwritten runs are flagged.

---

## 1. Summary

- All analyses in `finite-catalogue-research/` were run from the code in `code/` with fixed seeds and saved to `results/`.
- All eight experiment tables plus check outputs and SHA-256 hashes are present.
- No result requires real data; all data are synthetic and generated deterministically from the recorded seeds.
- One preliminary run was overwritten (the original failed cluster design in Experiment E). Its values are quoted in `09`/`07` as a boundary warning but are **not** archived as a CSV and cannot be reproduced from the current code. See §6.
- Existing `hamilton-astronomy` repository: `git status --short` shows only the two pre-existing untracked documentation directories (`docs/research/breakthrough_investigation/`, `docs/research/programme_closure_audit/`). No tracked file changed; no commit, branch switch, merge, rebase, stash or deletion was made by this programme.

---

## 2. Environment

| Item | Value |
|---|---|
| Python | 3.15.2 (MSC v.1951 64-bit) |
| NumPy | 2.5.4 |
| SciPy | 1.18.1 |
| pandas | 3.1.0 |
| OS / shell | Windows; Git Bash |
| Random generator | `numpy.random.default_rng` (PCG64), fixed seeds |
| Working directory | `finite-catalogue-research/code/` |

Exact bit-for-bit reproduction requires the same NumPy/SciPy versions and platform (numerical quadrature, root finding and RNG are deterministic given these). Cross-version differences should be small but are not tested.

---

## 3. File inventory

**Deliverables (15):** `00_EXISTING_WORK_AUDIT.md`, `01_CLAIM_EVIDENCE_LEDGER.csv`, `02_FORMAL_MODEL.md`, `03_COMPLETE_PRIOR_ART_REVIEW.md`, `04_NOVELTY_COMPARISON_MATRIX.csv`, `05_THEOREM_STATEMENTS.md`, `06_COMPLETE_PROOFS.md`, `07_COUNTEREXAMPLES_AND_LIMITATIONS.md`, `08_NEW_INFERENCE_METHOD.md`, `09_SIMULATION_PROTOCOL.md`, `10_SIMULATION_RESULTS.md`, `11_REALISTIC_ASTRONOMICAL_VALIDATION.md`, `12_REPRODUCIBILITY_AUDIT.md` (this file), `13_JOURNAL_READINESS_REPORT.md`, `14_FINAL_GO_NO_GO_DECISION.md`.

**Code:** `sim_core.py`, `run_experiments.py`, `check_core.py`, `check_core2.py`, `check_core3.py`, `check_scaling.py`, `diag_H.py`.

**Results:** `A_fixed_catalogue.csv`, `A_Hstar_distribution.csv`, `B_growing_populations.csv`, `B2_superpopulation.csv`, `C_completeness.csv`, `D_unequal_pi.csv`, `E_dependent_designs.csv`, `E_dependent_designs_raw.csv`, `G_nonlinearity.csv`, `G_event_remainder.csv`, `H_realistic_mock.csv`, plus logs `log_*.txt`, check outputs `check_*.txt`, and `SHA256SUMS.txt`.

---

## 4. Seeds

| Script / experiment | Seed |
|---|---|
| A | 1001 |
| B | 2002 |
| B2 | 2202 |
| C | 3003 |
| D | 4004 |
| E (strata and cluster) | 5005 / 5105 |
| G (nonlinearity / event remainder) | 7007 / 7707 |
| H (parent construction / replicates) | 8008 / 8808 |
| diag_H.py | 8808 |

Seeds are hard-coded in `run_experiments.py` and `diag_H.py`; no seed was changed after observing results except that the final E cluster design uses the recorded seed 5105 with the revised design described in `09` §5.

---

## 5. Commands and outputs

From `finite-catalogue-research/code/`:

```bash
python check_core.py > ../results/check_core.txt
python check_core2.py > ../results/check_core2.txt
python check_core3.py > ../results/check_core3.txt
python check_scaling.py > ../results/check_scaling.txt
python run_experiments.py A > ../results/log_A.txt 2>&1
python run_experiments.py B > ../results/log_B.txt 2>&1
python run_experiments.py C > ../results/log_C.txt 2>&1
python run_experiments.py D > ../results/log_D.txt 2>&1
python run_experiments.py E > ../results/log_E.txt 2>&1
python run_experiments.py G > ../results/log_G.txt 2>&1
python run_experiments.py H > ../results/log_H.txt 2>&1
python run_experiments.py B2 > ../results/log_B2.txt 2>&1
python diag_H.py
```

Defaults in `run_experiments.py` now match the reported tables: `exp_C(R=800)`, `exp_B2(R=4000)`, `exp_B(R=400)`, `exp_A(R=600)`, `exp_D(R=500)`, `exp_E(R=500)`, `exp_G(R=600)` and event remainder `R=300`, `exp_H(R=400)`. `python run_experiments.py all` runs A, B, B2, C, D, E, G, H in sequence (`G` includes both nonlinearity and event remainder). It does not run the check scripts or `diag_H.py`.

**Log gap (minor):** the last C run was invoked through `python -c "...exp_C(R=800)"` and saved only the CSV; `log_C800.txt` is empty because the DataFrame was not printed. The reported numbers are in `C_completeness.csv`. Likewise `log_B2.txt` from the `run_experiments.py B2` path contains only the printed summary. These do not affect the result tables.

**Approximate runtimes observed:** check_scaling ≈ 103 s; B ≈ 60 s; D ≈ 13 s; E ≈ 9 s; G ≈ 109 s; H ≈ 19 s; B2 at R=800 ≈ 8 s (higher at R=4000); A several minutes; C at R=800 about 2–3 minutes. Runtimes are not part of the results.

---

## 6. SHA-256 hashes and overwritten-run disclosure

`results/SHA256SUMS.txt` contains the current hashes. Code hashes:

```
e09ee0e82ef70328cdc3d6a004d05f1b8d918be2ce64c22cb9bc8b97c5cf55ca  code/check_core.py
7d0ecab0207aa72084677e3369fa1a7c2f4ad62aa73b7b7860a1fe6c0c42e615  code/check_core2.py
425dfa3d0feca970e7e4b430bd621b2d73468f357568a9391a182ed3a074c214  code/check_core3.py
c236118d8783d7008f5d3fec0ce6ba482c221d9b3a994ae3ea423fed6fae4ae8  code/check_scaling.py
b80fbc272f010fe4f15642a999cfc8b8df74654cb1fa2c9b4c65d0197a240069  code/diag_H.py
7e2547e8770ee5d6ed59b62e293ffb8c4c427b17e211adde53bbd30c021bf063  code/run_experiments.py
f547e6a4525b31c6bee982e30eca8e92f0fc1109f6cf0bf2ab9a6ba9af4def5d  code/sim_core.py
```

Result hashes:

```
d54525d9d8ead211a8f57279f4499ccb73d4e0e5e01e091705015a89a2b9da87  results/A_Hstar_distribution.csv
8a7d5922f26de783653bfcf02d6aa4f902b5d67d3286230dea14f4088d10e4d7  results/A_fixed_catalogue.csv
e26a69ed4a4f96c826f1485879ddba3d7d4659015433d313370e4e48cea410fc  results/B2_superpopulation.csv
dcd337b0a0f9142cdc01f6bd9916245afd27f618ede23532d862162e451b8350  results/B_growing_populations.csv
ba3db0610587adac38f557255d39b51e6f0354c9eeb28de9a7e86ef828785a31  results/C_completeness.csv
b035b7167c7b26e888e3f6a728414c8b0dc2e14dfb6d5cf37d3e02d38b05ffa1  results/D_unequal_pi.csv
5a9e76202264cfa1a42f8886e85b2570abd081fbb98d67bc6cb53fdaf5c21a00  results/E_dependent_designs.csv
25da2eb9aac50635eabb8c7a34eb33f300b4eddc62ebf6090272caf8e7c3ee60  results/E_dependent_designs_raw.csv
ede04e1164adbe35c28f1ccf32008609ef2748c6621d727ebe7a09f1fe59339d  results/G_event_remainder.csv
b3619378f5a369f8d60656c8b4fa0a348710c5316c337db7b3bc95e054d7c691  results/G_nonlinearity.csv
14a2dfff99700514d08d28fe739c452b02f70d4251610aa8dc74e669d99169af  results/H_realistic_mock.csv
```

**Overwritten run disclosure.** The first Experiment E cluster design used \(M=50\) clusters of size \(m=32\), \(\pi=0.4\); it produced degenerate selected histograms with many empty bins, and its output CSV was later overwritten by the revised design (\(M=400\), \(m=4\), \(\pi=0.5\)). Values quoted for the failed design in `09` §5 (mean 66.6, empirical variance 31.8, coverage 0.744) and in the note in `07` §8 come from the earlier console log and cannot be reproduced from the current code/hashes. They are included only as a methodological warning, not as evidence for any claim. A fully reproducible version would archive every run under a distinct filename; that was not done for this preliminary run. This is a known reproducibility gap and is recorded in `13` §6.

---

## 7. Verification checks (ran in this audit)

### 7.1 Core checks

- `check_core.py`: score at \(H_0\) is \(-1.10\times10^{-5}\); \(\sum p\phi=-2.2\times10^{-16}\); analytic vs finite-difference influence \(-20.396996\) vs \(-20.398073\) (relative difference \(5.3\times10^{-5}\)); event variance \(1.378\); empirical variance of \(H^*(\hat q)\) \(1.126\); oracle linearised \(V_{\rm cat}\) \(0.613\), SD \(0.783\). The default quadrature order in `check_core.py` is 16, giving \(H^*(p)=69.9885\); higher orders in `check_core2.py` give \(69.9984\) (nq=40), and `check_core3.py` gives \(70.000113\) with nq=32, matching the value used in the experiments (`population_event_arrays(..., nq=32)` yields \(H^*=70.0001\)). The small discrepancy at nq=16 is quadrature error, not a model error.
- `check_core2.py`: with fixed parent \(N=1500\), empirical \(\operatorname{Var}(H^*)=0.6457\), mean plugin \(V_{\rm cat}=0.6185\) (ratio to empirical 0.958); fixed-parent oracle \(0.6236\). The plugin is close to the empirical and oracle values within Monte Carlo noise.
- `check_core3.py`: \(H^*(p)=70.000113\); empirical \(\operatorname{Var}(H^*)=0.6418\); mean plugin \(0.6570\) (ratio 1.024); oracle linearised \(0.6236\) (ratio 0.972); MCSE of variance \(\approx0.0454\). Both ratios are within Monte Carlo error of 1.
- `check_scaling.py`: nonlinear/linear variance ratios for \(N=1500,3000,6000,12000\) are \(1.034,1.019,1.005,0.999\); oracle/linear ratios \(0.953,0.964,0.971,1.031\). The excess nonlinear variance decreases toward 1 as \(N\) grows, consistent with an \(O(N^{-1})\) remainder. Runtimes ≈25.6 s per \(N\).

These are code and algebra checks; they do not establish the external validity of the dark-siren model or any observational claim.

### 7.2 Main result sanity checks

- All result CSVs are non-empty and have the expected columns; no failed/NaN cells remain in the summary tables.
- `A_fixed_catalogue.csv` has 4 rows (\(n_e=100,300,1000,3000\)); `B_growing_populations.csv` 6 rows; `B2_superpopulation.csv` 1 row with 4000 reps; `C_completeness.csv` 5 rows with 800 reps; `D_unequal_pi.csv` 5 variants; `E_dependent_designs.csv` 2 designs; `G_nonlinearity.csv` 4 configurations; `G_event_remainder.csv` 4 sample sizes; `H_realistic_mock.csv` 3 variants.
- Key cross-checks reported in `10`: B2 empirical variance \(2.428\) vs no-FPC sum \(2.456\) and FPC sum \(2.032\); E cluster ratio \(0.249\approx1/4\), correct coverage \(0.952\); A design coverage \(0.95\) across \(n_e\), event coverage falls to \(0.807\); H design coverage \(0.698\).

---

## 8. Preservation of existing work

- No file outside `finite-catalogue-research/` was created, edited, deleted, staged or committed by this programme.
- `git -C hamilton-astronomy status --short` shows only the pre-existing untracked directories `docs/research/breakthrough_investigation/` and `docs/research/programme_closure_audit/`.
- The HAMILTON test suite result (5 passed) is recorded in `00` from the audit; the HAMILTON code was not changed by this programme.
- No branch was switched, no commit created, no merge/rebase/force-push performed, and no stash was created or dropped.

---

## 9. What cannot be reproduced or verified

1. Real-data validation: no real catalogue, GW data, or pipeline exists in the workspace; nothing to reproduce.
2. The original manuscript and its code/results: absent (`00`).
3. The overwritten preliminary E cluster run: values not archived (see §6).
4. Exact bit-for-bit reproduction across different NumPy/SciPy/platform versions: not tested.
5. Any estimate of an observed \(H_0\): not attempted and not claimed.
