# Replication A′ — frozen protocol (fresh re-implementation of the missing "Experiment A")

Frozen 2026-12-20 before any experiment run. Author: Claude (Sonnet 5.5) at the owner's approval of 20 Dec 2026 09:28 IST. Branch `research/isba-full-audit-20261220`.

## 0. Status and labelling (mandatory in every use of these results)
**This is a fresh re-implementation, NOT a reproduction of the original Experiment A.** The original scripts, raw .npz files, manifest, protocol/freeze files and the backup `research/project_completion/backups/asa_fpc_confirmatory_A_backup_20261201.tar.gz` (sha256 e3138890a8d28f4e…, on branch `research/execution-20261128`, commit d6093340) are **not available** (branch/commit absent from the repository and from every sandbox location searched). The design below is recovered from the owner's handover dossier (2026-12-02, §5, Appendix B.1–B.3, Appendix C code listings, which are PDF-extracted text and cannot be hash-verified). New code was written by me from that text; it uses the repository's generator functions read-only (`src/dark_siren_robustness/generative_selection.py` at `origin/main` c0b2e83f).

## 1. Design (recovered unchanged from the original wherever stated in the handover)
- Synthetic; z∈[0.01,0.40]; parent intensity `latent_galaxy_intensity`; inclusion law logit π=α_γ+βx+γ(x²−c_γ), x=(z−0.205)/0.195, α_γ,β,c_γ from `calibrate_quadratic_logit_intercept` (γ∈{0,1}).
- Design II only (fresh iid frame of M units; SRSWOR of n). Model cases: (a) γ=0, degree 1; (b) γ=1, degree 2 (correct); (c) γ=1, degree 1 (misspecified).
- n∈{100,300,1000}, f∈{0.1,0.3,0.5,0.7}, M=round(n/f): 36 cells (M 143…10,000).
- Regenerated-frame design: R=10,000 replicates per cell. Fixed-frame design: F=100 frames × S=100 samples per cell. Nested check: M=1000, prefixes 100 and 300 of one permutation, R=10,000 per case.
- Estimator: unpenalised logistic MLE (own Newton; success needs max step<1e-12 and max|θ|<30). Variance estimators: model, HC0, HC1=n/(n−p)HC0, HC2, HC3, JK1 (one-step delete-1), FPC=(1−n/M)HC0.
- Intervals: Wald, nominal 95% and 68% (z=1.959963984540054, 0.9944578832097535), for logit π̂(z_k), z_k∈{0.05,0.15,0.25,0.35}; coverage = fraction of the four points covered, averaged over replicates.
- Targets: θ\* (pseudo-true by quadrature on a 40,001-point grid) for the regenerated design; θ_F (census MLE of the frame) and θ\* for the fixed-frame design.
- Seeds: `SeedSequence([master, cell_id, stream, index])`, stream 1 regen, 2 fixed, 3 nested; cell_id enumerates (case,n,f) in the order of `repA_run.py`; nested ids 9000+case.
## 2. Runs (both pre-declared)
- **Run A′-1 (primary): master seed 20261221**, R=10000, F=100, S=100. Fresh seed never used before.
- **Run A′-2 (comparison only): master seed 20261210**, same settings: the seed recorded for the original. If my code were equivalent to the original, A′-2 should reproduce the transcribed original cell table; agreement or disagreement is reported, not forced.
Both runs executed once. No tuning, no re-run after seeing results (except a crash/restart with the resumable runner; any restart is logged).
## 3. Pre-specified hypotheses (thresholds copied unchanged from the original; judged at 95%; tolerance 0.02)
H1a regen, HC0: |cov−0.95|≤0.02 in all 36 cells (TOST). H1b same for HC3. H2 regen, FPC×HC0 cov<0.90 in all 27 cells with f≥0.3 (one-sided). H3a fixed frame, target θ_F, FPC×HC0 within 0.02 of 0.95 in all 36 cells (TOST). H3b fixed frame, θ_F, iid HC0 cov>0.97 in all 27 cells with f≥0.3 (one-sided). Holm adjustment within family; SUPPORTED only if every cell passes at Holm p<0.05. Verdicts are scored by `repA_evaluate.py` only. **Known weakness (inherited):** the H2 threshold at f=0.3 sits 0.001 from the analytic prediction 0.899; it is kept unchanged on purpose, so that A′ can be compared with the original, and this is not a flaw hidden by the re-implementation.
Descriptive (no verdict): model/HC1/HC2/JK1 coverage at both levels, variance ratios with bootstrap SE, standardised-error skewness/kurtosis/tail misses, fixed-frame coverage of θ\*, nested covariance ratios (added by me).
## 4. Comparison with the transcribed original table (descriptive, pre-declared)
Source: `expA_cells_from_handover.csv` (36 rows: reg_model, reg_HC0, reg_HC3, reg_FPCHC0, reg_HC0_var_ratio, fix_thetaF_FPCHC0, fix_thetaF_iidHC0, fix_thetaStar_iidHC0; transcribed, to 3–4 d.p., not machine output). A cell/column is flagged when |A′−original| exceeds max(3×MC SE of A′, 0.0006) [rounding]. Report counts of flags and verdict agreement for each of H1a–H3b. No claim of "reproduction" unless A′-2 matches to rounding in all cells (and even then the label stays "re-implementation").
## 5. Deviations from the original (declared in advance)
1. New code (not byte-identical; listing text not hash-checkable). 2. Added nested-covariance descriptive output. 3. No `ASA_FPC_CONFIRMATORY_FREEZE.sha256` of the original; new freeze file `FREEZE.sha256`. 4. Unit tests (`repA_unit_tests.py`, 10 checks, all pass, numerically identical to the original's recorded output) were run during development **before this freeze**; no experiment cell was run before the freeze. 5. Environment: Python 3.13.18, numpy 2.5.3, scipy 1.18.1, 2 cores; the original's environment is unrecorded. 6. Post-hoc exceptions analysis of the original is not repeated unless requested. 7. Raw outputs are archived as tarballs with sha256 manifests (see run README); the repository branch holds manifests, cell tables and verdicts (size limits).
## 6. Stop rules
If the evaluator or runner crashes, fix only the crash, log it, and resume; never alter design, thresholds or estimators after seeing any result.
