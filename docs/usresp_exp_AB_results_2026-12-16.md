# Experiments A (full) and B — completed 2026-12-16

Code `usresp_darksiren/exp2/` (`detect_boot.py`, `detect_full.py`, `mc_general.py`, `summarize_A.py`, `run_A.sh`, `run_B.sh`); results `usresp_darksiren/results/expA_full/` (per-cell JSON + per-replicate NPZ + `summary.json`) and `results/expB/`. Original experiments untouched. All runs: single seed per cell, single core, truth-tied sigma treated as known by the analyst, prior [50,90], grid 0.025 (bootstrap refits on a 0.1 grid), alpha=0.05.

## A — fitted-null parametric bootstrap detection (2,000 reps, B=200, truth 70, z_h=0.035, f=0.30 vs f=0; seeds 8001-8006; ~10 min per cell pair)
Statistics: KS and Cramer-von Mises distance of PIT values at the omitted-model posterior mode; p=(1+#{T*>=T})/(B+1); detect if p<0.05. "Oracle-calibrated" = threshold at the 95th percentile of the same statistic in the f=0 replicates (uses knowledge of true parameters; the earlier diagnostic).
KS results (SE in parentheses are binomial, <=0.011):
| noise | n | cov95 (std interval) | bootstrap power | false-positive rate (f=0) | oracle-calibrated power | P(not covered & not detected) |
|---|---|---|---|---|---|---|
| 5% | 5 | 0.351 | 0.318 | 0.048 | 0.320 | 0.374 |
| 5% | 10 | 0.166 | 0.547 | 0.045 | 0.572 | 0.320 |
| 5% | 30 | 0.004 | 0.934 | 0.048 | 0.941 | 0.062 |
| 5% | 100 | 0.000 | 1.000 | 0.051 | 1.000 | 0.000 |
| 10% | 5 | 0.709 | 0.217 | 0.039 | 0.254 | 0.195 |
| 10% | 10 | 0.558 | 0.370 | 0.049 | 0.387 | 0.217 |
| 10% | 30 | 0.203 | 0.766 | 0.048 | 0.781 | 0.153 |
| 10% | 100 | 0.006 | 0.999 | 0.048 | 1.000 | 0.001 |
| 20% | 5 | 0.988 | 0.117 | 0.044 | 0.124 | 0.011 |
| 20% | 10 | 0.972 | 0.190 | 0.049 | 0.197 | 0.026 |
| 20% | 30 | 0.950 | 0.470 | 0.046 | 0.505 | 0.029 |
| 20% | 100 | 0.947 | 0.930 | 0.041 | 0.933 | 0.004 |
Findings: (i) bootstrap false-positive rate 0.039-0.051 (nominal 0.05); (ii) bootstrap power is within 0.04 of the oracle-calibrated power in every cell, so the earlier optimism concern is small here; (iii) at 5% and 10% noise a large fraction of data sets have an interval missing the truth and no detection (5%: 0.37 at n=5, 0.32 at n=10; 10%: 0.20, 0.22, 0.15 at n=5,10,30); (iv) at 20% noise omission barely affects coverage (pseudo-true 70.5), so there is little to detect or to miss. Caveats: one test statistic, alpha=0.05 chosen in advance, sigma known, the uncovered rate at f=0 is 5% by construction so "not covered" events are not all caused by omission when the model is right (no such events are expected for f=0.30 beyond the omission effect). A likelihood-ratio test against a model with a free hidden host was not examined.

## B — generality (2,000 reps, nested pool as in the primary run; seeds 7001-7010)
95% coverage of the true H0, f=0.30, n=5/10/30/100, omitted | oracle:
5% noise: truth 60, z_h=0.035: .323/.144/.006/.000 | .942/.952/.942/.944; truth 80, z_h=0.035: .337/.153/.007/.000 | .949/.954/.956/.958; truth 70, z_h=0.025: .561/.385/.076/.001 | .946/.945/.949/.952; (truth 70, z_h=0.035 original: .344/.144/.005/.000).
10% noise: truth 60: .693/.549/.183/.003 | .938/.949/.949/.955; truth 80: .786/.573/.199/.005 | .971/.950/.947/.947; truth 70, z_h=0.025: .828/.775/.520/.140 | .957/.952/.955/.950; (original: .708/.528/.203/.004).
f=0 controls (truth 60 and 80): omitted = oracle, 0.936-0.963 at all n.
Mean error of the omitted analysis at n=100 matches H_dagger - truth (5% noise): +3.80 (truth 60; numerical H_dagger 63.8), +5.07 (80; 85.05), -3.09 (70, z_h=0.025; 66.9); 10%: +3.60, +4.84, -2.84 (H_dagger 63.6, 84.75, 67.15).
Findings: the coverage decay is nearly identical for truths 60, 70, 80 (bias scales with truth); for a hidden host below the listed hosts' mid-range (0.025) the bias is smaller and negative and the decay is slower (10% noise, n=100: 0.140). Not examined: other host redshifts, several hidden hosts, f other than 0.30 (multi-event).
