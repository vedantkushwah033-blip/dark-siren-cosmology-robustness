"""Pre-declared comparison (protocol section 4) of a Replication A' cell table with the transcribed original table
(expA_cells_from_handover.csv; transcription, 3-4 d.p., not machine output). Flag: |A' - original| > max(3*SE(A'), 0.0006).
Usage: python3 repA_compare.py A_cells.csv expA_cells_from_handover.csv"""
import sys, csv
a = {r["tag"]: r for r in csv.DictReader(open(sys.argv[1]))}
o = list(csv.DictReader(open(sys.argv[2])))
MAP = {"reg_model": ("cov_model_95", "cov_model_95_se"), "reg_HC0": ("cov_HC0_95", "cov_HC0_95_se"), "reg_HC3": ("cov_HC3_95", "cov_HC3_95_se"),
       "reg_FPCHC0": ("cov_FPC_95", "cov_FPC_95_se"), "reg_HC0_var_ratio": ("ratio_HC0", "ratio_HC0_se"),
       "fix_thetaF_FPCHC0": ("fixE1_FPC_95", "fixE1_FPC_95_se"), "fix_thetaF_iidHC0": ("fixE1_HC0_95", "fixE1_HC0_95_se"),
       "fix_thetaStar_iidHC0": ("fixE2_HC0_95", "fixE2_HC0_95_se")}
tot = flag = 0; byc = {k: [0, 0, 0.0] for k in MAP}
for r in o:
    tag = f"{r['case']}_n{r['n']}_f{r['f']}_M{r['M']}"
    if tag not in a: print("missing", tag); continue
    for k, (c, s) in MAP.items():
        x = float(a[tag][c]); se = float(a[tag][s]); y = float(r[k]); d = x - y; tot += 1; byc[k][0] += 1
        if abs(d) > max(3 * se, 0.0006): flag += 1; byc[k][1] += 1
        byc[k][2] = max(byc[k][2], abs(d))
print(f"cells compared={len(o)} comparisons={tot} flagged={flag}")
for k, (n, f, m) in byc.items(): print(f"  {k:24s} compared={n} flagged={f} max|diff|={m:.4f}")
