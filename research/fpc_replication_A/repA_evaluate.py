"""Replication A' evaluator (fresh re-implementation). Scores the pre-specified hypotheses H1a,H1b,H2,H3a,H3b (tolerance 0.02) from raw .npz.
Run: PYTHONPATH=<repo>/src python3 repA_evaluate.py RAWDIR OUT_PREFIX
Coverage = fraction of the 4 evaluation redshifts whose Wald interval for logit pi-hat(z) contains the target, averaged over replicates
(regen: SE = sd of per-replicate hit fraction / sqrt(R); fixed: cluster SE over frames, t with F-1 df). TOST and one-sided tests Holm-adjusted within family.
Added by this re-implementation (descriptive only, no verdict): nested covariance ratios."""
import sys, os, glob, csv
import numpy as np
from scipy import stats
import repA_core as C
RAW, PRE = sys.argv[1], sys.argv[2]
CASES = {"correct_g0_deg1": (0.0, 1), "correct_g1_deg2": (1.0, 2), "MISSPEC_g1_deg1": (1.0, 1)}
TOL, EV = 0.02, C.EST
def target(name):
    g, deg = CASES[name.split("_n")[0]] if "_n" in name else CASES[name.replace("_nested", "")]
    th = C.pseudo_true(g, deg); G = C.design(C.ZK, deg, g); return g, deg, G, th
def holm(p):
    p = np.asarray(p); o = np.argsort(p); m = len(p); adj = np.empty(m); run = 0.0
    for r, i in enumerate(o): run = max(run, (m - r) * p[i]); adj[i] = min(run, 1.0)
    return adj
rows = []; fams = {"H1_HC0": [], "H1_HC3": [], "H2": [], "H3a": [], "H3b": []}
rng = np.random.default_rng(1)
for fn in sorted(glob.glob(f"{RAW}/regen_*.npz")):
    d = np.load(fn); tag = os.path.basename(fn)[6:-4]; name = tag.split("_n")[0]; g, deg, G, th = target(tag); tS = G @ th
    n = int(d["n"]); M = int(d["M"]); f = n / M; est, var = d["est"], d["var"]; ok = ~np.isnan(est[:, 0]); est, var = est[ok], var[ok]; R = len(est)
    fixed = np.load(fn.replace("regen_", "fixed_")); okf = ~np.isnan(fixed["est"][:, :, 0]); F = fixed["F"]; S = fixed["S"]
    row = {"tag": tag, "case": name, "n": n, "M": M, "f": round(f, 3), "R_regen": int(d["R"]), "valid_regen": R, "fail_regen": int(d["fail"]),
           "frames": int(F), "S": int(S), "fail_fixed": int(fixed["fail"]), "failF": int(fixed["failF"])}
    mcv = est.var(0, ddof=1); bs = rng.integers(0, R, (200, R))
    for k, e in enumerate(EV):
        v = var[:, k]; ratio = (v.mean(0) / mcv).mean(); rb = np.array([(var[b, k].mean(0) / est[b].var(0, ddof=1)).mean() for b in bs])
        row[f"ratio_{e}"] = ratio; row[f"ratio_{e}_se"] = rb.std(ddof=1)
        for zc, lv in ((C.Z95, "95"), (C.Z68, "68")):
            hit = (np.abs(est - tS) <= zc * np.sqrt(v)).mean(1); row[f"cov_{e}_{lv}"] = hit.mean(); row[f"cov_{e}_{lv}_se"] = hit.std(ddof=1) / np.sqrt(R)
            fe = fixed["est"]; fv = fixed["var"][:, :, k]; tF = fixed["tF"]
            hE1 = (np.abs(fe - tF[:, None, :]) <= zc * np.sqrt(fv)).mean(2); hE2 = (np.abs(fe - tS) <= zc * np.sqrt(fv)).mean(2)
            for lab, h in (("E1", hE1), ("E2", hE2)):
                pf = np.nanmean(np.where(okf, h, np.nan), 1); pf = pf[~np.isnan(pf)]
                row[f"fix{lab}_{e}_{lv}"] = pf.mean(); row[f"fix{lab}_{e}_{lv}_se"] = pf.std(ddof=1) / np.sqrt(len(pf))
    t = ((est - tS) / np.sqrt(var[:, EV.index("HC0")])).ravel()
    row.update(std_skew=float(stats.skew(t)), std_exkurt=float(stats.kurtosis(t)), miss_hi=float((t > C.Z95).mean()), miss_lo=float((t < -C.Z95).mean()))
    rows.append(row)
    def tost(c, se, nom, df):
        d_ = c - nom; return max(stats.t.sf((d_ + TOL) / se, df), stats.t.cdf((d_ - TOL) / se, df))
    for e, fam in (("HC0", "H1_HC0"), ("HC3", "H1_HC3")): fams[fam].append((tag, row[f"cov_{e}_95"], row[f"cov_{e}_95_se"], tost(row[f"cov_{e}_95"], row[f"cov_{e}_95_se"], 0.95, R - 1)))
    if f >= 0.3 - 1e-9: fams["H2"].append((tag, row["cov_FPC_95"], row["cov_FPC_95_se"], stats.t.cdf((row["cov_FPC_95"] - 0.90) / row["cov_FPC_95_se"], R - 1)))
    fams["H3a"].append((tag, row["fixE1_FPC_95"], row["fixE1_FPC_95_se"], tost(row["fixE1_FPC_95"], row["fixE1_FPC_95_se"], 0.95, int(F) - 2)))
    if f >= 0.3 - 1e-9: fams["H3b"].append((tag, row["fixE1_HC0_95"], row["fixE1_HC0_95_se"], stats.t.sf((row["fixE1_HC0_95"] - 0.97) / max(row["fixE1_HC0_95_se"], 1e-9), int(F) - 2)))
with open(PRE + "_cells.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); [w.writerow(r) for r in rows]
desc = {"H1_HC0": "regen, HC0: |cov95 - 0.95| <= 0.02 in every cell (TOST)", "H1_HC3": "regen, HC3: |cov95 - 0.95| <= 0.02 in every cell (TOST)",
        "H2": "regen, FPC-HC0: cov95 < 0.90 in every cell with f >= 0.3 (one-sided)", "H3a": "fixed frame, target theta_F: FPC-HC0 within 0.02 of 0.95 in every cell (TOST)",
        "H3b": "fixed frame, target theta_F: iid HC0 cov95 > 0.97 in every cell with f >= 0.3 (one-sided)"}
out = [f"RAW={RAW} cells={len(rows)} total regen valid={sum(r['valid_regen'] for r in rows)} regen failures={sum(r['fail_regen'] for r in rows)} fixed failures={sum(r['fail_fixed'] for r in rows)} frame-census failures={sum(r['failF'] for r in rows)}"]
for fam, items in fams.items():
    p = np.array([x[3] for x in items]); adj = holm(p); passed = int((adj < 0.05).sum())
    out.append(f"\n{fam}: {desc[fam]}\n cells passing (Holm-adjusted p<0.05): {passed}/{len(items)} VERDICT: {'SUPPORTED' if passed == len(items) else 'NOT SUPPORTED in all cells'}")
    for (tag, c, se, pp), a in zip(items, adj):
        if a >= 0.05: out.append(f"   not passing: {tag} cov={c:.4f} (SE {se:.4f}) p={pp:.3g} Holm p={a:.3g}")
out.append("\nNESTED (descriptive): Cov(theta100,theta300)/[Sigma/300], unconditional prediction 1.00 (Sigma = asymptotic sandwich variance), per evaluation point")
for fn in sorted(glob.glob(f"{RAW}/nested_*.npz")):
    d = np.load(fn); nm = os.path.basename(fn)[7:-4]; g, deg, G, th = target(nm + "_nested" if not nm.endswith("_nested") else nm)
    ok = ~np.isnan(d["e1"][:, 0]); e1, e3 = d["e1"][ok], d["e3"][ok]; sig = C.asym_sigma(g, deg, th, G)
    cv = np.array([np.cov(e1[:, k], e3[:, k])[0, 1] for k in range(4)]); out.append(f"  {nm}: valid={ok.sum()} ratio by z = {np.round(cv / (sig / 300), 3)}")
open(PRE + "_verdicts.txt", "w").write("\n".join(out) + "\n"); print("\n".join(out))
