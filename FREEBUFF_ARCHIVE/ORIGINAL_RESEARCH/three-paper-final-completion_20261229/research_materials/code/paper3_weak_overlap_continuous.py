"""Paper 3 follow-up: continuous power-law weak-overlap study.

X ~ Uniform(0,1), pi(x)=x^alpha, m(x)=1+10x. Validation and catalogue samples
are independent with K=20 equal-width saturation bins for estimated weights.
Reports known and estimated HT/Hajek, failures, ESS and finite-K weight sums.
"""
from __future__ import annotations
import csv, json, math, os, time
import numpy as np

OUT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
K = 20
NV = 1600
NC = 1600
R = 1000
SEED = 2026122934
ALPHAS = [0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0]
EDGES = np.linspace(0, 1, K + 1)
# exact bin conditional mean of pi(x)=x^alpha on [a,b]
BIN_PI = [[(EDGES[k + 1] ** (a + 1) - EDGES[k] ** (a + 1)) / (a + 1) / (EDGES[1] - EDGES[0])
           for k in range(K)] for a in ALPHAS]
# exact bin mean outcome m=1+10x, conditional on bin and selection (pi cancels since
# bin has fixed width; m and pi both functions of x, need weighted by pi)
BIN_M = []
for a in ALPHAS:
    row = []
    for k in range(K):
        b0, b1 = EDGES[k], EDGES[k + 1]
        # integral (1+10x) x^a dx / integral x^a dx
        num = (b1 ** (a + 1) - b0 ** (a + 1)) / (a + 1) + 10 * (b1 ** (a + 2) - b0 ** (a + 2)) / (a + 2)
        den = (b1 ** (a + 1) - b0 ** (a + 1)) / (a + 1)
        row.append(num / den)
    BIN_M.append(row)

def sim_alpha(a, rng):
    pi = BIN_PI[ALPHAS.index(a)]
    # validation
    xv = rng.random(NV); kv = np.minimum((xv * K).astype(int), K - 1)
    # selection with exact pi(x)
    sv = rng.random(NV) < xv ** a
    nv_k = np.bincount(kv, minlength=K)
    sv_k = np.bincount(kv, weights=sv, minlength=K)
    pihat = np.divide(sv_k, nv_k, out=np.zeros(K), where=nv_k > 0)
    # catalogue
    xc = rng.random(NC); kc = np.minimum((xc * K).astype(int), K - 1)
    sc = rng.random(NC) < xc ** a
    mc = 1.0 + 10.0 * xc
    # known weights (exact pi at x)
    w_known = 1.0 / np.maximum(xc, 1e-12) ** a
    mu_ht_known = float(np.mean(sc * mc * w_known))
    den = np.sum(sc * w_known)
    mu_hj_known = float(np.sum(sc * mc * w_known) / den) if den > 0 else float("nan")
    # estimated saturated weights; failure if any selected catalogue unit is in zero-validation bin
    used = np.unique(kc[sc])
    fail_est = bool(np.any(pihat[used] <= 0.0))
    idx = np.where(sc)[0]
    if fail_est or len(idx) == 0:
        mu_ht_est = mu_hj_est = float("nan")
    else:
        w_sel = 1.0 / pihat[kc[idx]]
        mu_ht_est = float(np.sum(mc[idx] * w_sel) / NC)
        den2 = np.sum(w_sel)
        mu_hj_est = float(np.sum(mc[idx] * w_sel) / den2) if den2 > 0 else float("nan")
    # ESS known
    wsum = np.sum(sc * w_known); w2 = np.sum(sc * w_known ** 2)
    ess = float(wsum ** 2 / w2) if w2 > 0 else 0.0
    return dict(ht_known=mu_ht_known, hj_known=mu_hj_known, ht_est=mu_ht_est,
                hj_est=mu_hj_est, fail_est=fail_est, ess=ess,
                any_cat_low_empty=bool(np.sum(sc[kc == 0]) == 0),
                any_val_low_empty=bool(sv_k[0] == 0))

def summarize(vals):
    a = np.asarray(vals, float)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return {"n": 0, "mean": None, "bias": None, "var": None, "rmse": None}
    mean = float(a.mean()); bias = mean - 6.0; var = float(a.var(ddof=1)); rmse = float(np.sqrt(np.mean((a - 6.0) ** 2)))
    return {"n": int(len(a)), "mean": mean, "bias": bias, "var": var, "rmse": rmse}

def main():
    start = time.time()
    out = []
    for ia, a in enumerate(ALPHAS):
        rng = np.random.default_rng(SEED + ia * 1000)
        ht_k, hj_k, ht_e, hj_e, fails, ess, catlow, vallow = [], [], [], [], 0, [], 0, 0
        for r in range(R):
            d = sim_alpha(a, rng)
            ht_k.append(d["ht_known"]); hj_k.append(d["hj_known"])
            ht_e.append(d["ht_est"]); hj_e.append(d["hj_est"])
            fails += int(d["fail_est"]); ess.append(d["ess"])
            catlow += int(d["any_cat_low_empty"]); vallow += int(d["any_val_low_empty"])
        row = {"alpha": a, "K": K, "NV": NV, "NC": NC, "R": R,
               "binom_pi_low": BIN_PI[ia][0], "finite_K_known_E1_over_pi": float(np.mean([1.0 / v for v in BIN_PI[ia]])),
               "theory_integral_1_over_pi_truncated": float(np.mean([1.0 / v for v in BIN_PI[ia]])),
               "p_fail_est": fails / R, "p_cat_low_empty": catlow / R, "p_val_low_empty": vallow / R,
               "mean_ESS": float(np.mean(ess)), "sd_ESS": float(np.std(ess, ddof=1)),
               "p05_ESS": float(np.percentile(ess, 5)), "median_ESS": float(np.median(ess))}
        for name, vals in [("HT_known", ht_k), ("HJ_known", hj_k), ("HT_est", ht_e), ("HJ_est", hj_e)]:
            s = summarize(vals)
            for k, v in s.items():
                row[f"{name}_{k}"] = v
            if name.endswith("est"):
                row[f"{name}_fails"] = fails
        out.append(row)
        print("alpha", a, "fail", fails / R, "HTk rmse", row["HT_known_rmse"], "HJk rmse", row["HJ_known_rmse"],
              "HT_est rmse", row["HT_est_rmse"], "ESS", row["mean_ESS"], flush=True)
    with open(os.path.join(OUT, "paper3_weak_overlap_continuous.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    res = {"experiment": "Paper3 continuous power-law weak-overlap study",
           "seed": SEED, "R": R, "K": K, "NV": NV, "NC": NC, "alphas": ALPHAS,
           "true_mu": 6.0, "elapsed_s": time.time() - start,
           "note": "Saturated bin plug-in weights; finite K=20; exact bin pi used for known weights."}
    with open(os.path.join(OUT, "paper3_weak_overlap_continuous.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    print("DONE", time.time() - start, flush=True)

if __name__ == "__main__":
    main()
