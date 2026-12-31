"""Stage VI: realistic synthetic stress tests A-E (synthetic only, no real data).

A spatial/tile-dependent inclusion vs independent galaxy inclusion
B magnitude-dependent completeness and redshift-only estimated inclusion
C galaxy redshift measurement error
D varying completeness
E combined 2x2x2 misspecification factorial

All estimates use independent core.py.  Failed fits are retained and counted as
unconditional coverage misses.  No observational catalogue is used.
"""
from __future__ import annotations
import csv, json, math, os, sys, time
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core as c

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "results"))
H0, S_REL, K = 70.0, 0.15, 32
ZCRIT = 1.959963984540054
T_TILES = 40
SEED_A = 2026122906
SEED_B = 2026122916
SEED_C = 2026122926
SEED_D = 2026122936
SEED_E = 2026122946
N_BASE = 1600
NE_BASE = 500
N_VAL = 20000


def expit(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -60, 60)))


def logistic_fit_counts(sel, tot, x):
    """IRLS logistic regression of binomial counts on [1, x, x^2]."""
    sel = np.asarray(sel, float); tot = np.asarray(tot, float); x = np.asarray(x, float)
    xs = (x - np.mean(x)) / max(np.std(x), 1e-6)
    A = np.column_stack([np.ones_like(xs), xs, xs * xs])
    ybar = np.clip(sel.sum() / max(tot.sum(), 1.0), 1e-4, 1 - 1e-4)
    beta = np.array([math.log(ybar / (1 - ybar)), 0.0, 0.0])
    for _ in range(30):
        eta = np.clip(A @ beta, -20, 20)
        p = expit(eta)
        W = tot * p * (1 - p)
        grad = A.T @ (sel - tot * p)
        H = A.T @ (A * W[:, None]) + 1e-6 * np.eye(3)
        step = np.linalg.solve(H, grad)
        beta = beta + step
        if np.max(np.abs(step)) < 1e-8:
            break
    pred = np.clip(expit(A @ beta), 0.02, 0.98)
    return pred


def tile_sky(t):
    return np.clip(0.55 + 0.35 * np.sin(2 * np.pi * (t % 8) / 8.0) +
                   0.10 * np.cos(2 * np.pi * (t // 8) / 5.0), 0.15, 0.95)


def make_sample(rng, n, centers, edges, mag_on, spatial_on, sigma_z, pi_const=0.4, validate=False):
    """Generate a galaxy sample; returns dict with bins, obs_bins, pi_actual, qi (per-unit true incl)."""
    bins = rng.integers(0, K, size=n)
    z = centers[bins]
    # galaxies in the same redshift neighbourhood share spatial tiles (spatial clustering in z)
    tile = (bins * 5 + rng.integers(0, 5, size=n)) % T_TILES
    s_sky = tile_sky(tile)
    Mabs = rng.normal(-18.0, 1.0, size=n)
    dl = c.C_KMS * z / H0
    mapp = Mabs + 5.0 * np.log10(dl) + 25.0
    p_mag = expit((22.6 - mapp) / 0.5)
    if mag_on:
        pi_g = np.clip(p_mag * s_sky, 0.02, 0.95)
        # tile marginal inclusion is the mean true galaxy inclusion in the tile
        q_t = np.empty(T_TILES)
        for t in range(T_TILES):
            m = tile == t
            if np.any(m):
                q_t[t] = float(np.clip(np.mean(pi_g[m]), 0.02, 0.95))
            else:
                q_t[t] = float(np.clip(tile_sky(t) * 0.6, 0.02, 0.95))
        pi_actual = pi_g.copy()
        q_use = q_t
        if spatial_on:
            # whole-tile selection: marginal inclusion for unit i is q_t[tile]
            pi_actual = q_t[tile]
    else:
        if spatial_on:
            q_t = np.clip(0.20 + 0.60 * tile_sky(np.arange(T_TILES)), 0.1, 0.9)
            pi_actual = q_t[tile]
            q_use = q_t
        else:
            q_t = np.full(T_TILES, pi_const)
            pi_actual = np.full(n, pi_const)
            q_use = q_t
    # observed redshift (true z + measurement error); bin using true quantile edges
    if sigma_z > 0:
        zobs = z + rng.normal(0.0, sigma_z * (1.0 + z))
        obs_bins = np.clip(np.searchsorted(edges[1:-1], zobs), 0, K - 1)
    else:
        obs_bins = bins
    if spatial_on:
        Rt = rng.random(T_TILES) < q_use
        R = Rt[tile]
    else:
        R = rng.random(n) < pi_actual
    return {"bins": bins, "obs_bins": obs_bins, "tile": tile, "pi_actual": pi_actual,
            "q_t": q_use, "R": R, "mag_on": mag_on, "spatial_on": spatial_on}


def fit_z_weights(rng, centers, edges, mag_on, spatial_on, sigma_z, pi_const):
    s = make_sample(rng, N_VAL, centers, edges, mag_on, spatial_on, sigma_z, pi_const, validate=True)
    tot = np.bincount(s["obs_bins"], minlength=K).astype(float)
    sel = np.bincount(s["obs_bins"], weights=s["R"].astype(float), minlength=K)
    ok = tot > 0
    pred = logistic_fit_counts(sel[ok], tot[ok], centers[ok])
    pihat = np.full(K, np.nan); pihat[ok] = pred
    # for any empty bin fall back to global mean
    gm = float(sel.sum() / max(tot.sum(), 1.0))
    pihat[~ok] = gm
    return pihat, {"n_val": N_VAL, "global_selected_fraction": gm,
                   "pihat_min": float(pihat.min()), "pihat_max": float(pihat.max())}


def hajek_hist(obs_bins, weights, R, K):
    m = R.astype(bool)
    if not np.any(m):
        return np.full(K, np.nan)
    c = np.bincount(obs_bins[m], weights=weights[m], minlength=K)
    s = c.sum()
    return c / s if s > 0 else np.full(K, np.nan)


def run_condition(tag, N, ne, R, seed, centers, edges, mag_on=False, spatial_on=False,
                  sigma_z=0.0, pi_const=0.4, weight_modes=("oracle",), nevents_reuse=True):
    """Simulate R catalogues/events and evaluate all requested weight modes on them."""
    rng = np.random.default_rng(seed)
    p = np.full(K, 1.0 / K)
    pihat_z, val_info = fit_z_weights(np.random.default_rng(seed + 777), centers, edges,
                                      mag_on, spatial_on, sigma_z, pi_const)
    # store per mode per rep
    store = {m: {"H": [], "ok": [], "Vev": [], "Vdiag": [], "Vtile": [], "ess": []} for m in weight_modes}
    fail_method = {}
    t0 = time.time()
    for r in range(R):
        s = make_sample(rng, N, centers, edges, mag_on, spatial_on, sigma_z, pi_const)
        D = c.draw_events(ne, p, centers, H0, S_REL, rng)
        sel = s["R"].astype(bool)
        # q for each mode
        mode_q = {}
        mode_w = {}
        mode_pi = {}
        for wm in weight_modes:
            if wm == "raw":
                q = c.raw_hist(s["obs_bins"][sel], K)
                mode_q[wm] = q; mode_w[wm] = np.ones(N); mode_pi[wm] = np.full(N, np.mean(sel))
            elif wm == "oracle":
                # use actual unit inclusion probability under the realised design
                if s["spatial_on"]:
                    pi_u = s["q_t"][s["tile"]]
                else:
                    pi_u = s["pi_actual"]
                w = 1.0 / np.clip(pi_u, 1e-3, 1.0)
                q = hajek_hist(s["obs_bins"], w, s["R"], K)
                mode_q[wm] = q; mode_w[wm] = w; mode_pi[wm] = np.clip(pi_u, 1e-3, 1.0)
            elif wm == "zfit":
                pi_u = pihat_z[s["obs_bins"]]
                w = 1.0 / np.clip(pi_u, 1e-3, 1.0)
                q = hajek_hist(s["obs_bins"], w, s["R"], K)
                mode_q[wm] = q; mode_w[wm] = w; mode_pi[wm] = np.clip(pi_u, 1e-3, 1.0)
        for wm in weight_modes:
            q = mode_q[wm]
            if not np.all(np.isfinite(q)):
                for k in store[wm]: store[wm][k].append(np.nan if k != "ok" else False)
                fail_method[wm + "_empty"] = fail_method.get(wm + "_empty", 0) + 1
                continue
            fit = c.estimate_fit(D, q, centers, S_REL)
            if not fit["ok"]:
                for k in store[wm]: store[wm][k].append(np.nan if k != "ok" else False)
                fm = fit.get("method", "unknown"); fail_method[wm + "_" + fm] = fail_method.get(wm + "_" + fm, 0) + 1
                continue
            Hhat = fit["H"]; phi = fit["phi"]; Vev = fit["V_event"]
            w = mode_w[wm]; pi_u = mode_pi[wm]; selb = s["R"].astype(bool)
            # diagonal variance of weighted histogram (HT linearization)
            Vdiag = float(np.sum(selb * (1.0 - pi_u) / (pi_u ** 2) * phi[s["obs_bins"]] ** 2) / (N ** 2))
            # tile-block variance for whole-tile dependent selection with weights w
            C_t = np.bincount(s["tile"][selb], weights=w[selb] * phi[s["obs_bins"][selb]], minlength=T_TILES)
            selected_tiles = np.zeros(T_TILES, dtype=bool)
            selected_tiles[s["tile"][selb]] = True
            q_t = s["q_t"]
            Vtile = float(np.sum(np.where(selected_tiles, (1.0 - q_t) * (C_t / N) ** 2, 0.0)))
            ESS = float((w[selb].sum() ** 2) / max(np.sum(w[selb] ** 2), 1e-12))
            store[wm]["H"].append(Hhat); store[wm]["ok"].append(True); store[wm]["Vev"].append(Vev)
            store[wm]["Vdiag"].append(Vdiag); store[wm]["Vtile"].append(Vtile); store[wm]["ess"].append(ESS)
    rows = []
    for wm in weight_modes:
        d = store[wm]
        Hh = np.array(d["H"], float); ok = np.array(d["ok"], bool)
        Vev = np.array(d["Vev"], float); Vd = np.array(d["Vdiag"], float); Vt = np.array(d["Vtile"], float)
        emp_var = float(np.nanvar(Hh[ok], ddof=1)) if np.sum(ok) > 1 else float("nan")
        cov_event_u = 0; cov_diag_u = 0; cov_tile_u = 0
        good_e = ok & np.isfinite(Vev)
        cov_event_u = float(np.mean(np.where(good_e, np.abs(np.nan_to_num(Hh, nan=1e9) - H0) <= ZCRIT * np.sqrt(np.nan_to_num(Vev, nan=1e12)), False)))
        good_d = ok & np.isfinite(Vev) & np.isfinite(Vd) & (Vd >= 0)
        cov_diag_u = float(np.mean(np.where(good_d, np.abs(np.nan_to_num(Hh, nan=1e9) - H0) <= ZCRIT * np.sqrt(np.nan_to_num(Vev + Vd, nan=1e12)), False)))
        good_t = ok & np.isfinite(Vev) & np.isfinite(Vt) & (Vt >= 0)
        cov_tile_u = float(np.mean(np.where(good_t, np.abs(np.nan_to_num(Hh, nan=1e9) - H0) <= ZCRIT * np.sqrt(np.nan_to_num(Vev + Vt, nan=1e12)), False)))
        meanVd = float(np.nanmean(Vd[good_d])) if np.any(good_d) else float("nan")
        meanVt = float(np.nanmean(Vt[good_t])) if np.any(good_t) else float("nan")
        rows.append({
            "condition": tag, "weight_mode": wm, "N_p": N, "n_e": ne, "R": R,
            "mag_on": mag_on, "spatial_on": spatial_on, "sigma_z": sigma_z, "pi_const": pi_const,
            "n_ok": int(np.sum(ok)), "fail_rate": float(1 - np.mean(ok)),
            "bias_Hhat": float(np.nanmean(Hh[ok]) - H0) if np.any(ok) else float("nan"),
            "emp_var_Hhat": emp_var, "emp_sd_Hhat": float(np.sqrt(emp_var)) if np.isfinite(emp_var) else float("nan"),
            "mean_V_diag": meanVd, "mean_V_tile": meanVt,
            "mean_V_event": float(np.nanmean(Vev[good_e])) if np.any(good_e) else float("nan"),
            "var_ratio_diag": meanVd / emp_var if np.isfinite(meanVd) and emp_var > 0 else float("nan"),
            "var_ratio_tile": meanVt / emp_var if np.isfinite(meanVt) and emp_var > 0 else float("nan"),
            "sd_ratio_diag": float(np.sqrt(meanVd / emp_var)) if np.isfinite(meanVd) and emp_var > 0 else float("nan"),
            "coverage_event_uncond": cov_event_u,
            "coverage_diag_uncond": cov_diag_u,
            "coverage_tile_uncond": cov_tile_u,
            "mcse_cov_diag": float(np.sqrt(max(cov_diag_u * (1 - cov_diag_u), 1e-12) / R)),
            "mean_ESS": float(np.nanmean(np.array(d["ess"])[ok])) if np.any(ok) else float("nan"),
            "validation": val_info})
    cov = {"tag": tag, "elapsed_s": time.time() - t0, "fail_methods": fail_method,
           "validation": val_info}
    return rows, cov


def write_csv(path, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader()
        for r in rows: w.writerow(r)


def main():
    start = time.time(); os.makedirs(OUT, exist_ok=True)
    edges, p, centers = c.make_grid(K)
    all_rows = []; meta = {}

    # A: spatial/tile-dependent inclusion vs independent galaxies (same marginal q_t per tile)
    t0 = time.time(); rowsA = []
    for spatial in (False, True):
        rows, cv = run_condition("A_spatial_dep" if spatial else "A_independent",
                                 N_BASE, NE_BASE, 250, SEED_A + (10 if spatial else 0),
                                 centers, edges, mag_on=False, spatial_on=spatial, sigma_z=0.0,
                                 pi_const=0.4, weight_modes=("oracle", "raw"))
        rowsA += rows
    write_csv(os.path.join(OUT, "stage6_A_spatial.csv"), rowsA)
    meta["A"] = {"rows": len(rowsA), "elapsed_s": time.time() - t0, "seed": SEED_A}

    # B: magnitude-dependent completeness and redshift-only weight model
    t0 = time.time()
    rowsB, cvB = run_condition("B_magnitude", N_BASE, NE_BASE, 250, SEED_B, centers, edges,
                               mag_on=True, spatial_on=False, sigma_z=0.0, pi_const=0.4,
                               weight_modes=("raw", "oracle", "zfit"))
    write_csv(os.path.join(OUT, "stage6_B_magnitude.csv"), rowsB)
    meta["B"] = {"elapsed_s": time.time() - t0, "seed": SEED_B, "validation": cvB["validation"]}

    # C: redshift measurement error (constant completeness, uniform target hosts)
    t0 = time.time(); rowsC = []
    for sz in (0.0, 0.01, 0.02, 0.04):
        rows, cv = run_condition(f"C_sigma_{sz}", N_BASE, NE_BASE, 250, SEED_C + int(sz * 1000),
                                 centers, edges, mag_on=False, spatial_on=False, sigma_z=sz,
                                 pi_const=0.4, weight_modes=("raw",))
        rowsC += rows
    write_csv(os.path.join(OUT, "stage6_C_redshift_error.csv"), rowsC)
    meta["C"] = {"elapsed_s": time.time() - t0, "seed": SEED_C}

    # D: varying completeness
    t0 = time.time(); rowsD = []
    for j, pc in enumerate((0.05, 0.1, 0.2, 0.4, 0.7, 1.0)):
        rows, cv = run_condition(f"D_pi_{pc}", N_BASE, NE_BASE, 200, SEED_D + j,
                                 centers, edges, mag_on=False, spatial_on=False, sigma_z=0.0,
                                 pi_const=pc, weight_modes=("raw",))
        rowsD += rows
    write_csv(os.path.join(OUT, "stage6_D_completeness.csv"), rowsD)
    meta["D"] = {"elapsed_s": time.time() - t0, "seed": SEED_D}

    # E: combined 2x2x2 factorial with a single analysis pipeline (redshift-only weights + diagonal variance)
    t0 = time.time(); rowsE = []
    j = 0
    for mag_on in (False, True):
        for spatial_on in (False, True):
            for photo_on in (False, True):
                tag = f"E_mag{int(mag_on)}_spatial{int(spatial_on)}_photo{int(photo_on)}"
                rows, cv = run_condition(tag, N_BASE, 400, 150, SEED_E + j, centers, edges,
                                         mag_on=mag_on, spatial_on=spatial_on,
                                         sigma_z=0.03 if photo_on else 0.0, pi_const=0.4,
                                         weight_modes=("zfit", "raw"))
                rowsE += rows; j += 1
                print("done E", tag, flush=True)
    write_csv(os.path.join(OUT, "stage6_E_combined.csv"), rowsE)
    meta["E"] = {"elapsed_s": time.time() - t0, "seed": SEED_E}

    summary = {"experiment": "Stage VI realistic synthetic stress tests",
               "data_type": "SYNTHETIC ONLY - no observational catalogue was analysed",
               "H0": H0, "s_rel": S_REL, "K": K, "T_tiles": T_TILES,
               "N_base": N_BASE, "n_e_base": NE_BASE, "N_validation": N_VAL,
               "R": {"A": 250, "B": 250, "C": 250, "D": 200, "E": 150},
               "root_tolerances": {"xtol": 1e-10, "score_tol": 1e-9},
               "failure_rule": "failed fit retained as failure; unconditional coverage counts fits as misses",
               "seeds": {"A": SEED_A, "B": SEED_B, "C": SEED_C, "D": SEED_D, "E": SEED_E},
               "meta": meta, "total_elapsed_s": time.time() - start}
    with open(os.path.join(OUT, "stage6_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print("STAGE6 DONE elapsed", time.time() - start, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
