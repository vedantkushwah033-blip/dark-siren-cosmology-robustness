"""Controlled one-at-a-time diagnostics for the GW230529 + SDSS DR18 pilot.

Recomputes the baseline and the sky-region, weighting, and magnitude-cut variants
using the independent implementation. Writes CSV and JSON outputs.
"""
from __future__ import annotations
import csv, json, os, sys
import numpy as np
from scipy.ndimage import gaussian_filter

C_KMS = 299792.458
HERE = os.path.dirname(os.path.abspath(__file__))


def load_csv(p):
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def sky_weight(ra_s, dec_s, ra_g, dec_g):
    re = np.linspace(0, 6.4, 129); de = np.linspace(-1.6, 1.6, 65)
    H, _, _ = np.histogram2d(ra_s, dec_s, bins=[re, de])
    H = gaussian_filter(H, sigma=(2, 2), mode="nearest")
    dens = H / (H.sum() * (re[1] - re[0]) * (de[1] - de[0]))
    rc = 0.5 * (re[:-1] + re[1:]); dc = 0.5 * (de[:-1] + de[1:])

    def f(ra, dec):
        ix = np.clip(np.searchsorted(rc, ra) - 1, 0, len(rc) - 2)
        iy = np.clip(np.searchsorted(dc, dec) - 1, 0, len(dc) - 2)
        tx = np.clip((ra - rc[ix]) / (rc[1] - rc[0]), 0, 1)
        ty = np.clip((dec - dc[iy]) / (dc[1] - dc[0]), 0, 1)
        return ((1 - tx) * (1 - ty) * dens[ix, iy] + tx * (1 - ty) * dens[ix + 1, iy]
                + (1 - tx) * ty * dens[ix, iy + 1] + tx * ty * dens[ix + 1, iy + 1])
    p = f(ra_g, dec_g) * np.cos(np.deg2rad(dec_g))
    return p, p / p.sum()


def summ(h0, w, edges):
    h, _ = np.histogram(h0, bins=edges, weights=w)
    h = h / h.sum(); hc = 0.5 * (edges[:-1] + edges[1:]); c = np.cumsum(h)
    return {k: float(np.interp(q, c, hc)) for k, q in
            [("p025", 0.025), ("p16", 0.16), ("p50", 0.5), ("p84", 0.84), ("p975", 0.975)]}


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.dirname(HERE)), "paper1-final-execution_20261229", "results")
    s = load_csv(os.path.join(src, "gw230529_sky_samples.csv"))
    g = load_csv(os.path.join(src, "sdss_gw230529_spec.csv"))
    ra_s = np.array([float(r["ra"]) for r in s]); dec_s = np.array([float(r["dec"]) for r in s])
    dl = np.array([float(r["luminosity_distance"]) for r in s])
    zpe = np.array([float(r["redshift"]) for r in s])
    ra_g = np.array([float(r["ra"]) for r in g]); dec_g = np.array([float(r["dec"]) for r in g])
    z_g = np.array([float(r["z"]) for r in g]); mr = np.array([float(r["modelMag_r"]) for r in g])
    p_g, w_g = sky_weight(ra_s, dec_s, ra_g, dec_g)
    p_s_all, _ = sky_weight(ra_s, dec_s, ra_s, dec_s)
    edges = np.arange(20.0, 242.0, 2.0)
    h0_pair = C_KMS * z_g[None, :] / dl[:, None]
    keep = (h0_pair >= 20) & (h0_pair < 240)

    def flat(zvec, wvec, mask=None):
        zz = zvec if mask is None else zvec[mask]
        ww = wvec if mask is None else wvec[mask]
        ww = ww / ww.sum()
        h = C_KMS * zz[None, :] / dl[:, None]
        k = (h >= 20) & (h < 240)
        w = ww[None, :] * np.ones_like(h) * k * (h / dl[:, None] ** 3)
        return summ(h.ravel(), w.ravel(), edges)

    raw_w = w_g[None, :] * np.ones_like(h0_pair) * keep
    flat_w = w_g[None, :] * (h0_pair / dl[:, None] ** 3) * keep
    res = {}
    res["A_flat_prior_all_hosts"] = summ(h0_pair.ravel(), flat_w.ravel(), edges)
    res["A_raw_pairs_all_hosts"] = summ(h0_pair.ravel(), raw_w.ravel(), edges)
    th90 = np.quantile(p_s_all, 0.10); th50 = np.quantile(p_s_all, 0.50)
    res["B_flat_prior_90pct_sky"] = flat(z_g, p_g / p_g.sum(), p_g >= th90)
    res["C_flat_prior_50pct_sky"] = flat(z_g, p_g / p_g.sum(), p_g >= th50)
    res["D_flat_prior_uniform_weights"] = flat(z_g, np.ones_like(z_g))
    hpe = C_KMS * zpe / dl
    res["E_pe_redshift_self"] = {k: float(np.quantile(hpe, q)) for k, q in
                                 [("p025", 0.025), ("p16", 0.16), ("p50", 0.5), ("p84", 0.84), ("p975", 0.975)]}
    res["F_host_vs_pe"] = {"host_weighted_median_z": float(np.interp(0.5, np.cumsum(w_g[np.argsort(z_g)]) / w_g.sum(), z_g[np.argsort(z_g)])),
                           "pe_median_z": float(np.median(zpe)),
                           "median_dL": float(np.median(dl))}
    res["H_flat_prior_bright_r_lt_17"] = flat(z_g, p_g / p_g.sum(), mr < 17)
    res["I_flat_prior_faint_r_ge_17"] = flat(z_g, p_g / p_g.sum(), mr >= 17)

    rows = [{"test": k, "H0_p50": v.get("p50", v.get("median", "")),
             "H0_p16": v.get("p16", ""), "H0_p84": v.get("p84", "")} for k, v in res.items()]
    with open(os.path.join(HERE, "real_data_diagnostics.csv"), "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=["test", "H0_p50", "H0_p16", "H0_p84"]); wr.writeheader(); wr.writerows(rows)
    with open(os.path.join(HERE, "real_data_diagnostics.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    raise SystemExit(main())
