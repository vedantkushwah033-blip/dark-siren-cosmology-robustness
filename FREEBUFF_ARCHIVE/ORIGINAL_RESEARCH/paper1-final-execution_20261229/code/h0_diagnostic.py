"""Diagnostic investigation of the H0 ~ 171 exploratory result.

Tests one assumption at a time:
1. Use PE redshift instead of SDSS host redshift.
2. Use SDSS hosts within 50% sky region only.
3. Use different sky-weighting schemes.
4. Check the flat-prior Jacobian correction.
5. Check redshift-distance relation.
"""
from __future__ import annotations
import csv, json, os, math
import numpy as np
from scipy.ndimage import gaussian_filter

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "results")
C_KMS = 299792.458


def load_csv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def weighted_quantile(values, weights, qs):
    idx = np.argsort(values)
    v = np.asarray(values, float)[idx]
    w = np.asarray(weights, float)[idx]
    cw = np.cumsum(w) / np.sum(w)
    return np.interp(qs, cw, v)


def h0_hist_summary(h0_pairs, pair_weights, h0_edges):
    h, _ = np.histogram(h0_pairs, bins=h0_edges, weights=pair_weights)
    hc = 0.5 * (h0_edges[:-1] + h0_edges[1:])
    h = h / h.sum()
    cdf = np.cumsum(h)
    qs = [float(np.interp(x, cdf, hc)) for x in (0.16, 0.5, 0.84, 0.025, 0.975)]
    mode = float(hc[int(np.argmax(h))])
    return {"p16": qs[0], "p50": qs[1], "p84": qs[2], "p025": qs[3], "p975": qs[4], "mode": mode, "n_pairs": int(np.sum(pair_weights > 0))}


def main():
    samples = load_csv(os.path.join(OUT, "gw230529_sky_samples.csv"))
    spec = load_csv(os.path.join(OUT, "sdss_gw230529_spec.csv"))

    ra_s = np.array([float(r["ra"]) for r in samples])
    dec_s = np.array([float(r["dec"]) for r in samples])
    dl_s = np.array([float(r["luminosity_distance"]) for r in samples])
    zpe_s = np.array([float(r["redshift"]) for r in samples])

    ra_g = np.array([float(r["ra"]) for r in spec])
    dec_g = np.array([float(r["dec"]) for r in spec])
    z_g = np.array([float(r["z"]) for r in spec])
    mr_g = np.array([float(r["modelMag_r"]) for r in spec])

    # Sky density from PE samples
    ra_edges = np.linspace(0.0, 6.4, 129)
    dec_edges = np.linspace(-1.6, 1.6, 65)
    H, _, _ = np.histogram2d(ra_s, dec_s, bins=[ra_edges, dec_edges])
    H = gaussian_filter(H, sigma=(2.0, 2.0), mode="nearest")
    area = (ra_edges[1] - ra_edges[0]) * (dec_edges[1] - dec_edges[0])
    dens = H / (np.sum(H) * area)
    ra_c = 0.5 * (ra_edges[:-1] + ra_edges[1:])
    dec_c = 0.5 * (dec_edges[:-1] + dec_edges[1:])

    def sky_density(ra, dec):
        ix = np.clip(np.searchsorted(ra_c, ra) - 1, 0, len(ra_c) - 2)
        iy = np.clip(np.searchsorted(dec_c, dec) - 1, 0, len(dec_c) - 2)
        tx = np.clip((ra - ra_c[ix]) / (ra_c[1] - ra_c[0]), 0, 1)
        ty = np.clip((dec - dec_c[iy]) / (dec_c[1] - dec_c[0]), 0, 1)
        return ((1 - tx) * (1 - ty) * dens[ix, iy] + tx * (1 - ty) * dens[ix + 1, iy]
                + (1 - tx) * ty * dens[ix, iy + 1] + tx * ty * dens[ix + 1, iy + 1])

    p_g = sky_density(ra_g, dec_g) * np.cos(np.deg2rad(dec_g))
    w_g = p_g / p_g.sum()

    thresh90 = np.quantile(sky_density(ra_s, dec_s), 0.10)
    mask90 = p_g >= thresh90
    thresh50 = np.quantile(sky_density(ra_s, dec_s), 0.50)
    mask50 = p_g >= thresh50

    h0_edges = np.arange(20.0, 240.0 + 2.0, 2.0)
    results = {}

    # Test A: original flat-prior pair weighting (baseline)
    h0 = C_KMS * z_g[None, :] / dl_s[:, None]
    keep = (h0 >= h0_edges[0]) & (h0 < h0_edges[-1])
    w_flat = (w_g[None, :] * (h0 / dl_s[:, None] ** 3)) * keep
    h_raw = (w_g[None, :] * np.ones_like(h0)) * keep
    results["A_flat_prior_all_hosts"] = h0_hist_summary(h0.ravel(), w_flat.ravel(), h0_edges)
    results["A_raw_pairs_all_hosts"] = h0_hist_summary(h0.ravel(), h_raw.ravel(), h0_edges)

    # Test B: 90% sky region only
    z90 = z_g[mask90]; w90 = w_g[mask90] / w_g[mask90].sum()
    h0_90 = C_KMS * z90[None, :] / dl_s[:, None]
    keep90 = (h0_90 >= h0_edges[0]) & (h0_90 < h0_edges[-1])
    w_flat90 = (w90[None, :] * (h0_90 / dl_s[:, None] ** 3)) * keep90
    results["B_flat_prior_90pct_sky"] = h0_hist_summary(h0_90.ravel(), w_flat90.ravel(), h0_edges)

    # Test C: 50% sky region only
    z50 = z_g[mask50]; w50 = w_g[mask50] / w_g[mask50].sum()
    h0_50 = C_KMS * z50[None, :] / dl_s[:, None]
    keep50 = (h0_50 >= h0_edges[0]) & (h0_50 < h0_edges[-1])
    w_flat50 = (w50[None, :] * (h0_50 / dl_s[:, None] ** 3)) * keep50
    results["C_flat_prior_50pct_sky"] = h0_hist_summary(h0_50.ravel(), w_flat50.ravel(), h0_edges)

    # Test D: uniform host weights (no sky weighting)
    w_unif = np.ones(len(z_g)) / len(z_g)
    h0_u = C_KMS * z_g[None, :] / dl_s[:, None]
    keepu = (h0_u >= h0_edges[0]) & (h0_u < h0_edges[-1])
    w_flatu = (w_unif[None, :] * (h0_u / dl_s[:, None] ** 3)) * keepu
    results["D_flat_prior_uniform_weights"] = h0_hist_summary(h0_u.ravel(), w_flatu.ravel(), h0_edges)

    # Test E: use PE redshift instead of SDSS host redshift
    # Pair each PE sample with itself: H0 = c * z_pe / dL
    h0_pe = C_KMS * zpe_s / dl_s
    results["E_pe_redshift_self"] = {
        "p16": float(np.quantile(h0_pe, 0.16)),
        "p50": float(np.quantile(h0_pe, 0.5)),
        "p84": float(np.quantile(h0_pe, 0.84)),
        "p025": float(np.quantile(h0_pe, 0.025)),
        "p975": float(np.quantile(h0_pe, 0.975)),
        "mode": float(np.median(h0_pe)),
        "n_pairs": len(h0_pe),
    }

    # Test F: sky-weighted median host redshift vs PE redshift
    z_med_host = weighted_quantile(z_g, w_g, [0.5])[0]
    z_med_pe = float(np.median(zpe_s))
    results["F_host_vs_pe_redshift"] = {
        "host_weighted_median_z": float(z_med_host),
        "pe_median_z": z_med_pe,
        "ratio": float(z_med_host / z_med_pe),
        "implied_H0_if_host_z_at_pe_distance": float(C_KMS * z_med_host / np.median(dl_s)),
    }

    # Test G: no Jacobian correction (raw pair weighting already in A)
    # Test H: magnitude-limited hosts only (bright cut)
    bright = mr_g < 17.0
    if bright.sum() > 10:
        z_b = z_g[bright]; w_b = w_g[bright] / w_g[bright].sum()
        h0_b = C_KMS * z_b[None, :] / dl_s[:, None]
        keepb = (h0_b >= h0_edges[0]) & (h0_b < h0_edges[-1])
        w_flatb = (w_b[None, :] * (h0_b / dl_s[:, None] ** 3)) * keepb
        results["H_flat_prior_bright_hosts_r_lt_17"] = h0_hist_summary(h0_b.ravel(), w_flatb.ravel(), h0_edges)

    # Test I: faint hosts only
    faint = mr_g >= 17.0
    if faint.sum() > 10:
        z_f = z_g[faint]; w_f = w_g[faint] / w_g[faint].sum()
        h0_f = C_KMS * z_f[None, :] / dl_s[:, None]
        keepf = (h0_f >= h0_edges[0]) & (h0_f < h0_edges[-1])
        w_flatf = (w_f[None, :] * (h0_f / dl_s[:, None] ** 3)) * keepf
        results["I_flat_prior_faint_hosts_r_ge_17"] = h0_hist_summary(h0_f.ravel(), w_flatf.ravel(), h0_edges)

    with open(os.path.join(OUT, "h0_diagnostic_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
