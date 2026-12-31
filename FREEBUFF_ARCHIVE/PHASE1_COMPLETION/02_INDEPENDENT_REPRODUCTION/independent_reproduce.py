"""Independent reproduction of the three historical H0 estimates.

Reads the preserved GW230529 PE samples and SDSS DR18 host catalogue from the
existing package (read-only). Implements the low-z pair-weighting estimator and
the event-level likelihood from scratch. Writes JSON results.

This script is independent of paper1-final-publication_20261229/code/*.py; it
follows the documented method description and does not import those modules.
"""
from __future__ import annotations
import csv, json, os, sys
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.stats import gaussian_kde

C_KMS = 299792.458


def load_csv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def weighted_quantile(values, weights, qs):
    v = np.asarray(values, float)
    w = np.asarray(weights, float)
    order = np.argsort(v)
    v, w = v[order], w[order]
    cw = np.cumsum(w) / np.sum(w)
    return np.interp(qs, cw, v)


def sky_weights(ra_s, dec_s, ra_g, dec_g):
    # Documented method: 0.05 deg histogram, Gaussian smoothing sigma=2 bins.
    ra_edges = np.linspace(0.0, 6.4, 129)
    dec_edges = np.linspace(-1.6, 1.6, 65)
    H, _, _ = np.histogram2d(ra_s, dec_s, bins=[ra_edges, dec_edges])
    H = gaussian_filter(H, sigma=(2.0, 2.0), mode="nearest")
    area = (ra_edges[1] - ra_edges[0]) * (dec_edges[1] - dec_edges[0])
    dens = H / (np.sum(H) * area)
    ra_c = 0.5 * (ra_edges[:-1] + ra_edges[1:])
    dec_c = 0.5 * (dec_edges[:-1] + dec_edges[1:])

    def interp(ra, dec):
        ix = np.clip(np.searchsorted(ra_c, ra) - 1, 0, len(ra_c) - 2)
        iy = np.clip(np.searchsorted(dec_c, dec) - 1, 0, len(dec_c) - 2)
        tx = np.clip((ra - ra_c[ix]) / (ra_c[1] - ra_c[0]), 0, 1)
        ty = np.clip((dec - dec_c[iy]) / (dec_c[1] - dec_c[0]), 0, 1)
        return ((1 - tx) * (1 - ty) * dens[ix, iy] + tx * (1 - ty) * dens[ix + 1, iy]
                + (1 - tx) * ty * dens[ix, iy + 1] + tx * ty * dens[ix + 1, iy + 1])

    p_g = interp(ra_g, dec_g) * np.cos(np.deg2rad(dec_g))
    return p_g, p_g / p_g.sum()


def hist_median(vals, weights, edges):
    h, _ = np.histogram(vals, bins=edges, weights=weights)
    h = h / h.sum()
    hc = 0.5 * (edges[:-1] + edges[1:])
    cdf = np.cumsum(h)
    return float(np.interp(0.5, cdf, hc)), h, hc


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
        "paper1-final-execution_20261229", "results")
    outdir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                          "02_INDEPENDENT_REPRODUCTION")
    samples = load_csv(os.path.join(src, "gw230529_sky_samples.csv"))
    spec = load_csv(os.path.join(src, "sdss_gw230529_spec.csv"))
    photo = load_csv(os.path.join(src, "sdss_gw230529_photo.csv"))

    ra_s = np.array([float(r["ra"]) for r in samples])
    dec_s = np.array([float(r["dec"]) for r in samples])
    dl = np.array([float(r["luminosity_distance"]) for r in samples])
    zpe = np.array([float(r["redshift"]) for r in samples])
    ra_g = np.array([float(r["ra"]) for r in spec])
    dec_g = np.array([float(r["dec"]) for r in spec])
    z_g = np.array([float(r["z"]) for r in spec])
    mr_g = np.array([float(r["modelMag_r"]) for r in spec])

    p_g, w_g = sky_weights(ra_s, dec_s, ra_g, dec_g)
    edges = np.arange(20.0, 242.0, 2.0)

    # A. PE self-pairing.
    h0_pe = C_KMS * zpe / dl
    pe = {
        "median": float(np.median(h0_pe)),
        "mean": float(np.mean(h0_pe)),
        "sd": float(np.std(h0_pe, ddof=1)),
        "p16": float(np.quantile(h0_pe, 0.16)),
        "p50": float(np.quantile(h0_pe, 0.50)),
        "p84": float(np.quantile(h0_pe, 0.84)),
        "p025": float(np.quantile(h0_pe, 0.025)),
        "p975": float(np.quantile(h0_pe, 0.975)),
        "mode_hist": hist_median(h0_pe, np.ones_like(h0_pe), edges)[0],
    }

    # F. Redshift summary.
    z_med_host = float(weighted_quantile(z_g, w_g, [0.5])[0])
    z_med_pe = float(np.median(zpe))
    med_dl = float(np.median(dl))

    # B/C pair weighting.
    h0_pair = C_KMS * z_g[None, :] / dl[:, None]
    keep = (h0_pair >= 20.0) & (h0_pair < 240.0)
    raw = w_g[None, :] * np.ones_like(h0_pair) * keep
    flat = w_g[None, :] * (h0_pair / dl[:, None] ** 3) * keep
    raw_med, raw_hist, hc = hist_median(h0_pair.ravel(), raw.ravel(), edges)
    flat_med, flat_hist, _ = hist_median(h0_pair.ravel(), flat.ravel(), edges)

    def interval(h):
        cdf = np.cumsum(h)
        return {q: float(np.interp(q, cdf, hc)) for q in (0.16, 0.5, 0.84, 0.025, 0.975)}

    pairs = {
        "n_pairs_total": int(h0_pair.size),
        "n_pairs_in_range": int(np.sum(keep)),
        "host_weighted_median_z": z_med_host,
        "pe_median_z": z_med_pe,
        "redshift_ratio": z_med_host / z_med_pe,
        "point_host_z_median_dL_H0": float(C_KMS * z_med_host / med_dl),
        "point_pe_z_median_dL_H0": float(C_KMS * z_med_pe / med_dl),
        "raw_pair_median": raw_med,
        "raw_pair_interval": interval(raw_hist),
        "flat_pair_median": flat_med,
        "flat_pair_interval": interval(flat_hist),
        "kish_ess": float(1.0 / np.sum(w_g ** 2)),
        "n_galaxies": int(len(spec)),
        "n_photo": int(len(photo)),
    }

    # Event-level likelihood (histogram q(z), 60 bins on [0.005, 0.13]).
    z_edges = np.linspace(0.005, 0.13, 61)
    zc = 0.5 * (z_edges[:-1] + z_edges[1:])
    q_hist, _ = np.histogram(z_g, bins=z_edges, weights=w_g)
    q_hist = q_hist / (np.sum(q_hist) * (zc[1] - zc[0]))

    def q_hist_fn(z):
        return np.interp(z, zc, q_hist, left=0.0, right=0.0)

    hgrid = np.linspace(20.0, 240.0, 221)

    def event_posterior(qfn):
        logL = np.empty_like(hgrid)
        for i, h in enumerate(hgrid):
            z_pred = h * dl / C_KMS
            w = qfn(z_pred) * (h / C_KMS) / (dl ** 2)
            logL[i] = np.log(max(float(np.mean(w)), 1e-300))
        post = np.exp(logL - logL.max())
        post = post / np.trapezoid(post, hgrid)
        cdf = np.cumsum(post) * (hgrid[1] - hgrid[0])
        cdf = cdf / cdf[-1]
        return {str(q): float(np.interp(q, cdf, hgrid)) for q in (0.16, 0.5, 0.84, 0.025, 0.975)}

    event_hist = event_posterior(q_hist_fn)

    # Independent alternative: Gaussian KDE for q(z) (Scott rule, weighted via resampling-free weighted KDE formula).
    # Use weighted KDE with linear binning: evaluate on z grid by direct weighted Gaussian kernel.
    h_n = 1.06 * np.std(z_g) * len(z_g) ** (-1 / 5)

    def q_kde(z):
        z = np.asarray(z, float)
        # chunked weighted KDE
        out = np.empty_like(z)
        for s in range(0, len(z), 200):
            zz = z[s:s + 200]
            k = np.exp(-0.5 * ((zz[:, None] - z_g[None, :]) / h_n) ** 2)
            out[s:s + 200] = (k @ w_g) / (h_n * np.sqrt(2 * np.pi) * np.sum(w_g))
        return out

    event_kde = event_posterior(q_kde)

    # Power-tilt test.
    # (i) On the raw host-z pair distribution, weight by H0^k.
    tilt_medians = {}
    for k in (-2.0, -1.0, 0.0, 0.5, 1.0, 1.5, 2.0, 3.0):
        wk = w_g[None, :] * (h0_pair ** k) * keep
        tilt_medians[str(k)] = hist_median(h0_pair.ravel(), wk.ravel(), edges)[0]

    # Find k that maps raw-pair median (113.19) to flat-pair median (170.91).
    from scipy.optimize import brentq

    def f(k):
        wk = w_g[None, :] * (h0_pair ** k) * keep
        return hist_median(h0_pair.ravel(), wk.ravel(), edges)[0] - flat_med

    k_eff_pair = float(brentq(f, -3.0, 6.0, xtol=1e-3))

    # (ii) On the PE self-pair distribution, weight by H0^k.
    pe_tilt = {}
    for k in (-2.0, -1.0, 0.0, 1.0, 2.0, 3.0):
        w = h0_pe ** k
        order = np.argsort(h0_pe)
        vv, ww = h0_pe[order], w[order]
        cw = np.cumsum(ww) / np.sum(ww)
        pe_tilt[str(k)] = float(np.interp(0.5, cw, vv))

    def g(k):
        w = h0_pe ** k
        order = np.argsort(h0_pe)
        vv, ww = h0_pe[order], w[order]
        cw = np.cumsum(ww) / np.sum(ww)
        return float(np.interp(0.5, cw, vv)) - flat_med

    # The PE self-pairing support has a finite upper end; a pure power tilt may
    # not reach the flat-pair median.  Report the largest attainable median and
    # the k that gets closest, instead of forcing a root.
    pe_max_median = float(np.max(h0_pe))
    if g(-5.0) * g(20.0) < 0:
        k_eff_pe = float(brentq(g, -5.0, 20.0, xtol=1e-3))
        pe_note = "finite k reaches flat-pair median"
    else:
        k_eff_pe = float("nan")
        pe_note = ("no finite k in [-5,20] reaches flat-pair median; max PE self H0 = %.3f"
                   % pe_max_median)

    # Exact relation of the flat-prior weight to a power tilt:
    # flat/raw weight = H0 * dL^-3.  Regress log(flat/raw) on log(H0) among in-range pairs.
    # Use a random subsample of pairs to keep memory bounded.
    rng = np.random.default_rng(2026123101)
    idx_i = rng.integers(0, len(dl), 200000)
    idx_j = rng.integers(0, len(z_g), 200000)
    hh = C_KMS * z_g[idx_j] / dl[idx_i]
    kk = (hh >= 20) & (hh < 240)
    lr = np.log(hh[kk]) - 3.0 * np.log(dl[idx_i][kk])
    x = np.log(hh[kk])
    slope = float(np.polyfit(x, lr, 1)[0])
    corr = float(np.corrcoef(x, lr)[0, 1])

    res = {
        "data_counts": {"pe_samples": len(samples), "sdss_spec": len(spec), "sdss_photo": len(photo)},
        "A_pe_self_pairing": pe,
        "B_raw_pair_weighting_host_z": pairs["raw_pair_interval"] | {"median": raw_med},
        "C_flat_prior_pair_weighting": pairs["flat_pair_interval"] | {"median": flat_med},
        "D_event_level_likelihood_hist_q": event_hist,
        "D_event_level_likelihood_kde_q": event_kde,
        "redshift": {
            "host_weighted_median": z_med_host,
            "pe_median": z_med_pe,
            "ratio": z_med_host / z_med_pe,
            "host_sky_weighted_mean_z": float(np.sum(w_g * z_g)),
            "median_dL": med_dl,
            "point_host_z_H0": float(C_KMS * z_med_host / med_dl),
            "point_pe_z_H0": float(C_KMS * z_med_pe / med_dl),
        },
        "power_tilt": {
            "raw_pair_median_vs_k": tilt_medians,
            "k_eff_pair_raw_to_flat": k_eff_pair,
            "pe_self_median_vs_k": pe_tilt,
            "k_eff_pe_self_to_flat_median": k_eff_pe,
            "pe_self_tilt_note": pe_note,
            "pe_self_max_H0": pe_max_median,
            "weight_ratio_flat_over_raw": "H0 * dL^-3",
            "regression_slope_log_weight_ratio_on_log_H0": slope,
            "corr_log_weight_ratio_log_H0": corr,
            "is_pure_power_tilt": False,
            "note": "Flat weight equals raw weight times H0*dL^-3; dL^-3 varies across pairs.",
        },
        "kish_ess": pairs["kish_ess"],
        "n_pairs_in_range": pairs["n_pairs_in_range"],
    }
    with open(os.path.join(outdir, "independent_reproduction.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    raise SystemExit(main())
