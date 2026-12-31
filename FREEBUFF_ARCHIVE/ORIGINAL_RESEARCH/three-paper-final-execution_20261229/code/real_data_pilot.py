"""Real-data feasibility pilot: GW230529 posterior + SDSS DR18 spectroscopic hosts.

This is an exploratory pipeline test, not a validated H0 measurement. It uses:
- GWTC-4.0 PE samples for GW230529_181500 (Zenodo 16053484, variant C00:IMRPhenomNSBH);
- SDSS DR18 SkyServer spectroscopic galaxies in the 99% sky box.
The H0 posterior uses a low-redshift Euclidean approximation and an approximate
flat-H0 prior correction. Selection incompleteness of SDSS is not corrected.
"""
from __future__ import annotations
import csv, json, math, os
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.stats import gaussian_kde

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


def main():
    samples = load_csv(os.path.join(OUT, "gw230529_sky_samples.csv"))
    spec = load_csv(os.path.join(OUT, "sdss_gw230529_spec.csv"))
    photo = load_csv(os.path.join(OUT, "sdss_gw230529_photo.csv"))
    ra_s = np.array([float(r["ra"]) for r in samples])
    dec_s = np.array([float(r["dec"]) for r in samples])
    dl_s = np.array([float(r["luminosity_distance"]) for r in samples])
    zpe_s = np.array([float(r["redshift"]) for r in samples])

    ra_g = np.array([float(r["ra"]) for r in spec])
    dec_g = np.array([float(r["dec"]) for r in spec])
    z_g = np.array([float(r["z"]) for r in spec])
    zerr_g = np.array([float(r["zErr"]) for r in spec])
    mr_g = np.array([float(r["modelMag_r"]) for r in spec])

    # Sky posterior density on a fine RA/Dec histogram, then smooth by 0.10 deg.
    ra_edges = np.linspace(0.0, 6.4, 129)   # 0.05 deg bins
    dec_edges = np.linspace(-1.6, 1.6, 65)  # 0.05 deg bins
    H, _, _ = np.histogram2d(ra_s, dec_s, bins=[ra_edges, dec_edges])
    H = gaussian_filter(H, sigma=(2.0, 2.0), mode="nearest")
    # Convert cell counts to density per deg^2, then interpolate at arbitrary points.
    area = (ra_edges[1] - ra_edges[0]) * (dec_edges[1] - dec_edges[0])
    dens = H / (np.sum(H) * area)

    # Bilinear interpolation on bin centres.
    ra_c = 0.5 * (ra_edges[:-1] + ra_edges[1:])
    dec_c = 0.5 * (dec_edges[:-1] + dec_edges[1:])
    def sky_density(ra, dec):
        ix = np.clip(np.searchsorted(ra_c, ra) - 1, 0, len(ra_c) - 2)
        iy = np.clip(np.searchsorted(dec_c, dec) - 1, 0, len(dec_c) - 2)
        tx = np.clip((ra - ra_c[ix]) / (ra_c[1] - ra_c[0]), 0, 1)
        ty = np.clip((dec - dec_c[iy]) / (dec_c[1] - dec_c[0]), 0, 1)
        return ((1 - tx) * (1 - ty) * dens[ix, iy] + tx * (1 - ty) * dens[ix + 1, iy]
                + (1 - tx) * ty * dens[ix, iy + 1] + tx * ty * dens[ix + 1, iy + 1])

    p_s_g = sky_density(ra_s, dec_s)
    p_g = sky_density(ra_g, dec_g)
    # Solid-angle factor cos(dec), though |dec| < 1.5 deg so this is a tiny correction.
    p_g = p_g * np.cos(np.deg2rad(dec_g))
    w_g = p_g / p_g.sum()

    # Credible sky regions from sample posterior density.
    thresh90 = np.quantile(p_s_g, 0.10)
    thresh50 = np.quantile(p_s_g, 0.50)
    n90 = int(np.sum(p_g >= thresh90))
    n50 = int(np.sum(p_g >= thresh50))
    mask90 = p_g >= thresh90
    mask50 = p_g >= thresh50

    # Effective number of catalogue hosts under sky weighting.
    ess = float(1.0 / np.sum(w_g ** 2))
    z_q = weighted_quantile(z_g, w_g, [0.16, 0.5, 0.84])
    z_q_90 = weighted_quantile(z_g[mask90], p_g[mask90], [0.16, 0.5, 0.84])
    r_q = weighted_quantile(mr_g, w_g, [0.16, 0.5, 0.84])

    # Bootstrap the finite-catalogue weighted median redshift.
    rng = np.random.default_rng(2026122941)
    boot = []
    for _ in range(1000):
        idx = rng.integers(0, len(z_g), len(z_g))
        ww = w_g[idx]
        if ww.sum() > 0:
            boot.append(weighted_quantile(z_g[idx], ww, [0.5])[0])
    boot = np.array(boot)

    # Approximate H0 posterior from PE samples paired with SDSS hosts.
    # PE distance prior is approximately p0(dL) ~ dL^2 (low-z uniform volume).
    # Target flat p(H0) therefore needs pair weight proportional to H0/dL^3.
    h0_edges = np.arange(20.0, 240.0 + 2.0, 2.0)
    hist_flat = np.zeros(len(h0_edges) - 1)
    hist_raw = np.zeros(len(h0_edges) - 1)
    d_s = dl_s[:, None]
    z_row = z_g[None, :]
    h0 = C_KMS * z_row / d_s
    # include only physically relevant pairs within the histogram
    keep = (h0 >= h0_edges[0]) & (h0 < h0_edges[-1])
    w_flat = (w_g[None, :] * (h0 / d_s ** 3)) * keep
    w_raw = (w_g[None, :] * np.ones_like(h0)) * keep
    h_flat, _ = np.histogram(h0, bins=h0_edges, weights=w_flat)
    h_raw, _ = np.histogram(h0, bins=h0_edges, weights=w_raw)
    hc = 0.5 * (h0_edges[:-1] + h0_edges[1:])

    def hist_summary(h):
        h = h / h.sum()
        cdf = np.cumsum(h)
        q = [float(np.interp(x, cdf, hc)) for x in (0.16, 0.5, 0.84, 0.025, 0.975)]
        mode = float(hc[int(np.argmax(h))])
        return {"p16": q[0], "p50": q[1], "p84": q[2], "p025": q[3], "p975": q[4], "mode": mode}

    out = {
        "event": "GW230529_181500",
        "gw_variant": "GWTC-4.0 C00:IMRPhenomNSBH",
        "pe_samples": int(len(samples)),
        "sdss_spec_galaxies": int(len(spec)),
        "sdss_photo_galaxies_r_lt_17.77": int(len(photo)),
        "sky_box": {"ra": [0.0, 6.3], "dec": [-1.5, 1.5]},
        "pe_sky_quantiles_deg": {
            "ra": [float(x) for x in np.quantile(ra_s, [0.01, 0.05, 0.5, 0.95, 0.99])],
            "dec": [float(x) for x in np.quantile(dec_s, [0.01, 0.05, 0.5, 0.95, 0.99])],
        },
        "pe_distance_quantiles_mpc": [float(x) for x in np.quantile(dl_s, [0.01, 0.16, 0.5, 0.84, 0.99])],
        "spec_galaxies_in_50pct_sky_region": n50,
        "spec_galaxies_in_90pct_sky_region": n90,
        "kish_ess_sky_weights": ess,
        "max_sky_weight": float(np.max(w_g)),
        "sky_weighted_spec_redshift": {"p16": float(z_q[0]), "p50": float(z_q[1]), "p84": float(z_q[2])},
        "sky_weighted_90pct_region_redshift": {"p16": float(z_q_90[0]), "p50": float(z_q_90[1]), "p84": float(z_q_90[2])},
        "sky_weighted_spec_r_mag": {"p16": float(r_q[0]), "p50": float(r_q[1]), "p84": float(r_q[2])},
        "bootstrap_weighted_median_z": {"mean": float(np.mean(boot)), "sd": float(np.std(boot, ddof=1)),
                                         "p025": float(np.quantile(boot, 0.025)), "p975": float(np.quantile(boot, 0.975))},
        "h0_flat_prior_pair_weight": hist_summary(h_flat),
        "h0_no_prior_correction_raw_pairs": hist_summary(h_raw),
        "h0_note": "Exploratory low-z spectral-siren pilot only. SDSS spectroscopic incompleteness is not corrected. Not a validated H0 measurement.",
        "h0_pairs_in_range": int(np.sum(keep)),
        "h0_pairs_total": int(h0.size),
        "h0_grid_edges": [float(x) for x in h0_edges],
        "h0_flat_hist_density": [float(x) for x in (h_flat / h_flat.sum())],
        "h0_raw_hist_density": [float(x) for x in (h_raw / h_raw.sum())],
    }
    with open(os.path.join(OUT, "real_data_pilot_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    rows = [{"h0": float(hc[i]), "flat_density": float(h_flat[i] / h_flat.sum()),
             "raw_density": float(h_raw[i] / h_raw.sum())} for i in range(len(hc))]
    with open(os.path.join(OUT, "real_data_pilot_h0_hist.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(json.dumps({k: v for k, v in out.items() if not k.endswith("_hist_density")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
