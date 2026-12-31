"""Deep H0 discrepancy decomposition.

Decomposes the H0 ~ 171 result into:
  1. Redshift mismatch (host z vs PE z)
  2. Jacobian / flat-prior correction
  3. Distribution (tail) effects
  4. Sky weighting effects

All computations are deterministic on the preserved GW230529 + SDSS data.
"""
from __future__ import annotations
import csv, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(PROJ, "paper1-final-execution_20261229", "results")
PUB = os.path.join(PROJ, "paper1-final-publication_20261229", "results")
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


def h0_median(h0_pairs, pair_weights, h0_edges):
    h, _ = np.histogram(h0_pairs, bins=h0_edges, weights=pair_weights)
    hc = 0.5 * (h0_edges[:-1] + h0_edges[1:])
    h = h / h.sum()
    cdf = np.cumsum(h)
    return float(np.interp(0.5, cdf, hc))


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
    from scipy.ndimage import gaussian_filter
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

    h0_edges = np.arange(20.0, 240.0 + 2.0, 2.0)

    # --- Decomposition ---
    # 1. Redshift mismatch alone: scale host z by ratio to PE z
    z_med_host = float(weighted_quantile(z_g, w_g, [0.5])[0])
    z_med_pe = float(np.median(zpe_s))
    ratio_z = z_med_host / z_med_pe

    # 2. PE redshift self-pairing (no catalogue) -> baseline H0
    h0_pe = C_KMS * zpe_s / dl_s
    med_pe = float(np.median(h0_pe))

    # 3. Host z paired with PE dL, no Jacobian (raw)
    h0_raw = C_KMS * z_g[None, :] / dl_s[:, None]
    keep = (h0_raw >= h0_edges[0]) & (h0_raw < h0_edges[-1])
    w_raw = (w_g[None, :] * np.ones_like(h0_raw)) * keep
    med_raw = h0_median(h0_raw.ravel(), w_raw.ravel(), h0_edges)

    # 4. Host z paired with PE dL, with Jacobian (flat prior)
    w_flat = (w_g[None, :] * (h0_raw / dl_s[:, None] ** 3)) * keep
    med_flat = h0_median(h0_raw.ravel(), w_flat.ravel(), h0_edges)

    # 5. Sky weighting effect: uniform weights
    w_unif = np.ones(len(z_g)) / len(z_g)
    w_raw_u = (w_unif[None, :] * np.ones_like(h0_raw)) * keep
    w_flat_u = (w_unif[None, :] * (h0_raw / dl_s[:, None] ** 3)) * keep
    med_raw_u = h0_median(h0_raw.ravel(), w_raw_u.ravel(), h0_edges)
    med_flat_u = h0_median(h0_raw.ravel(), w_flat_u.ravel(), h0_edges)

    # 6. Effect of dL distribution: pair each host z with median dL
    med_dl = float(np.median(dl_s))
    h0_point = C_KMS * z_med_host / med_dl
    h0_point_pe = C_KMS * z_med_pe / med_dl

    # Decomposition table
    decomp = {
        "pe_redshift_self_pairing_median_H0": med_pe,
        "host_z_median": z_med_host,
        "pe_z_median": z_med_pe,
        "redshift_ratio": ratio_z,
        "host_z_with_median_dL_H0": h0_point,
        "pe_z_with_median_dL_H0": h0_point_pe,
        "raw_pairs_host_z_median_H0": med_raw,
        "flat_prior_host_z_median_H0": med_flat,
        "raw_pairs_uniform_weights_median_H0": med_raw_u,
        "flat_prior_uniform_weights_median_H0": med_flat_u,
        "jacobian_effect_raw_to_flat": med_flat - med_raw,
        "sky_weighting_effect_flat": med_flat - med_flat_u,
        "redshift_mismatch_effect": med_flat - med_pe,
    }

    # Save
    os.makedirs(PUB, exist_ok=True)
    with open(os.path.join(PUB, "h0_decomposition.json"), "w") as fh:
        json.dump(decomp, fh, indent=2)

    # Print
    print("=== H0 Discrepancy Decomposition ===")
    for k, v in decomp.items():
        print(f"  {k}: {v:.2f}" if isinstance(v, float) else f"  {k}: {v}")

    # Interpretation
    print()
    print("Interpretation:")
    print(f"  Baseline (PE redshift self-pairing): H0 = {med_pe:.1f}")
    print(f"  Host z is {ratio_z:.2f}x PE z -> naive point estimate H0 = {h0_point:.1f}")
    print(f"  Raw pair weighting (no Jacobian): H0 = {med_raw:.1f}")
    print(f"  Flat-prior pair weighting (with Jacobian): H0 = {med_flat:.1f}")
    print(f"  Jacobian correction adds {med_flat - med_raw:.1f}")
    print(f"  Sky weighting changes by {med_flat - med_flat_u:.1f}")
    print(f"  Total shift from baseline: {med_flat - med_pe:.1f}")

    # Save CSV summary
    rows = [
        {"component": "PE redshift self-pairing (baseline)", "H0_median": med_pe},
        {"component": "Host z with median dL (point)", "H0_median": h0_point},
        {"component": "Raw pair weighting (host z, no Jacobian)", "H0_median": med_raw},
        {"component": "Flat-prior pair weighting (host z, Jacobian)", "H0_median": med_flat},
        {"component": "Flat-prior uniform weights", "H0_median": med_flat_u},
    ]
    with open(os.path.join(PUB, "h0_decomposition.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["component", "H0_median"])
        w.writeheader()
        w.writerows(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
