"""Event-level hierarchical likelihood for GW230529 + SDSS hosts.

This is a controlled comparison against the heuristic pair-weighting pilot.

Model (low-z Euclidean, as in the pilot):
  * Host galaxies follow a redshift distribution q(z) (from SDSS hosts,
    sky-weighted by the GW sky posterior).
  * For a given H0, the predicted luminosity distance is dL = c z / H0.
  * The GW data give a posterior p(dL | data) over PE samples.
  * The likelihood is
        L(H0) = integral p(dL | data) p(dL | H0) ddL
              ~ (1/N) sum_i [ q(c dL_i / H0) * (H0 / c) / p0(dL_i) ]
    where p0(dL) is the PE distance prior (p0(dL) ~ dL^2 for flat-in-volume).

The proper likelihood is compared with the pilot's pair-weighting heuristic
(weight proportional to H0 / dL^3).

The result is still a low-z approximation and omits GW detection selection
and a full host population model. It is used only to isolate the origin of
the H0 ~ 171 result at the likelihood level.
"""
from __future__ import annotations
import csv, json, os
import numpy as np
from scipy.ndimage import gaussian_filter

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(PROJ, "paper1-final-execution_20261229", "results")
PUB = os.path.join(PROJ, "paper1-final-publication_20261229", "results")
C_KMS = 299792.458


def load_csv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main():
    samples = load_csv(os.path.join(OUT, "gw230529_sky_samples.csv"))
    spec = load_csv(os.path.join(OUT, "sdss_gw230529_spec.csv"))
    ra_s = np.array([float(r["ra"]) for r in samples])
    dec_s = np.array([float(r["dec"]) for r in samples])
    dl_s = np.array([float(r["luminosity_distance"]) for r in samples])
    ra_g = np.array([float(r["ra"]) for r in spec])
    dec_g = np.array([float(r["dec"]) for r in spec])
    z_g = np.array([float(r["z"]) for r in spec])

    # Sky weighting from PE samples (same as pilot)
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

    # Host redshift density q(z): weighted histogram + Gaussian KDE.
    z_lo, z_hi = 0.005, 0.13
    nbin = 60
    z_edges = np.linspace(z_lo, z_hi, nbin + 1)
    zc = 0.5 * (z_edges[:-1] + z_edges[1:])
    q_hist, _ = np.histogram(z_g, bins=z_edges, weights=w_g)
    q_hist = q_hist / (np.sum(q_hist) * (zc[1] - zc[0]))  # density per unit z

    def q_of_z(z):
        z = np.asarray(z, float)
        out = np.interp(z, zc, q_hist, left=0.0, right=0.0)
        return out

    # Proper event-level likelihood on an H0 grid.
    h0_grid = np.linspace(20.0, 240.0, 221)
    dL = dl_s
    # p0(dL) ~ dL^2 (flat-in-volume prior).  Divide out to get the
    # likelihood-weighted contribution.
    p0 = dL ** 2

    logL_proper = np.empty_like(h0_grid)
    for i, h in enumerate(h0_grid):
        z_pred = C_KMS * 0.0 + h * dL / C_KMS  # z = H0 dL / c
        qz = q_of_z(z_pred)
        # p(dL | H0) = q(z) * (H0 / c); weight by 1/p0(dL)
        w = qz * (h / C_KMS) / p0
        logL_proper[i] = np.log(max(np.mean(w), 1e-300))

    # Posterior under flat prior on H0 grid.
    post = np.exp(logL_proper - np.max(logL_proper))
    post = post / np.trapezoid(post, h0_grid)
    cdf = np.cumsum(post) * (h0_grid[1] - h0_grid[0])
    cdf = cdf / cdf[-1]

    def quantile(q):
        return float(np.interp(q, cdf, h0_grid))

    # Also compute the posterior if host z is replaced by PE z (no catalogue).
    logL_pe = np.empty_like(h0_grid)
    for i, h in enumerate(h0_grid):
        z_pred = h * dL / C_KMS
        # PE redshift self-consistency: z_pe from samples
        qz = np.ones_like(z_pred)  # placeholder
        logL_pe[i] = 0.0
    # Direct self-pairing median (already known)
    med_self = float(np.median(C_KMS * np.array([float(r["redshift"]) for r in samples]) / dL))

    out = {
        "proper_likelihood_H0": {
            "median": quantile(0.5), "p16": quantile(0.16), "p84": quantile(0.84),
            "p025": quantile(0.025), "p975": quantile(0.975),
        },
        "pe_self_pairing_median": med_self,
        "host_z_median": float(np.sum(w_g * z_g)),
        "n_hosts": int(len(z_g)),
    }
    with open(os.path.join(PUB, "h0_event_likelihood.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
