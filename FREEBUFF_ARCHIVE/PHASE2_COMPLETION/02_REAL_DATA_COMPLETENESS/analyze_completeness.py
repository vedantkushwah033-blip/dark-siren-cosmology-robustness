"""Analyse the SDSS DR18 magnitude counts and host-weighting sensitivity.

Uses the aggregate counts queried from SkyServer and the preserved spec
catalogue. Produces:
  - completeness proxy by r magnitude: spec/photo counts in the sky box;
  - host-redshift contamination bounds under uniform, sky, and
    luminosity-weighted host weights;
  - implied H0 bound intervals at median dL.
"""
from __future__ import annotations
import csv, json, os
import numpy as np
from scipy.ndimage import gaussian_filter

HERE = os.path.dirname(os.path.abspath(__file__))
P1 = os.path.join(os.path.dirname(os.path.dirname(HERE)), "FREEBUFF_DARK_SIREN_COMPLETION")
C_KMS = 299792.458


def load_csv(p):
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def q_exact(sorted_v, cw, alpha):
    if alpha <= 0:
        return float(sorted_v[0])
    if alpha >= 1:
        return float(sorted_v[-1])
    idx = int(np.searchsorted(cw, alpha, side="left"))
    return float(sorted_v[min(idx, len(sorted_v) - 1)])


def bounds(z, w, delta, alpha=0.5):
    o = np.argsort(z)
    z = np.asarray(z)[o]; w = np.asarray(w)[o]
    cw = np.cumsum(w) / w.sum()
    a_lo = max(0.0, (alpha - delta) / (1 - delta))
    a_hi = min(1.0, alpha / (1 - delta))
    return q_exact(z, cw, a_lo), q_exact(z, cw, a_hi)


def main():
    with open(os.path.join(HERE, "sdss_completeness_counts.json")) as fh:
        counts = json.load(fh)
    photo = {round(float(r["rbin"]), 2): int(r["n"]) for r in counts["queries"]["photo_counts_r"]["rows"]}
    spec = {round(float(r["rbin"]), 2): int(r["n"]) for r in counts["queries"]["spec_counts_r"]["rows"]}
    spec12 = {round(float(r["rbin"]), 2): int(r["n"]) for r in counts["queries"]["spec_counts_r_z012"]["rows"]}
    rows = []
    for b in sorted(photo):
        nph = photo[b]
        nsp = spec.get(b, 0)
        nsp12 = spec12.get(b, 0)
        rows.append({"rbin": b, "n_photo": nph, "n_spec_all": nsp, "n_spec_z_005_012": nsp12,
                     "spec_to_photo": nsp / nph if nph else None,
                     "spec_z012_to_photo": nsp12 / nph if nph else None})
    with open(os.path.join(HERE, "sdss_magnitude_completeness.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

    # host-weight sensitivity on preserved spec catalogue
    spec_rows = load_csv(os.path.join(P1, "01_DATA_PROVENANCE", "sdss_gw230529_spec.csv"))
    samp = load_csv(os.path.join(P1, "01_DATA_PROVENANCE", "gw230529_sky_samples.csv"))
    ra_s = np.array([float(r["ra"]) for r in samp]); dec_s = np.array([float(r["dec"]) for r in samp])
    dl = np.array([float(r["luminosity_distance"]) for r in samp])
    ra_g = np.array([float(r["ra"]) for r in spec_rows]); dec_g = np.array([float(r["dec"]) for r in spec_rows])
    z_g = np.array([float(r["z"]) for r in spec_rows]); mr = np.array([float(r["modelMag_r"]) for r in spec_rows])

    re = np.linspace(0, 6.4, 129); de = np.linspace(-1.6, 1.6, 65)
    H, _, _ = np.histogram2d(ra_s, dec_s, bins=[re, de])
    H = gaussian_filter(H, sigma=(2, 2), mode="nearest")
    dens = H / (H.sum() * (re[1] - re[0]) * (de[1] - de[0]))
    rc = 0.5 * (re[:-1] + re[1:]); dc = 0.5 * (de[:-1] + de[1:])

    def sky(ra, dec):
        ix = np.clip(np.searchsorted(rc, ra) - 1, 0, len(rc) - 2)
        iy = np.clip(np.searchsorted(dc, dec) - 1, 0, len(dc) - 2)
        tx = np.clip((ra - rc[ix]) / (rc[1] - rc[0]), 0, 1); ty = np.clip((dec - dc[iy]) / (dc[1] - dc[0]), 0, 1)
        return ((1 - tx) * (1 - ty) * dens[ix, iy] + tx * (1 - ty) * dens[ix + 1, iy]
                + (1 - tx) * ty * dens[ix, iy + 1] + tx * ty * dens[ix + 1, iy + 1])
    p_g = sky(ra_g, dec_g) * np.cos(np.deg2rad(dec_g))
    w_sky = p_g / p_g.sum()
    flux = 10 ** (-0.4 * (mr - 17.0))
    flux = np.clip(flux, 1e-3, 1e3)
    weight_schemes = {
        "uniform": np.ones_like(z_g),
        "sky": w_sky,
        "sky_times_flux": w_sky * flux,
        "sky_times_flux2": w_sky * flux ** 2,
    }
    dl_med = float(np.median(dl))
    deltas = [0.0, 0.05, 0.10, 0.20, 0.30, 0.50]
    weight_bounds = {}
    for name, w in weight_schemes.items():
        rec = []
        for d in deltas:
            lo, hi = bounds(z_g, w, d)
            rec.append({"delta_max": d, "z_low": lo, "z_high": hi,
                        "H0_low": C_KMS * lo / dl_med, "H0_high": C_KMS * hi / dl_med,
                        "width_z": hi - lo})
        weight_bounds[name] = rec

    out = {
        "completeness_table": rows,
        "spec_catalogue": {"n": int(len(z_g)), "r_min": float(mr.min()), "r_max": float(mr.max()),
                           "r_median": float(np.median(mr)),
                           "frac_r_gt_17_77": float(np.mean(mr > 17.77)),
                           "z_median_unweighted": float(np.median(z_g)),
                           "z_median_sky": float(np.interp(0.5, np.cumsum(w_sky[np.argsort(z_g)]) / w_sky.sum(), z_g[np.argsort(z_g)]))},
        "median_dL": dl_med,
        "weight_bounds": weight_bounds,
        "note": "Counts are aggregate SDSS DR18 SkyServer queries in the same sky box. spec/photo is a raw count ratio, not a full selection function; it mixes redshift and magnitude selection and does not include fibre collisions or the full parent population.",
    }
    with open(os.path.join(HERE, "sdss_completeness_analysis.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "completeness_table"}, indent=2))
    print("\ncompleteness table (selected bins):")
    for r in rows:
        if r["rbin"] <= 19 and r["rbin"] >= 13:
            print(r["rbin"], r["n_photo"], r["n_spec_all"], r["n_spec_z_005_012"],
                  None if r["spec_to_photo"] is None else round(r["spec_to_photo"], 3))


if __name__ == "__main__":
    main()
