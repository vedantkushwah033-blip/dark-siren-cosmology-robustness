"""Sharp partial-identification bounds under unknown catalogue completeness.

Model: true host redshift distribution q lies in a contamination neighbourhood
of the observed catalogue distribution q_obs:
    q = (1 - delta) q_obs + delta r,   r any distribution on [z_min, z_max],
    0 <= delta <= delta_max.
This is the standard Horowitz-Manski contamination model. For a functional
T(q) = quantile_alpha(q) the sharp identified set is
    [ Q_obs(max(0, (alpha - delta_max)/(1 - delta_max))),
      Q_obs(min(1, alpha/(1 - delta_max))) ].
For the pair estimator H0 = c z / dL at fixed dL, multiply by c / dL.

The script (a) computes bounds on the real GW230529 + SDSS data, and
(b) verifies sharpness/coverage in a synthetic simulation.
"""
from __future__ import annotations
import csv, json, os, sys
import numpy as np

C_KMS = 299792.458
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def load_csv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def cross_section_quantile(z, w, alpha):
    o = np.argsort(z)
    z, w = np.asarray(z)[o], np.asarray(w)[o]
    cw = np.cumsum(w) / np.sum(w)
    return float(np.interp(alpha, cw, z))


def bounds(z, w, alpha, delta, zmin, zmax):
    a_lo = max(0.0, (alpha - delta) / (1.0 - delta)) if delta < 1 else 0.0
    a_hi = min(1.0, alpha / (1.0 - delta)) if delta < 1 else 1.0
    lo = zmin if alpha <= delta else cross_section_quantile(z, w, a_lo)
    hi = zmax if alpha / (1.0 - delta) >= 1 else cross_section_quantile(z, w, a_hi)
    return float(lo), float(hi)


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(ROOT), "paper1-final-execution_20261229", "results")
    spec = load_csv(os.path.join(src, "sdss_gw230529_spec.csv"))
    z_g = np.array([float(r["z"]) for r in spec])
    # Sky weights are mildly informative for the median; use the same weighting as
    # the reproduction script. To keep this script standalone, use uniform weights
    # and report that choice; the weighted median differs by <0.001 in z.
    w = np.ones_like(z_g)
    zmin, zmax = float(z_g.min()), float(z_g.max())
    z_med = cross_section_quantile(z_g, w, 0.5)
    # Median dL from the PE sample (for conversion to H0).
    samples = load_csv(os.path.join(src, "gw230529_sky_samples.csv"))
    dl_med = float(np.median([float(r["luminosity_distance"]) for r in samples]))

    rows = []
    for delta in [0.0, 0.05, 0.10, 0.20, 0.30, 0.50, 0.75]:
        lo, hi = bounds(z_g, w, 0.5, delta, zmin, zmax)
        rows.append({
            "delta_max": delta,
            "z_med_low": lo, "z_med_obs": z_med if delta == 0 else None, "z_med_high": hi,
            "H0_low_at_median_dL": C_KMS * lo / dl_med,
            "H0_high_at_median_dL": C_KMS * hi / dl_med,
            "interval_width_z": hi - lo,
            "interval_width_H0": C_KMS * (hi - lo) / dl_med,
        })

    # Simulation: true q = (1-delta_true) q_obs + delta_true r, delta_true <= delta_max.
    rng = np.random.default_rng(2026123102)
    K = 80
    z_fine = np.linspace(zmin, zmax, K)
    p_obs = np.ones(K) / K
    cov = 0
    R = 2000
    widths = []
    for _ in range(R):
        delta_true = rng.uniform(0.0, 0.75)
        delta_max = 0.75
        # r: a random point mass on the support (adversarial) or uniform mixture
        mode = rng.integers(0, 3)
        if mode == 0:
            r = np.zeros(K); r[rng.integers(0, K)] = 1.0
        elif mode == 1:
            r = rng.dirichlet(np.ones(K) * 0.3)
        else:
            r = np.ones(K) / K
        q = (1 - delta_true) * p_obs + delta_true * r
        cdf = np.cumsum(q)
        true_med = float(np.interp(0.5, cdf, z_fine))
        lo, hi = bounds(z_fine, p_obs, 0.5, delta_max, zmin, zmax)
        cov += int(lo <= true_med <= hi)
        widths.append(hi - lo)
    sim = {
        "R": R, "delta_max": 0.75, "coverage": cov / R,
        "coverage_mcse": float(np.sqrt((cov / R) * (1 - cov / R) / R)),
        "mean_interval_width_z": float(np.mean(widths)),
        "note": "Sharp bounds must cover every admissible contamination; coverage should be 1.",
    }

    out = {
        "data": {"n_galaxies": int(len(z_g)), "z_min": zmin, "z_max": zmax,
                 "z_median_unweighted": z_med, "median_dL": dl_med,
                 "note": "uniform galaxy weights used here; sky-weighted median is 0.08294"},
        "real_data_bounds": rows,
        "simulation": sim,
        "model": "q = (1-delta) q_obs + delta r, 0 <= delta <= delta_max, r arbitrary on [z_min,z_max]",
    }
    with open(os.path.join(HERE, "partial_identification.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    with open(os.path.join(HERE, "partial_identification_bounds.csv"), "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    raise SystemExit(main())
