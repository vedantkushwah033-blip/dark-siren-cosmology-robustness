"""Order-averaged (Shapley) decomposition of the H0 shift 65.68 -> 170.91.

Three binary changes are defined:
  Z: host-galaxy redshift instead of PE redshift
  D: full pair distribution instead of plug-in median point estimate
  W: flat-prior pair weight H0/dL^3 instead of raw constant pair weight

All 2^3 = 8 corners are evaluated, with the median H0 on the 2 km/s/Mpc grid.
The Shapley value of each factor is the average marginal contribution over all
6 orderings. Pairwise interaction terms are reported as second differences.
"""
from __future__ import annotations
import itertools, json, os, sys
import numpy as np
import csv

C_KMS = 299792.458
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = HERE


def load_csv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def wquant(v, w, q):
    v = np.asarray(v, float); w = np.asarray(w, float)
    o = np.argsort(v); v, w = v[o], w[o]
    return float(np.interp(q, np.cumsum(w) / np.sum(w), v))


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.dirname(HERE)), "paper1-final-execution_20261229", "results")
    from scipy.ndimage import gaussian_filter
    samples = load_csv(os.path.join(src, "gw230529_sky_samples.csv"))
    spec = load_csv(os.path.join(src, "sdss_gw230529_spec.csv"))
    ra_s = np.array([float(r["ra"]) for r in samples])
    dec_s = np.array([float(r["dec"]) for r in samples])
    dl = np.array([float(r["luminosity_distance"]) for r in samples])
    zpe = np.array([float(r["redshift"]) for r in samples])
    ra_g = np.array([float(r["ra"]) for r in spec])
    dec_g = np.array([float(r["dec"]) for r in spec])
    z_g = np.array([float(r["z"]) for r in spec])

    ra_edges = np.linspace(0.0, 6.4, 129); dec_edges = np.linspace(-1.6, 1.6, 65)
    H, _, _ = np.histogram2d(ra_s, dec_s, bins=[ra_edges, dec_edges])
    H = gaussian_filter(H, sigma=(2.0, 2.0), mode="nearest")
    dens = H / (np.sum(H) * (ra_edges[1] - ra_edges[0]) * (dec_edges[1] - dec_edges[0]))
    ra_c = 0.5 * (ra_edges[:-1] + ra_edges[1:]); dec_c = 0.5 * (dec_edges[:-1] + dec_edges[1:])

    def sky(ra, dec):
        ix = np.clip(np.searchsorted(ra_c, ra) - 1, 0, len(ra_c) - 2)
        iy = np.clip(np.searchsorted(dec_c, dec) - 1, 0, len(dec_c) - 2)
        tx = np.clip((ra - ra_c[ix]) / (ra_c[1] - ra_c[0]), 0, 1)
        ty = np.clip((dec - dec_c[iy]) / (dec_c[1] - dec_c[0]), 0, 1)
        return ((1 - tx) * (1 - ty) * dens[ix, iy] + tx * (1 - ty) * dens[ix + 1, iy]
                + (1 - tx) * ty * dens[ix, iy + 1] + tx * ty * dens[ix + 1, iy + 1])

    p_g = sky(ra_g, dec_g) * np.cos(np.deg2rad(dec_g))
    w_g = p_g / p_g.sum()

    z_med_pe = float(np.median(zpe))
    z_med_host = wquant(z_g, w_g, 0.5)
    dl_med = float(np.median(dl))
    edges = np.arange(20.0, 242.0, 2.0)

    def med_full(zvec, wvec, flat):
        h = C_KMS * zvec[None, :] / dl[:, None]
        keep = (h >= 20) & (h < 240)
        w = wvec[None, :] * np.ones_like(h) * keep
        if flat:
            w = w * (h / dl[:, None] ** 3)
        hh, _ = np.histogram(h.ravel(), bins=edges, weights=w.ravel())
        hc = 0.5 * (edges[:-1] + edges[1:])
        cdf = np.cumsum(hh / hh.sum())
        return float(np.interp(0.5, cdf, hc))

    corners = {}
    # Z=0 PE z; Z=1 host z. D=0 point; D=1 full pairs. W=0 raw; W=1 flat.
    for Z, D, W in itertools.product([0, 1], repeat=3):
        key = f"Z{Z}D{D}W{W}"
        if D == 0:
            zref = z_med_host if Z else z_med_pe
            val = float(C_KMS * zref / dl_med)
        else:
            val = med_full(zpe if Z == 0 else z_g, np.ones_like(zpe) if Z == 0 else w_g, bool(W))
        corners[key] = val

    # Shapley values for adding factor f (turn from 0 to 1) for each of 3 factors.
    factors = ["Z", "D", "W"]
    shap = {}
    for f in factors:
        tot = 0.0
        for perm in itertools.permutations(factors):
            # state starts at 000; before f, the factors earlier in perm are 1
            state = {g: 0 for g in factors}
            for g in perm:
                if g == f:
                    k0 = f"Z{state['Z']}D{state['D']}W{state['W']}"
                    state2 = dict(state); state2[f] = 1
                    k1 = f"Z{state2['Z']}D{state2['D']}W{state2['W']}"
                    tot += corners[k1] - corners[k0]
                    break
                state[g] = 1
        shap[f] = tot / len(list(itertools.permutations(factors)))

    # Sequential decompositions for all 6 orderings, each starting from 000.
    sequences = {}
    for perm in itertools.permutations(factors):
        state = {g: 0 for g in factors}
        prev = corners["Z0D0W0"]
        path = [{"state": "Z0D0W0", "H0": prev}]
        for g in perm:
            state[g] = 1
            k = f"Z{state['Z']}D{state['D']}W{state['W']}"
            cur = corners[k]
            path.append({"factor": g, "state": k, "H0": cur, "delta": cur - prev})
            prev = cur
        sequences["".join(perm)] = path

    # Pairwise interactions: second difference at the third factor's other value.
    # I(f,g) = [f1g1 - f1g0 - f0g1 + f0g0], reported at the two values of the remaining factor.
    inter = {}
    for f, g in [("Z", "D"), ("Z", "W"), ("D", "W")]:
        rem = [x for x in factors if x not in (f, g)][0]
        vals = []
        for r in (0, 1):
            def c(ff, gg):
                s = {f: ff, g: gg, rem: r}
                return corners[f"Z{s['Z']}D{s['D']}W{s['W']}"]
            vals.append(c(1, 1) - c(1, 0) - c(0, 1) + c(0, 0))
        inter[f"{f}x{g}"] = vals

    total = corners["Z1D1W1"] - corners["Z0D0W0"]
    res = {
        "corners": corners,
        "shapley": shap,
        "shapley_sum": sum(shap.values()),
        "total_change": total,
        "sequential_decompositions": sequences,
        "order_dependence_Range_of_first_deltas": {
            f: [max(-1e9, 0) for f in []]  # placeholder removed below
        },
    }
    # order dependence summary
    od = {}
    for f in factors:
        deltas = []
        for perm, path in sequences.items():
            for step in path:
                if step.get("factor") == f:
                    deltas.append(step["delta"])
        od[f] = {"min": float(min(deltas)), "max": float(max(deltas)),
                 "range": float(max(deltas) - min(deltas)), "n": len(deltas)}
    res["order_dependence"] = od
    res["interactions"] = inter
    with open(os.path.join(OUT, "shapley_decomposition.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=2)
    with open(os.path.join(OUT, "shapley_corners.csv"), "w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh); wr.writerow(["state", "H0_median"])
        for k, v in corners.items():
            wr.writerow([k, v])
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    raise SystemExit(main())
