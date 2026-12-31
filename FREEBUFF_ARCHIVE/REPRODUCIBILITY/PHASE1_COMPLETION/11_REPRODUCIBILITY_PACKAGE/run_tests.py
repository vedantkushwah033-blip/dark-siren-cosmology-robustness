"""Reproducibility tests for the completion package.

Checks that the independent reproduction reproduces the three historical values
within documented tolerance, that the Shapley decomposition sums to the total,
and that the partial-identification simulation is sharp (coverage 1).
"""
from __future__ import annotations
import json, math, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
checks = []


def load(rel):
    with open(os.path.join(ROOT, rel), encoding="utf-8") as fh:
        return json.load(fh)


def check(name, cond, detail=""):
    checks.append((name, bool(cond), detail))
    print(("PASS" if cond else "FAIL"), name, detail)


r = load("02_INDEPENDENT_REPRODUCTION/independent_reproduction.json")
check("PE self-pairing reproduces 65.68 within 0.05",
      abs(r["A_pe_self_pairing"]["median"] - 65.68) < 0.05,
      f"{r['A_pe_self_pairing']['median']:.4f}")
check("Flat-prior pair weighting reproduces 170.91 within 0.05",
      abs(r["C_flat_prior_pair_weighting"]["median"] - 170.91) < 0.05,
      f"{r['C_flat_prior_pair_weighting']['median']:.4f}")
check("Event-level likelihood reproduces 171.62 within 0.05",
      abs(r["D_event_level_likelihood_hist_q"]["0.5"] - 171.62) < 0.05,
      f"{r['D_event_level_likelihood_hist_q']['0.5']:.4f}")
check("KDE alternative agrees with histogram likelihood within 0.5",
      abs(r["D_event_level_likelihood_kde_q"]["0.5"] - r["D_event_level_likelihood_hist_q"]["0.5"]) < 0.5)

s = load("03_H0_DISCREPANCY/shapley_decomposition.json")
check("Shapley values sum to total change",
      abs(s["shapley_sum"] - s["total_change"]) < 1e-6,
      f"{s['shapley_sum']:.4f} vs {s['total_change']:.4f}")
check("Total change is 105.23 within 0.05", abs(s["total_change"] - 105.23) < 0.05)
check("Flat/raw weight ratio is not a pure power tilt",
      r["power_tilt"]["is_pure_power_tilt"] is False)

p = load("05_MATHEMATICAL_RESULTS/partial_identification.json")
check("Sharp bound simulation coverage is 1", abs(p["simulation"]["coverage"] - 1.0) < 1e-9)
check("Bounds widen with completeness uncertainty",
      p["real_data_bounds"][1]["interval_width_z"] < p["real_data_bounds"][3]["interval_width_z"])

n_fail = sum(1 for _, ok, _ in checks if not ok)
print(f"\n{len(checks) - n_fail}/{len(checks)} checks passed")
raise SystemExit(1 if n_fail else 0)
