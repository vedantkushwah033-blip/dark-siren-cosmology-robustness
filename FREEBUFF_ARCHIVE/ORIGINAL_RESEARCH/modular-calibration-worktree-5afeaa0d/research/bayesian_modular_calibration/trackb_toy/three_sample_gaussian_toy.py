"""EXPLORATORY ALGEBRA CHECK (not evidence about Track B).

Exactly solvable Gaussian caricature of a three-source modular analysis:
  validation  ybar ~ N(theta, sv2/nv)     (selection-model information)
  catalogue   chat ~ N(phi,   sc2/nc)     (host-density information)
  events      xbar ~ N(h + a*theta + b*phi, se2/ne)
Target h. Flat priors. Estimator hhat = xbar - a*ybar - b*chat.
Posteriors for h:
  plug-in : N(hhat, se2/ne)                          (theta, phi fixed at estimates)
  cut     : N(hhat, se2/ne + a^2 sv2/nv)             (theta uncertainty, phi plugged in)
  joint   : N(hhat, se2/ne + a^2 sv2/nv + b^2 sc2/nc) (all three; exact under flat priors)
Frequentist sampling variance of hhat: V_true = se2/ne + a^2 sv2/nv + b^2 sc2/nc.
Exact coverage of a central 95% interval with posterior variance V: 2*Phi(1.96*sqrt(V/V_true)) - 1.
This script compares that formula with Monte Carlo (fixed seed). It checks arithmetic only.
"""
import json
import numpy as np
from scipy.stats import norm

rng = np.random.default_rng(20261213)
z = norm.ppf(0.975)
a = b = 1.0
se2 = sv2 = sc2 = 1.0
R = 400_000
rows = []
for ne, nv, nc in [(30, 100, 1200), (30, 100, 100), (30, 500, 60), (200, 100, 200), (30, 1000, 30), (1000, 100, 1000)]:
    h, th, ph = 70.0, 0.3, 1.2
    ybar = rng.normal(th, np.sqrt(sv2 / nv), R)
    chat = rng.normal(ph, np.sqrt(sc2 / nc), R)
    xbar = rng.normal(h + a * th + b * ph, np.sqrt(se2 / ne), R)
    hhat = xbar - a * ybar - b * chat
    Vt = se2 / ne + a * a * sv2 / nv + b * b * sc2 / nc
    posts = {"plugin": se2 / ne, "cut": se2 / ne + a * a * sv2 / nv, "joint": Vt}
    out = {"n_events": ne, "n_validation": nv, "n_catalogue": nc, "V_true": Vt}
    for k, V in posts.items():
        exact = 2 * norm.cdf(z * np.sqrt(V / Vt)) - 1
        mc = float(np.mean(np.abs(h - hhat) <= z * np.sqrt(V)))
        se = float(np.sqrt(exact * (1 - exact) / R))
        out[k] = {"exact": float(exact), "mc": mc, "mc_se": se, "z_discrepancy": float((mc - exact) / se)}
    rows.append(out)
print(json.dumps(rows, indent=1))
json.dump(rows, open("three_sample_gaussian_toy_results.json", "w"), indent=1)
