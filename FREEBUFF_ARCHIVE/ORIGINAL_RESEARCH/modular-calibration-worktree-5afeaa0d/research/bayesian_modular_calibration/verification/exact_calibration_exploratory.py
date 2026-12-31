#!/usr/bin/env python3
"""EXPLORATORY exact calibration calculations (no Monte Carlo).  Experiment id: FPC-BMC-EXACT-001 (exploratory).
(a) exact prior-predictive (Bayesian) coverage of the 95% equal-tailed interval for u under each method;
(b) exact frequentist coverage at fixed (N, pi) with scale-invariant prior (c=0 outcomes counted as misses).
Writes verification/exact_calibration_results.json"""
import sys, json, pathlib, time, platform
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "code"))
from fp_modular import *
out = {"experiment_id": "FPC-BMC-EXACT-001", "status": "EXPLORATORY (deterministic enumeration; not confirmatory)",
       "python": platform.python_version(), "numpy": np.__version__, "bayes_coverage": [], "frequentist_coverage": []}
t0 = time.time()
for pr, v, cm in [(Prior(2, 3, 2.0, 0.05), 10, 300), (Prior(2, 3, 2.0, 0.05), 40, 300), (Prior(2, 3, 0.5, 0.01), 10, 900)]:
    row = {"prior": vars(pr) if hasattr(pr, "__dict__") else str(pr), "v": v, "cmax_umax": cm}
    for m in ("joint", "cut", "plugin"):
        cov, mass = bayes_coverage(pr, v, m, 0.95, cmax=cm, umax=cm); row[m] = cov; row["table_mass"] = mass
    out["bayes_coverage"].append(row); print(row)
for (N, pi, v) in [(60, 0.3, 10), (60, 0.3, 40), (60, 0.6, 10), (60, 0.6, 40), (200, 0.3, 40)]:
    row = {"prior": "Beta(2,3), scale-invariant N", "N": N, "pi": pi, "v": v, "P_c_eq_0": (1 - pi) ** N}
    for m in ("cut", "plugin"):
        row[m] = frequentist_coverage(Prior(2, 3, 0, 0), N, pi, v, m, 0.95, umax=3000)
    out["frequentist_coverage"].append(row); print(row)
out["wall_seconds"] = time.time() - t0
json.dump(out, open(pathlib.Path(__file__).with_name("exact_calibration_results.json"), "w"), indent=1)
