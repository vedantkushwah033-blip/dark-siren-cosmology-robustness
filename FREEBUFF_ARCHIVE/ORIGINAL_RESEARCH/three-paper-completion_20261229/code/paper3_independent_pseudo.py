"""Paper 3 follow-up: independent high-resolution pseudo-target recomputation.

Re-implements the toy truth definitions and selected likelihood with a
different quadrature/grid from the audit code, then recomputes S0-S5 targets.
No import of the Paper 3 audit code.
"""
from __future__ import annotations
import csv, json, math, os
import numpy as np
from scipy.integrate import trapezoid, quad
from scipy.optimize import minimize_scalar, brentq
from scipy.special import expit, ndtr
from scipy.stats import norm

OUT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
C = 299792.458
ZMIN, ZMAX = 0.01, 0.40
CENTER, SCALE = 0.205, 0.195
H0_TRUE, SIGMA, THRESH = 70.0, 140.0, 250.0
Z = np.linspace(ZMIN, ZMAX, 4001)
D = np.linspace(THRESH, 3000.0, 1200)

def lam(z):
    return 1.0 + 2.2 * np.exp(-0.5 * ((z - 0.105) / 0.025) ** 2) + 1.6 * np.exp(-0.5 * ((z - 0.275) / 0.040) ** 2)

def hbase(z):
    return 1.0 + 1.5 * (z - ZMIN) / (ZMAX - ZMIN)

def xcoord(z):
    return (z - CENTER) / SCALE

def design(z, deg):
    x = xcoord(z)
    return np.column_stack([np.ones_like(x), x, x * x])[:, :deg + 1] if deg == 1 else np.column_stack([np.ones_like(x), x, x * x])

def quad_alpha(gamma):
    grid = np.linspace(ZMIN, ZMAX, 20001)
    L = lam(grid); x = xcoord(grid); w = L / trapezoid(L, grid)
    x2c = trapezoid(w * x * x, grid)
    if gamma == 0:
        return 0.0
    def f(a):
        return trapezoid(w * expit(a - 3.9 * x + gamma * (x * x - x2c)), grid) - trapezoid(w * expit(-3.9 * x), grid)
    return float(brentq(f, -40, 40, xtol=1e-13))

def pi_quad(z, gamma):
    a, x2c = quad_alpha(gamma), None
    grid = np.linspace(ZMIN, ZMAX, 20001); xg = xcoord(grid); L = lam(grid)
    x2c = trapezoid(L * xg * xg, grid) / trapezoid(L, grid)
    x = xcoord(z)
    return expit(a - 3.9 * x + gamma * (x * x - x2c))

def pi_floor(z, fl):
    return fl + (1.0 - fl) / (1.0 + np.exp((z - 0.22) / 0.05))

def py_out(z):
    return expit(1.5 * xcoord(z))

def fit_weighted_logit(X, ptrue, w):
    th = np.zeros(X.shape[1])
    for _ in range(100):
        p = expit(X @ th)
        sc = X.T @ (w * (ptrue - p))
        H = (X * (w * p * (1 - p))[:, None]).T @ X
        step = np.linalg.solve(H, sc)
        th += step
        if np.max(np.abs(step)) < 1e-13:
            break
    return th, float(np.max(np.abs(X.T @ (w * (ptrue - expit(X @ th))))))

def working_parts(name):
    L = lam(Z); g = L / trapezoid(L, Z); h0 = hbase(Z)
    if name in ("S0", "S1"):
        gamma = 0.0 if name == "S0" else 1.0
        pi = pi_quad(Z, gamma)
        th, res = fit_weighted_logit(design(Z, 1), pi, g)
        pw = expit(design(Z, 1) @ th)
        return L * h0, L * h0 * pi / pw, th, res
    if name == "S2":
        pi = pi_quad(Z, 1.0)
        th, res = fit_weighted_logit(design(Z, 2), pi, g)
        pw = expit(design(Z, 2) @ th)
        return L * h0, L * h0 * pi / pw, th, res
    if name in ("S3", "S4"):
        fl = 0.10 if name == "S3" else 0.02
        pi = pi_floor(Z, fl)
        th, res = fit_weighted_logit(design(Z, 1), pi, g)
        pw = expit(design(Z, 1) @ th)
        return L * h0, L * h0 * pi / pw, th, res
    if name == "S5":
        grid = np.linspace(ZMIN, ZMAX, 20001)
        Lg = lam(grid); w = Lg / trapezoid(Lg, grid); xg = xcoord(grid)
        pyg = expit(1.5 * xg)
        def avg(a):
            p0 = expit(a - 1.5 * xg); p1 = expit(a - 1.5 * xg + 1.5 + 2.0 * xg)
            return trapezoid(w * ((1 - pyg) * p0 + pyg * p1), grid)
        alpha = float(brentq(lambda a: avg(a) - 0.35, -30, 30, xtol=1e-13))
        py = py_out(Z); x = xcoord(Z)
        p0 = expit(alpha - 1.5 * x); p1 = expit(alpha - 1.5 * x + 1.5 + 2.0 * x)
        # weighted working joint [1,x,y]
        X0 = np.column_stack([np.ones_like(x), x, np.zeros_like(x)])
        X1 = np.column_stack([np.ones_like(x), x, np.ones_like(x)])
        X = np.vstack([X0, X1]); ww = np.concatenate([g * (1 - py), g * py])
        pt = np.concatenate([p0, p1])
        th, res = fit_weighted_logit(X, pt, ww)
        q0 = expit(np.column_stack([np.ones_like(x), x, np.zeros_like(x)]) @ th)
        q1 = expit(np.column_stack([np.ones_like(x), x, np.ones_like(x)]) @ th)
        kappa = math.log(4.0)
        ftrue = L * h0 * ((1 - py) + py * np.exp(kappa))
        fwork = L * h0 * ((1 - py) * p0 / q0 + py * p1 * np.exp(kappa) / q1)
        return ftrue, fwork, th, res
    raise ValueError(name)

def true_detected_pdf(ftrue):
    mean = C * Z / H0_TRUE
    num = trapezoid(ftrue[None, :] * norm.pdf(D[:, None] - mean[None, :], scale=SIGMA), Z, axis=1)
    eff = trapezoid(ftrue * ndtr((mean - THRESH) / SIGMA), Z)
    return num / eff

def expected_loglik(fwork, d, h0):
    mean = C * Z / h0
    num = trapezoid(fwork[None, :] * norm.pdf(d[:, None] - mean[None, :], scale=SIGMA), Z, axis=1)
    eff = trapezoid(fwork * ndtr((mean - THRESH) / SIGMA), Z)
    return np.log(np.maximum(num, 1e-300)) - math.log(eff)

def target(ftrue, fwork):
    ftrue = ftrue / trapezoid(ftrue, Z); fwork = fwork / trapezoid(fwork, Z)
    ptrue = true_detected_pdf(ftrue)
    ptrue /= trapezoid(ptrue, D)
    def obj(h0):
        ll = expected_loglik(fwork, D, h0)
        return -trapezoid(ptrue * ll, D)
    opt = minimize_scalar(obj, bounds=(60.0, 80.0), method="bounded", options={"xatol": 1e-5})
    return float(opt.x), float(obj(opt.x))

def main():
    res = []
    for name in ["S0", "S1", "S2", "S3", "S4", "S5"]:
        ftrue, fwork, th, fit_res = working_parts(name)
        h0, obj = target(ftrue, fwork)
        l1 = float(trapezoid(np.abs(fwork / trapezoid(fwork, Z) - ftrue / trapezoid(ftrue, Z)), Z))
        res.append({"scenario": name, "independent_target": h0, "independent_obj": obj,
                    "working_theta": th.tolist(), "pseudo_score_residual": fit_res,
                    "l1_density_distortion": l1})
        print(name, h0, "L1", l1, "resid", fit_res, flush=True)
    with open(os.path.join(OUT, "paper3_independent_pseudo.json"), "w") as fh:
        json.dump({"experiment": "Independent high-resolution Paper 3 pseudo-target check",
                   "n_z": len(Z), "n_d": len(D), "results": res}, fh, indent=2)
    rows = []
    for r in res:
        rows.append({k: r[k] for k in ["scenario", "independent_target", "l1_density_distortion", "pseudo_score_residual"]})
    with open(os.path.join(OUT, "paper3_independent_pseudo.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

if __name__ == "__main__":
    main()
