"""Paper 2 follow-up: four-cell logistic posterior computation checks.

Cells = truth degree (1 or 2) x working degree (1 or 2). For each cell:
Laplace, Laplace-centred Gauss-Hermite, independent dense grid, random-walk
MCMC, tempered SMC, and bridge/importance normalising-constant estimates.
"""
from __future__ import annotations
import json, math, os, time
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logsumexp

OUT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
SIG_PRIOR = 2.5
SEED = 2026122933

def fit_map(X, R, d):
    def neglog(th):
        eta = X[:, :d] @ th
        ll = np.sum(R * eta - np.logaddexp(0.0, eta))
        lp = -0.5 * np.sum(th * th) / SIG_PRIOR**2
        return -(ll + lp)
    th0 = np.zeros(d)
    res = minimize(neglog, th0, method="BFGS")
    return res.x, res.fun

def hessian(X, R, th):
    p = expit(X @ th)
    w = p * (1.0 - p)
    return (X.T * w) @ X / SIG_PRIOR**0 + np.eye(X.shape[1]) / SIG_PRIOR**2

def log_unnorm(X, R, th):
    eta = X @ th
    return np.sum(R * eta - np.logaddexp(0.0, eta)) - 0.5 * np.sum(th * th) / SIG_PRIOR**2

def log_post_normalised_grid(X, R, grid_axes):
    # grid_axes list of 1D arrays; return weights and means/cov
    mesh = np.meshgrid(*grid_axes, indexing="ij")
    pts = np.stack([m.ravel() for m in mesh], axis=1)
    lp = np.array([log_unnorm(X, R, p) for p in pts])
    w = np.exp(lp - lp.max()); w /= w.sum()
    mean = w @ pts
    cov = (pts - mean).T @ (pts * w[:, None]) - np.outer(mean, mean) + np.outer(mean, mean)  # explicit
    cov = (pts - mean).T @ ((pts - mean) * w[:, None])
    # log Z: grid cell volume
    vol = 1.0
    for ax in grid_axes:
        vol *= (ax[1] - ax[0])
    return {"mean": mean.tolist(), "cov": cov.tolist(), "logZ": float(logsumexp(lp) + math.log(vol)),
            "n_grid": int(len(pts)), "ESS": float(1.0 / np.sum(w * w))}

def gh_posterior(X, R, th_map, H, nq=20):
    d = len(th_map)
    x, wh = np.polynomial.hermite.hermgauss(nq)
    w1 = wh / math.sqrt(math.pi)
    # tensor nodes
    if d == 1:
        Z = x[:, None]
        W = w1
    else:
        Z1, Z2 = np.meshgrid(x, x, indexing="ij")
        Z = np.stack([Z1.ravel(), Z2.ravel()], axis=1)
        W = np.kron(w1, w1)
    cov = np.linalg.inv(H)
    L = np.linalg.cholesky(cov)
    pts = th_map[None, :] + math.sqrt(2.0) * (Z @ L.T)
    logq = (-0.5 * d * math.log(2 * math.pi) - 0.5 * math.log(np.linalg.det(cov))
            - 0.5 * np.sum(Z * Z, axis=1))  # log density of N(map,cov) at sqrt2*L z
    # Wait Z ~ N(0,1) in GH; q(theta) at theta=map+sqrt2 L z is N(0,I) in z times Jacobian;
    # density in z is (2pi)^(-d/2) exp(-||z||^2)?? theta=map+sqrt2 L z, q(theta)= (2pi)^(-d/2)|cov|^-1/2 exp(-||z||^2)
    logq = -0.5 * d * math.log(2 * math.pi) - 0.5 * np.log(np.linalg.det(cov)) - np.sum(Z * Z, axis=1)
    lp = np.array([log_unnorm(X, R, p) for p in pts])
    # E_q[f] = sum weights_GH f(theta), where weights are standard normal weights in z:
    # w_i = W_i; yes W integrates N(0,I) in z. Then Z = E_q[unnorm/q].
    logterms = np.log(W) + lp - logq
    logZ = float(logsumexp(logterms))
    logw = logterms - logZ
    w = np.exp(logw)
    mean = w @ pts
    covp = (pts - mean).T @ ((pts - mean) * w[:, None])
    return {"mean": mean.tolist(), "cov": covp.tolist(), "logZ": logZ,
            "n_nodes": int(len(pts)), "ESS": float(1.0 / np.sum(w * w))}

def rwmh(X, R, th_map, H, nsamples=30000, burn=5000, seed=0):
    d = len(th_map)
    rng = np.random.default_rng(seed)
    cov = np.linalg.inv(H)
    L = np.linalg.cholesky(cov)
    scale = 2.38 / math.sqrt(d)
    th = th_map + L @ rng.normal(size=d)
    lp = log_unnorm(X, R, th)
    out = np.empty((nsamples, d))
    acc = 0
    for t in range(nsamples + burn):
        prop = th + scale * (L @ rng.normal(size=d))
        lpp = log_unnorm(X, R, prop)
        if math.log(rng.random()) < lpp - lp:
            th, lp = prop, lpp
            if t >= burn:
                acc += 1
        if t >= burn:
            out[t - burn] = th
    mean = out.mean(axis=0)
    covp = np.cov(out, rowvar=False, ddof=1)
    return {"mean": mean.tolist(), "cov": np.atleast_2d(covp).tolist(),
            "acceptance": acc / nsamples, "n_samples": nsamples}

def smc(X, R, d, npart=1500, seed=101, n_moves=8):
    rng = np.random.default_rng(seed)
    th = rng.normal(0.0, SIG_PRIOR, size=(npart, d))
    ll = np.array([np.sum(R * (X @ t) - np.logaddexp(0.0, X @ t)) for t in th])
    beta = 0.0
    for step in range(60):
        if beta >= 1.0:
            break
        # choose next beta so ESS >= 0.5 npart
        lo, hi = 0.0, 1.0 - beta
        best = 1.0 - beta
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            lw = (beta + mid - beta) * ll
            lw -= lw.max()
            w = np.exp(lw); w /= w.sum()
            ess = 1.0 / np.sum(w * w)
            if ess >= 0.5 * npart:
                best = mid; lo = mid
            else:
                hi = mid
        beta += best
        lw = best * ll
        lw -= lw.max()
        w = np.exp(lw); w /= w.sum()
        # systematic resample
        idx = rng.choice(npart, size=npart, p=w)
        th = th[idx]
        ll = ll[idx]
        # MH moves targeting tempered posterior
        scale = 0.20 / math.sqrt(d)
        for _ in range(n_moves):
            prop = th + scale * rng.normal(size=(npart, d))
            lpp = np.array([np.sum(R * (X @ t) - np.logaddexp(0.0, X @ t)) for t in prop])
            cur = beta * ll - 0.5 * np.sum(th * th, axis=1) / SIG_PRIOR**2
            new = beta * lpp - 0.5 * np.sum(prop * prop, axis=1) / SIG_PRIOR**2
            acc = np.log(rng.random(npart)) < (new - cur)
            th[acc] = prop[acc]; ll[acc] = lpp[acc]
    # After the final resample-and-move step the particles are unweighted.
    mean = th.mean(axis=0)
    cov = np.cov(th, rowvar=False, ddof=1)
    return {"mean": mean.tolist(), "cov": np.atleast_2d(cov).tolist(), "beta": beta,
            "npart": npart, "ESS_final": float(npart), "n_temper_steps": step}

def bridge_logZ(X, R, th_map, H, post_samples, seed=303, nq=20000):
    d = len(th_map)
    rng = np.random.default_rng(seed)
    cov = np.linalg.inv(H)
    L = np.linalg.cholesky(cov)
    # q samples and log q
    zq = rng.normal(size=(nq, d))
    q_s = th_map + zq @ L.T
    logq_q = (-0.5 * d * math.log(2 * math.pi) - 0.5 * np.log(np.linalg.det(cov))
              - 0.5 * np.sum(zq * zq, axis=1))
    unnorm_q = np.array([log_unnorm(X, R, t) for t in q_s])
    # posterior samples logq
    cov_inv = np.linalg.inv(cov)
    logq_p = np.array([(-0.5 * d * math.log(2 * math.pi) - 0.5 * math.log(np.linalg.det(cov))
                       - 0.5 * (t - th_map) @ cov_inv @ (t - th_map))
                      for t in post_samples])
    unnorm_p = np.array([log_unnorm(X, R, t) for t in post_samples])
    # s1=s2=0.5; bridge denominator terms:
    # Z = E_post[ unnorm / (0.5*unnorm + 0.5*q) ] / E_q[ q / (0.5*unnorm + 0.5*q) ]
    def log_denom(lun, lq):
        a = lun + math.log(0.5)
        b = lq + math.log(0.5)
        return np.logaddexp(a, b)
    # log of unnorm/(0.5(unnorm+q)) = lun - logdenom ; q/(...) = lq - logdenom
    num = logsumexp(unnorm_p - log_denom(unnorm_p, logq_p)) - math.log(len(post_samples))
    den = logsumexp(logq_q - log_denom(unnorm_q, logq_q)) - math.log(len(q_s))
    logZ = num - den
    # importance-sampling logZ for comparison
    is_logterms = unnorm_q - logq_q
    logZ_is = float(logsumexp(is_logterms) - math.log(len(q_s)))
    w = np.exp(is_logterms - logsumexp(is_logterms))
    ess_is = float(1.0 / np.sum(w * w))
    return {"logZ_bridge": float(logZ), "logZ_importance": logZ_is,
            "ESS_importance": ess_is, "n_post": int(len(post_samples)), "n_q": int(nq)}

def main():
    start = time.time()
    rng = np.random.default_rng(SEED)
    n = 300
    x = rng.normal(size=n)
    X2 = np.column_stack([np.ones(n), x, x * x])
    cell_data = []
    # same x for all cells; independent labels per truth degree
    R1 = rng.binomial(1, expit(X2[:, :2] @ np.array([-0.4, 0.9])))
    R2 = rng.binomial(1, expit(X2 @ np.array([-0.4, 0.9, 0.6])))
    cells = [("truth1_work1", 1, 1, R1), ("truth1_work2", 1, 2, R1),
             ("truth2_work1", 2, 1, R2), ("truth2_work2", 2, 2, R2)]
    results = []
    for name, td, wd, R in cells:
        X = X2[:, :wd]
        th_map, nll = fit_map(X, R, wd)
        H = hessian(X, R, th_map)
        lap_mean = th_map.tolist()
        lap_cov = np.linalg.inv(H).tolist()
        gh = gh_posterior(X, R, th_map, H, nq=20 if wd == 2 else 40)
        mcmc = rwmh(X, R, th_map, H, nsamples=25000, burn=5000, seed=SEED + 10 + wd + td)
        smc_res = smc(X, R, wd, npart=2000, seed=SEED + 20 + wd + td, n_moves=10)
        post_samples = None
        # rerun short MCMC for bridge samples
        rng2 = np.random.default_rng(SEED + 30 + wd + td)
        mcmc2 = rwmh(X, R, th_map, H, nsamples=8000, burn=2000, seed=SEED + 30 + wd + td)
        # get samples by repeating chain function? modify rwmh to return samples? use grid for bridge easier
        # generate MCMC samples separately for bridge
        cov = np.linalg.inv(H); L = np.linalg.cholesky(cov); scale = 2.38 / math.sqrt(wd)
        th = th_map + L @ rng2.normal(size=wd); lp = log_unnorm(X, R, th)
        samples = []
        for t in range(35000):
            prop = th + scale * (L @ rng2.normal(size=wd))
            lpp = log_unnorm(X, R, prop)
            if math.log(rng2.random()) < lpp - lp:
                th, lp = prop, lpp
            if t >= 5000:
                samples.append(th.copy())
        samples = np.asarray(samples)
        bridge = bridge_logZ(X, R, th_map, H, samples, seed=SEED + 40 + wd + td, nq=30000)
        # grid
        axes = []
        for j in range(wd):
            sd = math.sqrt(max(np.linalg.inv(H)[j, j], 1e-8))
            axes.append(np.linspace(th_map[j] - 6 * sd, th_map[j] + 6 * sd, 161 if wd == 1 else 101))
        grid = log_post_normalised_grid(X, R, axes)
        results.append({
            "cell": name, "truth_degree": td, "working_degree": wd,
            "n_validation": n, "map": th_map.tolist(), "hessian_eigs": np.linalg.eigvalsh(H).tolist(),
            "laplace_mean": lap_mean, "laplace_cov": lap_cov,
            "gh": gh, "mcmc": mcmc, "smc": smc_res, "bridge": bridge, "grid": grid,
            "max_abs_mean_diff_gh_vs_grid": float(np.max(np.abs(np.array(gh["mean"]) - np.array(grid["mean"])))),
            "max_abs_mean_diff_mcmc_vs_grid": float(np.max(np.abs(np.array(mcmc["mean"]) - np.array(grid["mean"])))),
            "max_abs_mean_diff_smc_vs_grid": float(np.max(np.abs(np.array(smc_res["mean"]) - np.array(grid["mean"])))),
            "logZ_diff_gh_vs_grid": float(gh["logZ"] - grid["logZ"]),
            "logZ_diff_bridge_vs_grid": float(bridge["logZ_bridge"] - grid["logZ"]),
        })
        print(name, "means", th_map, "maxdiff", results[-1]["max_abs_mean_diff_gh_vs_grid"],
              "logZdiff", results[-1]["logZ_diff_gh_vs_grid"], flush=True)
    # validation sample size behaviour (truth1 work1) using independent datasets
    valsize = []
    for nv in [20, 50, 100, 200, 500, 1000]:
        rngv = np.random.default_rng(SEED + 1000 + nv)
        xv = rngv.normal(size=nv)
        Xv = np.column_stack([np.ones(nv), xv])
        Rv = rngv.binomial(1, expit(Xv @ np.array([-0.4, 0.9])))
        thv, _ = fit_map(Xv, Rv, 2)
        Hv = hessian(Xv, Rv, thv)
        covv = np.linalg.inv(Hv)
        valsize.append({"n_validation": nv, "posterior_sd_theta0": float(math.sqrt(covv[0, 0])),
                        "posterior_sd_theta1": float(math.sqrt(covv[1, 1])),
                        "posterior_corr": float(covv[0, 1] / math.sqrt(covv[0, 0] * covv[1, 1])),
                        "map": thv.tolist()})
    out = {"experiment": "Paper2 four-cell logistic posterior quadrature/MCMC/SMC/bridge",
           "seed": SEED, "n_validation": n, "cells": results,
           "validation_sample_size_scan": valsize,
           "total_elapsed_s": time.time() - start}
    with open(os.path.join(OUT, "paper2_logistic_quadrature.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("DONE", time.time() - start, flush=True)

if __name__ == "__main__":
    main()
