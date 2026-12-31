"""Gate 7, check 3: repeated-sampling coverage of four posterior constructions, K=3 cell model, fixed dimension.
Population: strata sizes N_k known; true p_i either constant within cell (CORRECT) or varying within cell (MISSPEC; cell means unchanged).
Each rep: draw S (SRSWOR, n=f N), R ~ Bernoulli(p_i) independent of S. Observed: validation (n_k, r_k) and catalogue counts M_k = sum of R in stratum k (includes the units in S: same-frame).
Methods (Beta(1,1) priors on cell probabilities theta_k):
  cut        : theta_k ~ Beta(1+r_k, 1+n_k-r_k)                        (validation only; catalogue counts do not feed back)
  naive_joint: theta_k ~ Beta(1+r_k+M_k, 1+(n_k-r_k)+(N_k-M_k))        (multiplies both likelihoods as if independent; double counts S)
  coherent   : theta_k ~ Beta(1+M_k, 1+N_k-M_k)                        (full-data posterior of all N retention indicators)
  plugin     : theta_k fixed at r_k/n_k (no parameter uncertainty)
Targets: pbar_N = mean(p_i) (primary; fixed given p-vector) and Rbar_N = M/N (secondary; realised).
 pbar draws = sum_k w_k theta_k ; Rbar draws = (sum r_k + sum_k Binomial(N_k-n_k, theta_k))/N  (module 1 predictive for the unsampled units)
 For coherent, Rbar_N is observed exactly (M/N): reported as degenerate.
Coverage: 95% equal-tailed intervals; conditional on the fixed p-vector ('fixed' mode) or with the p-vector re-drawn each rep ('superpop' mode, coverage of that rep's pbar_N).
"""
import numpy as np, json, sys
Nk = np.array([800, 500, 200]); N = Nk.sum(); K = 3; w = Nk/N
theta_k = np.array([0.30, 0.60, 0.85])
def make_p(rng, spec):
    p = np.repeat(theta_k, Nk).astype(float)
    if spec == "misspec":
        # strong within-cell heterogeneity, unchanged cell means: half the units at theta_k - d_k, half at theta_k + d_k
        # (d_k = min(theta_k, 1-theta_k) - 0.02, so p stays in [0.02, 0.98]); which units are high/low is re-drawn only in 'superpop' mode
        d = np.minimum(theta_k, 1-theta_k) - 0.02; idx = np.cumsum(Nk)[:-1]
        parts = []
        for k, nk_ in enumerate(Nk):
            sgn = np.array([1.0]*(nk_//2) + [-1.0]*(nk_ - nk_//2)); rng.shuffle(sgn); parts.append(d[k]*sgn)
        p = p + np.concatenate(parts)
    return p
cells = np.repeat(np.arange(K), Nk)
def one_study(spec, f, mode, reps, D, seed):
    rng = np.random.default_rng(seed); n = int(round(f*N))
    p_fixed = make_p(np.random.default_rng(31415), spec)
    res = {m: {t: [0, 0.0] for t in ("pbar", "Rbar")} for m in ("cut", "naive_joint", "coherent", "plugin")}
    for _ in range(reps):
        p = p_fixed if mode == "fixed" else make_p(rng, spec)
        pbar = p.mean()
        S = rng.permutation(N)[:n]; R = rng.random(N) < p; Rbar = R.mean()
        nk = np.bincount(cells[S], minlength=K); rk = np.bincount(cells[S], weights=R[S], minlength=K)
        Mk = np.bincount(cells, weights=R, minlength=K)
        if (nk == 0).any(): continue
        shapes = {"cut": (1+rk, 1+nk-rk), "naive_joint": (1+rk+Mk, 1+(nk-rk)+(Nk-Mk)), "coherent": (1+Mk, 1+Nk-Mk)}
        for m, (a, b) in shapes.items():
            th = rng.beta(a, b, size=(D, K))
            tp = th @ w; lo, hi = np.quantile(tp, [0.025, 0.975])
            res[m]["pbar"][0] += (lo <= pbar <= hi); res[m]["pbar"][1] += hi-lo
            if m == "coherent":   # R_bar_N = M/N is observed: interval is the point M/N
                res[m]["Rbar"][0] += 1; res[m]["Rbar"][1] += 0.0
            else:
                tr = (rk.sum() + rng.binomial(Nk-nk, th).sum(1))/N
                lo, hi = np.quantile(tr, [0.025, 0.975])
                res[m]["Rbar"][0] += (lo <= Rbar <= hi); res[m]["Rbar"][1] += hi-lo
        # plug-in: theta fixed at r_k/n_k
        tph = (rk/nk); tp = float(tph @ w)
        res["plugin"]["pbar"][0] += (tp == pbar)       # zero-width interval: covers only by coincidence
        tr = (rk.sum() + rng.binomial(Nk-nk, np.clip(tph, 0, 1), size=(D, K)).sum(1))/N
        lo, hi = np.quantile(tr, [0.025, 0.975])
        res["plugin"]["Rbar"][0] += (lo <= Rbar <= hi); res["plugin"]["Rbar"][1] += hi-lo
    out = {}
    for m in res:
        out[m] = {t: dict(cov=res[m][t][0]/reps, width=res[m][t][1]/reps) for t in res[m]}
    return out
def predicted_pbar_cov(spec, f):
    """Gaussian approximation used ONLY to compare with simulation (not a theorem): ratio of nominal posterior var to design var
    for the cut/pbar case, with n_k ~ f N_k, N(0,1) errors."""
    from math import erf, sqrt
    p = make_p(np.random.default_rng(31415), spec); Vpost = Vact = 0.0
    for k in range(K):
        pk = p[cells == k]; nk = f*Nk[k]; pb = pk.mean(); mk = (pk*(1-pk)).mean(); S2 = pk.var(ddof=1)
        Vpost += w[k]**2*pb*(1-pb)/nk; Vact += w[k]**2*(mk/nk + (1-f)*S2/nk)
    ratio = Vpost/Vact; z = 1.96*sqrt(ratio)
    return dict(Vpost_over_Vact=ratio, normal_cov=erf(z/sqrt(2)))
if __name__ == "__main__":
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
    allres = []
    for spec in ("correct", "misspec"):
        for f in (0.2, 0.5):
            for mode in (("fixed", "superpop") if spec == "misspec" else ("fixed",)):
                r = one_study(spec, f, mode, reps, 1000, seed=int(1e4*f)+len(spec)*7+len(mode))
                row = dict(spec=spec, f=f, mode=mode, reps=reps, results=r, gaussian_approx=predicted_pbar_cov(spec, f))
                allres.append(row)
                print(spec, f, mode, {m: (round(r[m]["pbar"]["cov"], 3), round(r[m]["Rbar"]["cov"], 3)) for m in r}, "pred", round(row["gaussian_approx"]["normal_cov"], 3))
    json.dump(allres, open("posterior_coverage_results.json", "w"), indent=1)
