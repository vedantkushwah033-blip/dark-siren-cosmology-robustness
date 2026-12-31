"""Gate 7, check 3b: a GENUINE superpopulation arm (the 'superpop' label in posterior_coverage.py only re-shuffles which units are high/low and leaves
pbar_N unchanged, so it carries no information; see docs/16 s7).  Here p_i = theta_k +/- d_k with INDEPENDENT fair signs, so pbar_N varies from population to population.
Coverage of the cut and coherent posteriors for (i) the realised finite-population value pbar_N of THAT population, (ii) the superpopulation mean mu = sum_k w_k theta_k.
"""
import numpy as np, json, sys
import posterior_coverage as P
def run(f, reps=3000, D=1000, seed=5):
    rng = np.random.default_rng(seed); n = int(round(f*P.N)); K = P.K; w = P.w; Nk = P.Nk
    d = np.minimum(P.theta_k, 1-P.theta_k) - 0.02; mu = float(w @ P.theta_k)
    hit = {(m, t): 0 for m in ("cut", "coherent") for t in ("pbar_N", "mu")}; wid = {m: 0.0 for m in ("cut", "coherent")}
    for _ in range(reps):
        p = np.repeat(P.theta_k, Nk) + np.repeat(d, Nk)*rng.choice([-1.0, 1.0], size=P.N)
        pbar = p.mean(); S = rng.permutation(P.N)[:n]; R = rng.random(P.N) < p
        nk = np.bincount(P.cells[S], minlength=K); rk = np.bincount(P.cells[S], weights=R[S], minlength=K)
        Mk = np.bincount(P.cells, weights=R, minlength=K)
        if (nk == 0).any(): continue
        for m, (a, b) in {"cut": (1+rk, 1+nk-rk), "coherent": (1+Mk, 1+Nk-Mk)}.items():
            tp = rng.beta(a, b, size=(D, K)) @ w; lo, hi = np.quantile(tp, [0.025, 0.975]); wid[m] += hi-lo
            hit[(m, "pbar_N")] += lo <= pbar <= hi; hit[(m, "mu")] += lo <= mu <= hi
    return {f"{m}|{t}": v/reps for (m, t), v in hit.items()} | {f"width|{m}": v/reps for m, v in wid.items()} | {"f": f, "reps": reps}
if __name__ == "__main__":
    res = [run(f) for f in (0.2, 0.5)]
    for r in res: print(r)
    json.dump(res, open("superpop_arm_results.json", "w"), indent=1)
