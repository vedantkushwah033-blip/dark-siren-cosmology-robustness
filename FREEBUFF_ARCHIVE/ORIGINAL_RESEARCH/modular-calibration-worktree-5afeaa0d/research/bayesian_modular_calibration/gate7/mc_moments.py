"""Gate 7, check 2: Monte Carlo check of the closed forms at realistic N (N=2000), many independent seeds.
Fixed heterogeneous probability vector p (the conditioning object). S: SRSWOR; R: independent Bernoulli(p_i).
Per seed, variances are estimated from `reps` replicates; the z-score compares the mean over seeds with the closed form.
"""
import numpy as np, json, sys
def run(N=2000, f=0.3, seeds=20, reps=4000, SEED0=1000):
    n = int(round(f*N)); g = np.random.default_rng(7)
    x = g.normal(size=N); p = 1/(1+np.exp(-(0.2+1.2*x)))     # fixed vector, not re-drawn
    pb = p.mean(); m = (p*(1-p)).mean(); S2 = p.var(ddof=1)
    th = dict(VarA=m/n+(1-n/N)*S2/n, VarB=m/N, CovAB=m/N, VarAminusB=(1-n/N)*(m+S2)/n)
    est = {k: [] for k in th}; mean_dev = []
    for s in range(seeds):
        rng = np.random.default_rng(SEED0+s)
        A = np.empty(reps); B = np.empty(reps)
        for r in range(reps):
            S = rng.permutation(N)[:n]; R = rng.random(N) < p
            A[r] = R[S].mean(); B[r] = R.mean()
        est["VarA"].append(A.var(ddof=1)); est["VarB"].append(B.var(ddof=1))
        est["CovAB"].append(np.cov(A, B)[0, 1]); est["VarAminusB"].append((A-B).var(ddof=1))
        mean_dev.append((A.mean()-pb, B.mean()-pb))
    out = {"N": N, "n": n, "f": f, "seeds": seeds, "reps": reps}
    for k in th:
        e = np.array(est[k]); z = (e.mean()-th[k])/(e.std(ddof=1)/np.sqrt(seeds))
        out[k] = dict(closed=th[k], mc=e.mean(), rel_diff=(e.mean()-th[k])/th[k], z=z)
    out["corr_AB_closed"] = float(np.sqrt(m/N)/np.sqrt(th["VarA"]))
    return out
if __name__ == "__main__":
    res = [run(f=f) for f in (0.2, 0.5, 0.8)]
    for r in res:
        print(f"f={r['f']}: " + "  ".join(f"{k}: rel={r[k]['rel_diff']:+.4f} z={r[k]['z']:+.2f}" for k in ("VarA","VarB","CovAB","VarAminusB")))
    json.dump(res, open("mc_moments_results.json", "w"), indent=1)
