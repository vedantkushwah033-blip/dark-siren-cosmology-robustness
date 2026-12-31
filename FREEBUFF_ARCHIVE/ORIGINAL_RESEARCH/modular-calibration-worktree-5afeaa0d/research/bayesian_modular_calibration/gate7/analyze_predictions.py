"""Gate 7, check 4: compare the simulated coverages (posterior_coverage_results.json) with a DERIVED Gaussian-approximation prediction.
Prediction recipe (an approximation derived in docs/16 s6; NOT a theorem): per cell k, the point summary of each method is a linear combination
 c_A * A_k + c_B * B_k of A_k = validation retained fraction and B_k = realised cell retained fraction, with exact second moments
 Var A = m/n+(1-f)S2/n, Var B = m/N_k, Cov = m/N_k.  Error variance Verr is computed from these; posterior variance Vpost from the Beta/binomial formulas;
 coverage ~ 2*Phi(1.96*sqrt(Vpost/Verr)) - 1.  Cells are combined with weights w_k^2 (pbar) or w_k^2 (Rbar, cell-level error).
The prediction code does not see the simulation output until the comparison line."""
import numpy as np, json
from math import erf, sqrt
import posterior_coverage as P
def Phi2(z): return erf(z/sqrt(2))   # = 2Phi(z)-1
def predict(spec, f):
    p = P.make_p(np.random.default_rng(31415), spec); out = {}
    cells = P.cells
    methods = {"cut": (1, 0, "n"), "naive_joint": None, "coherent": (0, 1, "N"), "plugin": (1, 0, None)}
    acc = {(m, t): [0.0, 0.0] for m in methods for t in ("pbar", "Rbar")}
    for k in range(P.K):
        pk = p[cells == k]; Nk = P.Nk[k]; n = f*Nk; N_ = Nk
        pb = pk.mean(); m = (pk*(1-pk)).mean(); S2 = pk.var(ddof=1); tt = m + pk.var()   # theta(1-theta) = m + sigma^2
        VA = m/n + (1-f)*S2/n; VB = m/N_; C = m/N_
        def verr(cA, cB, target):  # error = target - (cA A + cB B); target B (Rbar-type) or constant pb
            if target == "pb":      # error = pb - (cA A + cB B); unbiased when cA+cB = 1
                return cA**2*VA + cB**2*VB + 2*cA*cB*C
            return None
        for m_name in methods:
            if m_name == "naive_joint": cA, cB, neff = n/(n+N_), N_/(n+N_), n+N_
            else: cA, cB, neff = {"cut": (1, 0, n), "coherent": (0, 1, N_), "plugin": (1, 0, np.inf)}[m_name]
            # pbar target: posterior var of theta_k ~ tt/neff (plugin: no uncertainty -> excluded here)
            if m_name != "plugin":
                acc[(m_name, "pbar")][0] += P.w[k]**2*tt/neff; acc[(m_name, "pbar")][1] += P.w[k]**2*verr(cA, cB, "pb")
            # Rbar target (cell level): error = B - [f A + (1-f)(cA A + cB B)]
            if m_name != "coherent":
                a = f + (1-f)*cA; b = (1-f)*cB
                ve = (1-b)**2*VB + a**2*VA - 2*(1-b)*a*C
                vp = ((1-f)*Nk*tt + ((1-f)*Nk)**2*(tt/neff if np.isfinite(neff) else 0.0))/Nk**2
                acc[(m_name, "Rbar")][0] += P.w[k]**2*vp; acc[(m_name, "Rbar")][1] += P.w[k]**2*ve
    for (m_name, t), (vp, ve) in acc.items():
        if ve > 0 and vp > 0: out[(m_name, t)] = Phi2(1.96*sqrt(vp/ve))
    return out
if __name__ == "__main__":
    sim = json.load(open("posterior_coverage_results.json")); rows = []
    for row in sim:
        if row["mode"] != "fixed": continue
        pr = predict(row["spec"], row["f"])
        for (m, t), v in pr.items():
            s = row["results"][m][t]["cov"]; se = sqrt(max(s*(1-s), 1e-4)/row["reps"])
            rows.append(dict(spec=row["spec"], f=row["f"], method=m, target=t, predicted=v, simulated=s, mc_se=se, z=(s-v)/se))
    for r in rows: print(f'{r["spec"]:8s} f={r["f"]} {r["method"]:12s} {r["target"]:5s} pred={r["predicted"]:.3f} sim={r["simulated"]:.3f} z={r["z"]:+.2f}')
    json.dump(rows, open("prediction_vs_simulation.json", "w"), indent=1)
