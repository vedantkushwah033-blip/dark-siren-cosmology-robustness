"""Gate 8, exact (no Monte Carlo) misspecification checks: retention probabilities heterogeneous within the (single) stratum, working model = constant theta.
Key fact used (PROVED in docs/18): conditional on the retained set C, S is an independent SRS, so a | (N, M) ~ Hypergeometric(N, M, n) whatever the retention probabilities are;
only the law of M changes (Poisson-binomial).
 (1) exact unconditional bias of the Chapman estimator under heterogeneity: -(n+1) e_{n+1}(1-p) / C(N,n)   (brute-force enumeration check for tiny N, Fractions)
 (2) exact coverage of cut/joint/naive/plug-in posteriors under heterogeneity (data-space summation with the Poisson-binomial law of M)
 (3) first-order decomposition check for the EXPECTED target N(1-theta)-type quantity in the homogeneous case: Var(u_hat - E u) = Var(N_C - N) + Var(M)"""
import ast, itertools, json, math
from fractions import Fraction as F
from math import comb
import numpy as np
from scipy.special import gammaln
src = open("gate8/g8_derivations_verification.py").read(); tree = ast.parse(src)
keep = [n for n in tree.body if isinstance(n, (ast.Import, ast.ImportFrom, ast.FunctionDef))]
ns = {}; exec(compile(ast.Module(body=keep, type_ignores=[]), "g8lib", "exec"), ns)
post_pmf, interval, plugin_pmf, chapman = ns["post_pmf"], ns["interval"], ns["plugin_pmf"], ns["chapman"]
out = {}
# (1) exact bias under heterogeneity
def esym(vals, k):
    e = [F(1)]+[F(0)]*k
    for v in vals:
        for j in range(k, 0, -1): e[j] += e[j-1]*v
    return e[k]
rows = []
for p, n in [([F(1, 5), F(1, 2), F(4, 5), F(9, 10), F(3, 10), F(7, 10)], 3), ([F(1, 10), F(1, 10), F(9, 10), F(1, 2), F(1, 2), F(1, 5), F(3, 5)], 2)]:
    N = len(p); subs = list(itertools.combinations(range(N), n)); E = F(0)
    for S in subs:
        for R in itertools.product((0, 1), repeat=N):
            pr = F(1, len(subs))
            for i, r in enumerate(R): pr *= p[i] if r else 1-p[i]
            E += pr*chapman(n, sum(R), sum(R[i] for i in S))
    formula = N - F((n+1)*1, comb(N, n))*esym([1-x for x in p], n+1)
    rows.append(dict(N=N, n=n, enumerated=str(E), formula=str(formula), equal=(E == formula)))
out["heterogeneous_bias_formula"] = rows
# (2) exact coverage under heterogeneity
def pbin(p):
    pm = np.zeros(len(p)+1); pm[0] = 1.0
    for x in p: pm[1:] = pm[1:]*(1-x)+pm[:-1]*x; pm[0] *= (1-x)
    return pm
def cover(p, n):
    N = len(p); pM = pbin(p); stats = {m: [0.0, 0.0, 0.0] for m in ("cut", "joint", "naive", "plugin")}; mass = 0.0; err = []; 
    for M in range(N+1):
        if pM[M] < 1e-15: continue
        for a in range(0, min(n, M)+1):
            if n-a > N-M: continue
            pa = math.exp(gammaln(M+1)-gammaln(a+1)-gammaln(M-a+1)+gammaln(N-M+1)-gammaln(n-a+1)-gammaln(N-M-n+a+1)-(gammaln(N+1)-gammaln(n+1)-gammaln(N-n+1)))
            pr = pM[M]*pa
            if pr < 1e-16: continue
            mass += pr; ut = N-M
            for m in stats:
                u, q = plugin_pmf(n, a, M) if m == "plugin" else post_pmf(m, n, a, M)
                if u is None or (a < 3 and m != "plugin"): continue
                lo, hi = interval(u, q); stats[m][0] += pr*(lo <= ut <= hi); stats[m][1] += pr*(hi-lo); stats[m][2] += pr
    return {m: dict(coverage=s[0]/s[2], mean_width=s[1]/s[2], mass_used=s[2]) for m, s in stats.items()}
N, n = 300, 60
cfgs = {"homogeneous theta=0.5": np.full(N, 0.5), "two-point 0.2/0.8 (mean 0.5)": np.r_[np.full(N//2, 0.2), np.full(N//2, 0.8)],
        "two-point 0.05/0.95 (mean 0.5)": np.r_[np.full(N//2, 0.05), np.full(N//2, 0.95)], "uniform-spread 0.1..0.9 (mean 0.5)": np.linspace(0.1, 0.9, N)}
out["heterogeneity_exact_coverage_N300_n60"] = {k: cover(v, n) for k, v in cfgs.items()}
for k, v in cfgs.items(): out["heterogeneity_exact_coverage_N300_n60"][k]["mean_p"] = float(v.mean()); out["heterogeneity_exact_coverage_N300_n60"][k]["var_p_pop"] = float(v.var())
# (3) decomposition for the expected target, homogeneous
def decomp(N, n, th):
    pM = pbin(np.full(N, th)); e2 = e1 = vm = 0.0; mass = 0.0; mean_err = 0.0
    from math import exp
    for M in range(N+1):
        if pM[M] < 1e-15: continue
        for a in range(0, min(n, M)+1):
            if n-a > N-M: continue
            pa = exp(gammaln(M+1)-gammaln(a+1)-gammaln(M-a+1)+gammaln(N-M+1)-gammaln(n-a+1)-gammaln(N-M-n+a+1)-(gammaln(N+1)-gammaln(n+1)-gammaln(N-n+1)))
            pr = pM[M]*pa
            if pr < 1e-16: continue
            Nh = float((n+1)*(M+1))/(a+1)-1; uh = Nh-M
            e1 += pr*(Nh-N)**2; e2 += pr*(uh-N*(1-th))**2; mass += pr
    return dict(N=N, n=n, theta=th, var_error_vs_realised=e1/mass, var_error_vs_expected=e2/mass, sum_pred=e1/mass+N*th*(1-th), gap=e2/mass-(e1/mass+N*th*(1-th)))
out["expected_target_decomposition"] = [decomp(300, 60, 0.5), decomp(300, 150, 0.5), decomp(600, 120, 0.3)]
json.dump(out, open("gate8/g8_heterogeneity_exact_results.json", "w"), indent=1, default=str)
print(out["heterogeneous_bias_formula"])
for k, v in out["heterogeneity_exact_coverage_N300_n60"].items(): print(k, {m: round(x["coverage"], 4) for m, x in v.items() if isinstance(x, dict)}, round(v["var_p_pop"], 4))
for r in out["expected_target_decomposition"]: print({k: round(v, 3) for k, v in r.items()})
