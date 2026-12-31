"""Gate 8, supplementary exact checks: (i) boundary/limiting configurations of the exact data-space coverage, (ii) identifiability with theta known.
Loads ONLY the imports and function definitions of g8_derivations_verification.py (ast-filtered), so nothing is re-run and the main results file is untouched."""
import ast, json, math
import numpy as np
from scipy.special import gammaln
src = open("gate8/g8_derivations_verification.py").read(); tree = ast.parse(src)
keep = [n for n in tree.body if isinstance(n, (ast.Import, ast.ImportFrom, ast.FunctionDef))]
ns = {}; exec(compile(ast.Module(body=keep, type_ignores=[]), "g8lib", "exec"), ns)
V6 = ns["V6"]
out = {"boundary_exact_coverage": [], "theta_known": {}}
for (N, n, th) in [(300, 270, 0.5), (300, 60, 0.9), (300, 60, 0.1), (100, 90, 0.5), (500, 25, 0.5)]:
    r = V6(N, n, th); out["boundary_exact_coverage"].append({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if not isinstance(v, dict)} |
        {m: {kk: round(vv, 4) for kk, vv in r[m].items()} for m in ("cut", "joint", "naive", "plugin")})
# identifiability with theta KNOWN, K=1, N unknown, Poisson(lam) prior: M-only versus (M, a)
def lpois(N, lam): return -lam+N*math.log(lam)-gammaln(N+1)
def known_theta(th, n=30, M=40, lam=80.0, Nmax=1000):
    Ns = np.arange(max(n, M), Nmax+1)
    lM = lpois(Ns, lam)+gammaln(Ns+1)-gammaln(M+1)-gammaln(Ns-M+1)+M*math.log(th)+(Ns-M)*math.log(1-th)
    w = np.exp(lM-lM.max()); w /= w.sum(); u = Ns-M; m0 = (w*u).sum(); v0 = (w*u*u).sum()-m0**2
    EV = 0.0; Pm = 0.0; means = []; ps = []
    for a in range(0, min(n, M)+1):
        la = gammaln(M+1)-gammaln(a+1)-gammaln(M-a+1)+gammaln(Ns-M+1)-gammaln(n-a+1)-gammaln(Ns-M-n+a+1)-(gammaln(Ns+1)-gammaln(n+1)-gammaln(Ns-n+1))
        ok = (Ns-M-n+a >= 0); lw = np.where(ok, lM+la, -np.inf)
        if not np.isfinite(lw).any(): continue
        mx = lw.max(); wa = np.exp(lw-mx); sa = wa.sum(); pa = math.exp(mx)*sa; wa /= sa
        m = (wa*u).sum(); v = (wa*u*u).sum()-m*m; EV += pa*v; Pm += pa; means.append((pa, m))
    EV /= Pm; mm = sum(p*m for p, m in means)/Pm; VE = sum(p*(m-mm)**2 for p, m in means)/Pm
    return dict(theta=th, var_u_given_M=v0, E_var_u_given_M_a=EV, var_of_postmean=VE, identity_gap=v0-(EV+VE), relative_reduction=1-EV/v0)
for th in (0.3, 0.5, 0.7): out["theta_known"][str(th)] = known_theta(th)
json.dump(out, open("gate8/g8_boundary_and_identifiability_results.json", "w"), indent=1, default=str)
for r in out["boundary_exact_coverage"]: print(r)
for k, v in out["theta_known"].items(): print(k, {a: round(b, 4) for a, b in v.items()})
