"""Independent re-implementation of E1 quantities: different quadrature (midpoint rule, 6000 nodes), scipy.stats pmfs,
mutual-information formulation I = E_Q log(Z/E_f Z), J = E_P* [log E_f Z - E_f log Z], explicit joint-law bookkeeping. Deterministic."""
import json, numpy as np
from scipy import stats
E1 = json.load(open('research/isba_discovery_q1/E1_regret_surface_results.json'))
def indep(a, b, s, rho, v, cmax, n=24000):
    g = (np.arange(n)+0.5)/n; w = stats.beta.pdf(g, a, b)/n
    c = np.arange(cmax+1)
    logZ = stats.nbinom.logpmf(c[:, None], s, (rho/(rho+g))[None, :])   # scipy: nbinom(n=s,p)
    Z = np.exp(logZ)
    m = Z@w
    I = J = mQ = mP = 0.0
    for r in range(v+1):
        pr = stats.binom.pmf(r, v, g)*w; Pr = pr.sum(); f = pr/Pr
        EZ = Z@f
        Elz = logZ@f
        # I-term: mutual information contribution  sum_c Q(r,c) * E_q[log Z - log EZ]
        q = Z*f[None, :]/EZ[:, None]
        Iterm = np.sum(Pr*EZ*((q*logZ).sum(1)-np.log(EZ)))
        Jterm = np.sum(Pr*m*(np.log(EZ)-Elz))
        I += Iterm; J += Jterm; mQ += np.sum(Pr*EZ); mP += np.sum(Pr*m)
    return I/mQ, J/mP, mQ, mP
rows = [(2,2,2,0.05,10,900),(1,1,1,0.02,5,1400),(5,2,5,0.1,20,450),(2,2,20,0.4,40,300),(1,1,20,0.4,40,300)]
worst = 0
for (a,b,s,rho,v,cm) in rows:
    I2,J2,mq,mp = indep(a,b,s,rho,v,cm)
    ref = [x for x in E1 if (x['a'],x['b'],x['s'],x['rho'],x['v'])==(a,b,s,rho,v)][0]
    e = max(abs(I2-ref['I']), abs(J2-ref['J']))
    assert np.isfinite(e); worst = max(worst, e)
    print("Beta(%g,%g) s=%g rho=%g v=%d  I: %.6f vs %.6f | J: %.6f vs %.6f | max abs diff %.2e"%(a,b,s,rho,v,I2,ref['I'],J2,ref['J'],e))
print("max abs diff over checked configs: %.3e"%worst); assert worst < 5e-4   # midpoint rule has O(1/n) endpoint error for small s (see convergence note in report)
