"""Track B feasibility: sharp posterior-mean bounds over ALL couplings of the (pi,N) prior with fixed marginals (Frechet class),
via Charnes-Cooper linear program (HiGHS). Deterministic. Likelihood fixed: r|pi~Bin(v,pi), c|N,pi~Bin(N,pi).
Compared with: independent coupling, comonotone, countermonotone, and the cut posterior mean (c ignored)."""
import numpy as np
from scipy import stats, optimize
n1 = 40; pg = (np.arange(n1)+0.5)/n1; p = stats.beta.pdf(pg, 2, 2); p /= p.sum()
N = np.arange(0, 91); q = stats.poisson.pmf(N, 40); q /= q.sum()
def cond_lik(r, v, c):
    return stats.binom.pmf(r, v, pg)[:, None]*stats.binom.pmf(c, N[None, :], pg[:, None])      # [i,j]
def coupling_mean(gam, L): return (gam*L*pg[:, None]).sum()/(gam*L).sum()
def comonotone(p, q, anti=False):
    # monotone rearrangement (north-west corner rule on sorted masses)
    gam = np.zeros((len(p), len(q))); pp = p.copy(); qq = q.copy()
    ii = list(range(len(p))); jj = list(range(len(q)))
    if anti: jj = jj[::-1]
    a = b = 0
    while a < len(ii) and b < len(jj):
        m = min(pp[ii[a]], qq[jj[b]]); gam[ii[a], jj[b]] += m; pp[ii[a]] -= m; qq[jj[b]] -= m
        if pp[ii[a]] <= 1e-15: a += 1
        if qq[jj[b]] <= 1e-15: b += 1
    return gam
def lp_bound(L, sense):
    n2 = len(N); nv = n1*n2+1
    # variables: y_ij (flattened), t ; maximize/minimize sum pg_i L_ij y_ij  s.t. sum L y = 1, row sums = t p_i, col sums = t q_j
    c = np.concatenate([(pg[:, None]*L).ravel(), [0.0]])*(-sense)
    Aeq = []; beq = []
    Aeq.append(np.concatenate([L.ravel(), [0.0]])); beq.append(1.0)
    for i in range(n1):
        row = np.zeros(nv); row[i*n2:(i+1)*n2] = 1; row[-1] = -p[i]; Aeq.append(row); beq.append(0.0)
    for j in range(n2-1):                                   # last column redundant
        row = np.zeros(nv); row[j:n1*n2:n2] = 1; row[-1] = -q[j]; Aeq.append(row); beq.append(0.0)
    res = optimize.linprog(c, A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=[(0, None)]*nv, method='highs')
    assert res.status == 0, res.message
    return -sense*res.fun
v = 10
for (r, c) in ((5, 8), (5, 20), (5, 40), (3, 40), (7, 15)):
    L = cond_lik(r, v, c); L = L/L.max()   # rescale (posterior mean is scale-invariant); avoids LP ill-conditioning
    lo, hi = lp_bound(L, -1), lp_bound(L, +1)
    ind = coupling_mean(np.outer(p, q), L); com = coupling_mean(comonotone(p, q), L); cnt = coupling_mean(comonotone(p, q, True), L)
    pc = stats.binom.pmf(r, v, pg)*p; cut = (pc*pg).sum()/pc.sum()
    print("r=%d c=%2d | posterior mean of pi: LP min %.4f  max %.4f | independent %.4f comonotone %.4f countermonotone %.4f | cut %.4f" % (r, c, lo, hi, ind, com, cnt, cut))
    ok = (hi <= pg.max()+1e-6) and (lo >= pg.min()-1e-6) and (lo-1e-9 <= min(ind, com, cnt)) and (max(ind, com, cnt) <= hi+1e-9)
    print("   sanity (bounds inside [min pi, max pi] and bracket the three couplings):", "OK" if ok else "FAILED -> LP numerically unreliable (likelihood entries span >1e30); row NOT usable")
print("rows flagged FAILED must be excluded; no row is claimed from them")
