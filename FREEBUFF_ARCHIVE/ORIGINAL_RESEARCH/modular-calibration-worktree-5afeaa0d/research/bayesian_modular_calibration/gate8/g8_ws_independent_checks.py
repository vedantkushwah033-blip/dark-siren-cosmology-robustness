"""Independent second-route checks (no random numbers). Joint posterior via theta-GRID sum (no Beta functions)
versus closed form used in g8_ws_priors_coverage.py; Bayes-average coverage identity for a proper prior."""
import json, math, numpy as np
from math import comb
lam=12; n=6; Nmax=80
th=(np.arange(4000)+0.5)/4000
def pr(N):
    N=int(N); return math.exp(-lam)*float(lam)**N/math.factorial(N)
def beta_fn(p,q): return math.exp(math.lgamma(p)+math.lgamma(q)-math.lgamma(p+q))
maxdiff=0; bayes_cov=0.0; mass=0.0; tot=0.0; Eint=0.0
for a in range(n+1):
    for b in range(Nmax-n+1):
        Ns=np.arange(n+b,Nmax+1)
        # route 1: theta grid
        w1=np.array([pr(N)*comb(int(N)-n,b)*np.mean(th**(a+b)*(1-th)**(N-a-b)) for N in Ns])*comb(n,a)
        # route 2: closed form
        w2=np.array([pr(N)*comb(int(N)-n,b)*beta_fn(a+b+1,N-a-b+1) for N in Ns])*comb(n,a)
        maxdiff=max(maxdiff,np.max(np.abs(w1-w2))/max(w2.max(),1e-300)) if w2.max()>1e-14 else maxdiff
        pm=w2.sum()   # = P(a,b) under the prior
        if pm<1e-14: continue
        tot+=pm; u=Ns-(a+b); p=w2/pm; c=np.cumsum(p)
        lo=u[np.searchsorted(c,0.025-1e-12)]; hi=u[min(np.searchsorted(c,0.975-1e-12),len(u)-1)]
        inside=(u>=lo)&(u<=hi); bayes_cov+=pm*inside.dot(p)   # E[posterior mass of interval] = Bayes coverage
        Eint+=pm*0
res={'max_rel_diff_gridroute_vs_closed_form':float(maxdiff),'total_prior_predictive_mass(should be ~1 up to Nmax truncation)':float(tot),'bayes_average_coverage_joint':float(bayes_cov/tot),'bayes_coverage_ge_0.95':bool(bayes_cov/tot>=0.95-1e-9)}
json.dump(res,open('g8_ws_independent_checks_results.json','w'),indent=1); print(res)
