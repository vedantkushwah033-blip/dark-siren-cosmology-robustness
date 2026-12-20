"""Stage 1 numerical sanity check of Lemma 4 (Claude, 2026-12-20). Cheap and exact: intercept-only logistic MAP, p=1, phi=1,
true pi0 (correct specification so A=B=pi0(1-pi0)), penalty precision P. The estimator depends on the data only through
r~Bin(n,pi0): beta_hat solves r - n*expit(b) - P*b = 0 (unique, strictly monotone). Exact expectation by summing over r.
Checks: n*E[delta] -> const (bias O(1/n)); n*Var(delta) -> 1/A; remainder n^2*(Var - 1/(A n)) bounded (so the lemma's O(n^{-3/2})
is valid but NOT sharp). No random numbers. Usage: python3 s1_lemma4_exact_check.py"""
import math
from scipy.stats import binom
from scipy.optimize import brentq
def expit(x): return 1/(1+math.exp(-x))
pi0=0.3; bstar=math.log(pi0/(1-pi0)); A=pi0*(1-pi0)
for P in (1.0,):
    print("P=",P,"pi0=",pi0)
    for n in (25,50,100,200,400,800,1600):
        pm=binom.pmf(range(n+1),n,pi0)
        bh=[brentq(lambda b:r-n*expit(b)-P*b,-60,60,xtol=1e-14) for r in range(n+1)]
        d=[b-bstar for b in bh]
        m=sum(p*x for p,x in zip(pm,d)); v=sum(p*x*x for p,x in zip(pm,d))-m*m
        # predicted leading bias: -A^-1 P b*/n + second-order term (here  (1/2) A^-2 * dA/db ... ) reported empirically only
        print(f"n={n:5d}  n*E[delta]={n*m:+.4f}  n*Var={n*v:.4f} (1/A={1/A:.4f})  n^1.5*(Var-1/(An))={n**1.5*(v-1/(A*n)):+.3f}  n^2*(Var-1/(An))={n**2*(v-1/(A*n)):+.3f}")
