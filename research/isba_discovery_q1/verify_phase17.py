"""Exact/deterministic checks for Phase 17 (no randomness).
A) neutral prior: N|pi ~ NB with q' s.t. pi-thinning gives fixed NB(r,q): exact pgf identity via Fractions.
B) Poisson(Lam/pi) thinned by pi gives Poisson(Lam): exact pmf identity (truncated sum, rel err).
C) TV bound: max over two-point laws of q(1-q)(r-1)/(1+q(r-1)) equals (sqrt r -1)/(sqrt r +1); brute-force over random-free grid of 3-point laws never exceeds it."""
from fractions import Fraction as F
import math, itertools
# A) thinning NB(r,q'): pgf (q'/(1-(1-q')s))^r ; pi-thinning -> s->1-pi+pi s -> NB with q''=q'/(q'+pi(1-q'))
for q in (F(1,3), F(1,2), F(4,5)):
    for pi in (F(1,5), F(1,2), F(9,10)):
        qp = pi*q/(1-(1-pi)*q)            # claimed N|pi parameter
        assert 0 < qp < 1
        for s in (F(0), F(1,3), F(-1,2)):
            lhs = (qp/(1-(1-qp)*(1-pi+pi*s)))
            rhs = q/(1-(1-q)*s)
            assert lhs == rhs
print("A ok")
# B) Poisson
w = 0
for Lam in (0.7, 3.0):
    for pi in (0.1, 0.5, 0.9):
        mu = Lam/pi
        for c in range(0, 8):
            s = sum(math.exp(-mu + n*math.log(mu) - math.lgamma(n+1)) * math.comb(n, c) * pi**c * (1-pi)**(n-c) for n in range(c, 400))
            t = math.exp(-Lam + c*math.log(Lam) - math.lgamma(c+1))
            w = max(w, abs(s/t-1))
print("B max rel err", w); assert w < 1e-10
# C) TV bound
for r in (1.5, 4.0, 25.0):
    best = max(q*(1-q)*(r-1)/(1+q*(r-1)) for q in [i/20000 for i in range(1, 20000)])
    bound = (math.sqrt(r)-1)/(math.sqrt(r)+1)
    assert abs(best-bound) < 1e-6
    # 3-point laws on Z in {a=1, mid, b=r}, grid over weights and mid
    mx = 0
    for mid in (1+(r-1)*k/6 for k in range(7)):
        for w1 in range(0, 41):
            for w2 in range(0, 41-w1):
                p = (w1/40, w2/40, (40-w1-w2)/40); Z = (1, mid, r)
                m = sum(pi_*z for pi_, z in zip(p, Z)); tv = 0.5*sum(pi_*abs(z/m-1) for pi_, z in zip(p, Z))
                mx = max(mx, tv)
    assert mx <= bound + 1e-12
print("C ok"); print("ALL PHASE-17 CHECKS PASSED")
