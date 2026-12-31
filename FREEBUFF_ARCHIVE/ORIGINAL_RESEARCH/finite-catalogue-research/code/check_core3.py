import numpy as np
from sim_core import *

rng = np.random.default_rng(2)
K = 32
edges, p, centers = make_grid(K)
H0, s_rel = 70.0, 0.15
Dpop, wtpop = population_event_arrays(p, centers, H0, s_rel, nq=32)
S, dS, phi_p, _ = pop_stats(H0, p, centers, Dpop, wtpop, s_rel)
print("H*(p)", pseudo_true(p, centers, Dpop, wtpop, s_rel, H0))

N = 1500
raw = N * p
cp = np.floor(raw).astype(int)
rem = N - cp.sum()
cp[np.argsort(-(raw - cp))[:rem]] += 1
pi = 0.4

Rrep = 400
Hs, Vp, Vo = [], [], []
# use a fixed event sample for influence evaluation? use fresh events n_e=1500 each rep like real analysis
n_e = 1500
for _ in range(Rrep):
    sc = rng.binomial(cp, pi)
    qq = sc / sc.sum()
    Hstar = pseudo_true(qq, centers, Dpop, wtpop, s_rel, H0)
    Hs.append(Hstar)
    # events
    host = rng.choice(K, size=n_e, p=p)
    d = dist_from_z(centers, H0)[host]
    D = d + rng.normal(0, 1, n_e) * s_rel * d
    phi_q, J = influence_phi(D, Hstar, qq, centers, s_rel)
    Nhat = sc.sum() / pi
    Vp.append(np.sum(sc * (1-pi) * phi_q**2 / pi**2) / Nhat**2)
    Vo.append((1.0/N) * np.sum(p * (1-pi) * phi_p**2 / pi))
Hs = np.array(Hs); Vp = np.array(Vp); Vo = np.array(Vo)
print("emp Var(H*)", Hs.var(ddof=1))
print("mean plugin (phi at q, Nhat)", Vp.mean(), "ratio", Vp.mean()/Hs.var(ddof=1))
print("mean oracle linearized", Vo.mean(), "ratio", Vo.mean()/Hs.var(ddof=1))
print("MC SE of var approx", Hs.var(ddof=1)*np.sqrt(2/(Rrep-1)))
