import numpy as np, time
from sim_core import *

rng = np.random.default_rng(3)
K = 32
edges, p, centers = make_grid(K)
H0, s_rel = 70.0, 0.15
Dpop, wtpop = population_event_arrays(p, centers, H0, s_rel, nq=32)
S, dS, phi_p, _ = pop_stats(H0, p, centers, Dpop, wtpop, s_rel)
pi = 0.4

for N in (1500, 3000, 6000, 12000):
    raw = N * p
    cp = np.floor(raw).astype(int)
    rem = N - cp.sum()
    cp[np.argsort(-(raw - cp))[:rem]] += 1
    Rrep = 600
    Hnl, Hlin, Vor = [], [], []
    t0 = time.time()
    for _ in range(Rrep):
        sc = rng.binomial(cp, pi)
        n = sc.sum()
        qq = sc / n
        # linearized catalogue limit at p
        Hlin.append(H0 + np.sum(phi_p * (qq - p)))
        Hnl.append(pseudo_true(qq, centers, Dpop, wtpop, s_rel, H0))
        Nhat = n / pi
        Vor.append(np.sum(sc * (1-pi) * phi_p**2 / pi**2) / Nhat**2)
    Hnl = np.array(Hnl); Hlin = np.array(Hlin); Vor = np.array(Vor)
    vnl = Hnl.var(ddof=1); vlin = Hlin.var(ddof=1); vor = Vor.mean()
    print(f"N={N:6d}  Var nonlinear={vnl:.4f}  Var linear={vlin:.4f}  oracle={vor:.4f}  "
          f"nonlin/lin={vnl/vlin:.3f}  oracle/lin={vor/vlin:.3f}  time={time.time()-t0:.1f}s")
