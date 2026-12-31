import numpy as np, time
from sim_core import *

rng = np.random.default_rng(0)
K = 32
edges, p, centers = make_grid(K)
H0 = 70.0
s_rel = 0.15

Dpop, wtpop = population_event_arrays(p, centers, H0, s_rel, nq=16)
S, dS, phi, Eg2 = pop_stats(H0, p, centers, Dpop, wtpop, s_rel)
print("S(H0,p) =", S, " dS =", dS, " sum p phi =", np.dot(p, phi))
Hstar = pseudo_true(p, centers, Dpop, wtpop, s_rel, H0)
print("H*(p) =", Hstar)

# finite difference check of influence phi
eps = 1e-4
k = 5
qplus = p.copy(); qplus[k] += eps; qplus /= qplus.sum()
qminus = p.copy(); qminus[k] -= eps; qminus /= qminus.sum()
hp = pseudo_true(qplus, centers, Dpop, wtpop, s_rel, H0)
hm = pseudo_true(qminus, centers, Dpop, wtpop, s_rel, H0)
fd = (hp - hm) / (2 * eps)
print("phi[k] analytic=", phi[k], " FD raw=", fd, " FD - mean=", fd - np.dot(p, phi))

N = 1500
pi = 0.4
idx_pop = rng.choice(K, size=N, p=p)
R = rng.random(N) < pi
idx_cat = idx_pop[R]
counts = np.bincount(idx_cat, minlength=K)
q = counts / counts.sum()
print("n_cat", counts.sum())
n_e = 1000
host = rng.choice(K, size=n_e, p=p)
d_j = dist_from_z(centers, H0)[host]
D = d_j + rng.normal(0, 1, size=n_e) * (s_rel * d_j)
t0 = time.time()
for _ in range(10):
    Hhat = estimate_H(D, 70.0, q, centers, s_rel)
print("Hhat", Hhat, "time per estimate", (time.time()-t0)/10)
ph, J = influence_phi(D, Hhat, q, centers, s_rel)
print("phi range", ph.min(), ph.max(), "J", J)
print("event var", event_variance(D, Hhat, q, centers, s_rel))
# compare plug-in catalogue variance vs empirical variance of pseudo-true over draws
Rrep = 200
Hs = []
for _ in range(Rrep):
    idx_pop = rng.choice(K, size=N, p=p)
    Rr = rng.random(N) < pi
    cnt = np.bincount(idx_pop[Rr], minlength=K).astype(float)
    qq = cnt / cnt.sum() if cnt.sum() > 0 else p
    Hs.append(pseudo_true(qq, centers, Dpop, wtpop, s_rel, H0))
Hs = np.array(Hs)
print("emp Var(H*(q))", Hs.var(ddof=1), "mean", Hs.mean())
# theoretical oracle variance at p
Vcat = (1.0/N)*np.sum(p*(1-pi)/pi*phi**2)
print("oracle linearized Vcat", Vcat, "sd", np.sqrt(Vcat))
