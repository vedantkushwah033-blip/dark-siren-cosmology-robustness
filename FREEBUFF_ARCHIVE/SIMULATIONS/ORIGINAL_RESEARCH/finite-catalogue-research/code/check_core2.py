import numpy as np
from sim_core import *

rng = np.random.default_rng(1)
K = 32
edges, p, centers = make_grid(K)
H0 = 70.0
s_rel = 0.15

for nq in (16, 24, 40):
    Dpop, wtpop = population_event_arrays(p, centers, H0, s_rel, nq=nq)
    S, dS, phi, Eg2 = pop_stats(H0, p, centers, Dpop, wtpop, s_rel)
    print("nq", nq, "S(H0,p)=", S, "H*(p)=", pseudo_true(p, centers, Dpop, wtpop, s_rel, H0))

Dpop, wtpop = population_event_arrays(p, centers, H0, s_rel, nq=32)
S, dS, phi, _ = pop_stats(H0, p, centers, Dpop, wtpop, s_rel)

# deterministic fixed parent counts
N = 1500
raw = N * p
counts_parent = np.floor(raw).astype(int)
rem = N - counts_parent.sum()
order = np.argsort(-(raw - counts_parent))
counts_parent[order[:rem]] += 1
assert counts_parent.sum() == N
print("parent counts sum", counts_parent.sum(), "nonzero bins", np.sum(counts_parent > 0))

pi = 0.4
Nhat_factor = 1.0 / N
formula_const = (1.0/N)*np.sum(p*(1-pi)/pi*phi**2)
print("fixed-parent oracle Vcat", formula_const)

Rrep = 400
Hs = []
Vplugin = []
for _ in range(Rrep):
    # Bernoulli sampling within fixed parent
    sel_counts = rng.binomial(counts_parent, pi)
    qq = sel_counts / max(sel_counts.sum(), 1)
    # HT/Hajek weights are identical here since pi constant -> qq
    Hs.append(pseudo_true(qq, centers, Dpop, wtpop, s_rel, H0) if sel_counts.sum() > 0 else np.nan)
    # plugin formula using phi at qq and observed units (bin-level expectation): sum_i in C ... / Nhat^2
    # per-unit phi is phi[bin]; Nhat = sum_{i in C} 1/pi = n_cat/pi
    ncat = sel_counts.sum()
    Nhat = ncat / pi
    ph_hat = phi  # for linearization at p; use exact influence at qq would be slightly different
    val = (1.0/(Nhat**2)) * np.sum(sel_counts * (1-pi) * phi**2 / pi**2)
    Vplugin.append(val)
Hs = np.array(Hs)
Vplugin = np.array(Vplugin)
print("emp Var(H*)", np.nanvar(Hs, ddof=1), "mean", np.nanmean(Hs))
print("mean plugin Vcat", Vplugin.mean(), "ratio to emp", Vplugin.mean()/np.nanvar(Hs, ddof=1))
