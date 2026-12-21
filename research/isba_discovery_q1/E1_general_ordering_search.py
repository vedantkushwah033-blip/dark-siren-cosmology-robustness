"""Deterministic exhaustive grid search: is J >= I (matched marginals) a general inequality? Two-point pi, r~Bin(v,pi), c~Poisson(lam_pi) (truncated at 60)."""
import itertools, numpy as np
from scipy import stats
cs = np.arange(0, 61)
best = None; viol = 0; tot = 0
P = [0.1, 0.3, 0.5, 0.7, 0.9]; U = [0.1, 0.3, 0.5, 0.7, 0.9]; L = [0.2, 1, 3, 10, 30]
for p1, p2 in itertools.combinations(P, 2):
  for u in U:
    for v in (1, 3, 10):
      for l1, l2 in itertools.product(L, L):
        if l1 == l2: continue
        pi = np.array([p1, p2]); w = np.array([u, 1-u]); Z = np.stack([stats.poisson.pmf(cs, l1), stats.poisson.pmf(cs, l2)], 1)  # [c,2]
        Z = Z/Z.sum(0, keepdims=True); m = Z@w
        I = J = 0.0
        for r in range(v+1):
            pr = stats.binom.pmf(r, v, pi)*w; Pr = pr.sum(); f = pr/Pr
            EZ = Z@f; q = Z*f/EZ[:, None]
            with np.errstate(divide='ignore', invalid='ignore'):
                KL_qf = np.nansum(q*np.log(q/f), 1); KL_fq = np.nansum(f*np.log(f/q), 1)
            I += np.sum(Pr*EZ*KL_qf); J += np.sum(Pr*m*KL_fq)
        tot += 1
        if J < I - 1e-12:
            viol += 1
            if best is None or (I-J) > best[0]: best = (I-J, p1, p2, u, v, l1, l2, I, J)
print("configs", tot, "violations of J>=I:", viol)
if best: print("largest violation: I-J=%.5f at p=(%.1f,%.1f) u=%.1f v=%d lam=(%g,%g) I=%.5f J=%.5f" % best)
