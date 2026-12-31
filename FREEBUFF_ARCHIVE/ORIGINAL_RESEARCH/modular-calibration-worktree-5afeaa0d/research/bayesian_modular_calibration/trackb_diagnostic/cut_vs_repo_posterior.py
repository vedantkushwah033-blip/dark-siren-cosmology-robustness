"""EXPLORATORY single-dataset diagnostic (no simulation study, no code of the repo modified).

Reproduction (repo branch research/strict-inclusion-posterior-mode-20261120, PYTHONPATH=src):
  python scripts/run_independent_validation_inclusion_h0_smoke.py --output-dir OUT --n-detected 30 --n-parent 1200 --degree 1
then:  python cut_vs_repo_posterior.py OUT
Compares, on the SAME saved per-node selected log-likelihoods L_k(h) (k = quadrature node, weight w_k = p(theta_k | V)):
  repo  : p(h | E,V) ~ sum_k w_k exp(L_k(h))                      (marginal likelihood, normalised once)
  cut   : p_cut(h)   = sum_k w_k * exp(L_k(h)) / int exp(L_k)      (normalised per node, then mixed)
Uniform H0 prior on the saved grid. The two differ by the theta-weights: w_k versus w_k * m_k, m_k = int exp(L_k(h)) dh.
"""
import json, sys
import numpy as np, pandas as pd
from scipy.special import logsumexp

out = sys.argv[1]
q = pd.read_csv(f"{out}/inclusion_quadrature_order_15.csv"); w = q.posterior_weight.to_numpy()
d = pd.read_csv(f"{out}/selected_likelihood_order_15.csv")
L = d.pivot(index="node_index", columns="H0", values="node_log_selected_likelihood").sort_index()
h = L.columns.to_numpy(float); L = L.to_numpy()
lw = np.where(w > 0, np.log(np.where(w > 0, w, 1)), -np.inf)

def stats(logp):
    p = np.exp(logp - logp.max()); p /= np.trapezoid(p, h)
    m = np.trapezoid(h * p, h); sd = np.sqrt(np.trapezoid((h - m) ** 2 * p, h))
    c = np.cumsum(p * np.gradient(h)); c /= c[-1]
    qf = lambda a: float(np.interp(a, c, h))
    return dict(mean=m, sd=sd, q025=qf(.025), q975=qf(.975), width95=qf(.975) - qf(.025))

repo = logsumexp(L + lw[:, None], axis=0)
per = np.empty_like(L)
for k in range(L.shape[0]):
    p = np.exp(L[k] - L[k].max()); per[k] = p / np.trapezoid(p, h)
cut = np.log((w[:, None] * per).sum(0))
mk = np.trapezoid(np.exp(L - L.max(1, keepdims=True)), h, axis=1) * np.exp(L.max(1))
wj = w * mk; wj /= wj.sum()
res = {"repo(joint marginal)": stats(repo), "cut(per-node normalised)": stats(cut),
       "tv_distance_theta_weights_cut_vs_joint": float(0.5 * np.abs(wj - w).sum())}
print(json.dumps(res, indent=1))
