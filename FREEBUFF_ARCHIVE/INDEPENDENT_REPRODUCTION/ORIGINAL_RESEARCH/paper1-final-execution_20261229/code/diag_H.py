"""Diagnostic for Experiment H: oracle linearized catalogue variance and bias."""
import numpy as np
from sim_core import score_stats, pseudo_true, population_event_arrays, pop_stats
import run_experiments as R

rng = np.random.default_rng(8808)
pop = R.build_realistic_parent(N=4000, seed=8008)
N = pop["N"]; bins = pop["bins"]; pi_all = pop["pi"]; mass = pop["mass"]
K = R.K; centers = R.CENTERS; H0 = R.H0; s_rel = 0.2; ne = 600
h_k = np.bincount(bins, weights=mass, minlength=K); h_k = h_k / h_k.sum()
print("pi quantiles:", np.quantile(pi_all, [0, .01, .05, .25, .5, .75, .95, 1]))
print("mass quantiles:", np.quantile(mass, [0, .01, .25, .5, .75, .99, 1]))
print("ESS mass weights:", (mass.sum() ** 2 / np.sum(mass ** 2)))
# oracle pseudo-true at true mass histogram
Dpop, wtpop = population_event_arrays(h_k, centers, H0, s_rel, nq=32)
Hstar_true = pseudo_true(h_k, centers, Dpop, wtpop, s_rel, H0)
_, _, phi_true, _ = pop_stats(Hstar_true, h_k, centers, Dpop, wtpop, s_rel)
print("H*(true mass hist):", Hstar_true)
# oracle design variance for q_ht (mass/pi HT ratio), N fixed full parent
wpop = mass / pi_all
Mtot = wpop.sum()
Vcat_oracle = np.sum((1 - pi_all) * wpop ** 2 * phi_true[bins] ** 2) / (Mtot ** 2)
print("oracle Vcat (linearized, mass-weighted HT):", Vcat_oracle)
print("oracle DS estimate:", np.sqrt(Vcat_oracle))
# Oracle SRS-equivalent scale: sum (1-pi) phi^2/(pi^2 N^2) unweighted, for comparison
print("unweighted phi ms:", np.sum(h_k * phi_true ** 2))
# Run 200 reps to inspect distribution and compare Vcat2
store_est, store_vc, store_vev = [], [], []
D = R.draw_events(ne, h_k, centers, H0, s_rel, rng)
# event variance at q_true
H1, V1, phi1, J1, ok1 = R.estimate_all(D, 70.0, h_k, centers, s_rel)
print("single rep at true q: Hhat", H1, "Vev", V1)
for r in range(200):
    Rmask = rng.random(N) < pi_all
    D = R.draw_events(ne, h_k, centers, H0, s_rel, rng)
    w = mass[Rmask] / pi_all[Rmask]
    q_ht = R.q_raw(bins[Rmask], weights=w)
    Hh, Vev, phi_h, Jh, ok = R.estimate_all(D, 70.0, q_ht, centers, s_rel)
    if not ok:
        continue
    Mhat = w.sum()
    Vcat2 = np.sum((1 - pi_all[Rmask]) * (mass[Rmask] / pi_all[Rmask]) ** 2 *
                   phi_h[bins[Rmask]] ** 2) / (Mhat ** 2)
    store_est.append(Hh); store_vc.append(Vcat2); store_vev.append(Vev)
est = np.array(store_est)
print("reps", len(est))
print("mean", est.mean(), "bias", est.mean() - 70, "var", est.var(ddof=1),
      "sd", est.std(ddof=1), "min", est.min(), "max", est.max())
print("mean Vcat2", np.mean(store_vc), "mean Vev", np.mean(store_vev))
print("quantiles est:", np.quantile(est, [.01, .05, .5, .95, .99]))
print("var excluding 1% tails:", np.var(est[(est > np.quantile(est, .01)) & (est < np.quantile(est, .99))], ddof=1))
