"""Stage III: independent implementation checks and comparison with the earlier code.

New estimator is core.py.  The old sim_core module is imported ONLY in this
comparison script, on identical data, never by the new estimator or experiments.
Run from mission_20261229/code:  python -B stage3_reproduction.py
"""
from __future__ import annotations
import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core as new

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "results"))
OLD_CODE = os.path.normpath(os.path.join(HERE, "..", "..", "code"))

H0, S_REL, K = 70.0, 0.15, 32


def main():
    res = {"experiment": "Stage III independent reproduction", "random_numbers_used": True,
           "seed": 2026122903, "tolerances": {"root_score": 1e-9, "root_xtol": 1e-10,
                                              "direct_new_vs_old_H": 1e-7, "direct_phi": 1e-5}}
    edges, p, centers = new.make_grid(K)
    # 1. Quadrature convergence of H*(p) and population score/tau2
    conv = []
    for nq in (24, 32, 40, 48, 64, 96):
        Dp, wp = new.population_measure(p, centers, H0, S_REL, nq=nq)
        hstar = new.pseudo_true(p, centers, S_REL, Dp, wp, H0=H0)
        st = new.population_stats(H0, p, centers, S_REL, Dp, wp)
        conv.append({"nq": nq, "Hstar_p": hstar, "S_at_H0": st["S"], "J": st["J"],
                     "tau2_event": st["tau2"], "mean_phi2": float(np.mean(st["phi"] ** 2))})
    res["quadrature_convergence"] = conv
    Dp, wp = new.population_measure(p, centers, H0, S_REL, nq=64)
    hstar_p = new.pseudo_true(p, centers, S_REL, Dp, wp, H0=H0)
    stp = new.population_stats(hstar_p, p, centers, S_REL, Dp, wp)
    phi_p = stp["phi"]

    # 2. Finite-difference check of the influence phi_k = dH*/dq_k (centred)
    fd_rows = []
    eps = 1e-5
    for k in (0, 5, 12, 20, 28, 31):
        # perturb q_k while preserving sum by changing a reference bin l
        l = 31 if k != 31 else 0
        qp = p.copy(); qm = p.copy()
        qp[k] += eps; qp[l] -= eps; qm[k] -= eps; qm[l] += eps
        hp = new.pseudo_true(qp / qp.sum(), centers, S_REL, Dp, wp, H0=H0)
        hm = new.pseudo_true(qm / qm.sum(), centers, S_REL, Dp, wp, H0=H0)
        fd = (hp - hm) / (2 * eps)
        fd_centered = fd  # directional perturbation already removes constant component
        analytic = phi_p[k] - phi_p[l]
        fd_rows.append({"k": k, "l": l, "fd_directional": fd, "analytic_directional": analytic,
                        "abs_diff": abs(fd - analytic)})
    res["influence_finite_difference"] = fd_rows
    res["influence_fd_max_abs_diff"] = max(r["abs_diff"] for r in fd_rows)

    # 3. Direct comparison with old implementation on identical data
    sys.path.insert(0, OLD_CODE)
    import sim_core as old  # noqa: E402
    rng = np.random.default_rng(2026122903)
    parent = new.fixed_parent_bins(1600, K)
    sel_bins = parent[rng.random(1600) < 0.4]
    q = new.raw_hist(sel_bins, K)
    D = new.draw_events(1000, p, centers, H0, S_REL, rng)
    t0 = time.time(); fit_new = new.estimate_fit(D, q, centers, S_REL); t_new = time.time() - t0
    t0 = time.time()
    H_old = old.estimate_H(D, 70.0, q, centers, S_REL)
    H_old2, Vev_old, phi_old, J_old, ok_old = old.estimate_all(D, 70.0, q, centers, S_REL)
    t_old = time.time() - t0
    # old influence at fit_new H for direct phi comparison
    phi_old_at_new, J_old_at_new = old.influence_phi(D, fit_new["H"], q, centers, S_REL)
    direct = {
        "data": {"seed": 2026122903, "N": 1600, "pi": 0.4, "n_e": 1000, "n_selected": int(len(sel_bins))},
        "new": {"H": fit_new["H"], "ok": fit_new["ok"], "method": fit_new["method"], "score": fit_new["score"],
                "J": fit_new["J"], "V_event": fit_new["V_event"], "time_s": t_new},
        "old": {"H_estimate_H": H_old, "H_estimate_all": H_old2, "ok": ok_old, "J": J_old,
                "V_event": Vev_old, "time_s": t_old},
        "abs_diff_H": abs(fit_new["H"] - H_old2),
        "abs_diff_J": abs(fit_new["J"] - J_old),
        "abs_diff_V_event": abs(fit_new["V_event"] - Vev_old),
        "phi_max_abs_diff_new_vs_old_at_new_H": float(np.max(np.abs(fit_new["phi"] - phi_old_at_new))),
    }
    res["direct_comparison"] = direct
    res["direct_comparison"]["pass"] = bool(
        direct["abs_diff_H"] < 1e-7 and direct["abs_diff_J"] < 1e-8 and
        direct["abs_diff_V_event"] < 1e-6 and direct["phi_max_abs_diff_new_vs_old_at_new_H"] < 1e-5)
    # 4. Old stored values comparison
    res["old_stored_comparison"] = {
        "old_check_core3_Hstar_nq32": 70.00011297661754,
        "new_Hstar_nq32": next(r["Hstar_p"] for r in conv if r["nq"] == 32),
        "old_check_core3_oracle_Vcat_N1500": 0.6236213607236535,
        "new_oracle_Vcat_N1500_pi0.4": float((1.0 / 1500.0) * np.sum(p * (1 - 0.4) / 0.4 * phi_p ** 2)),
    }
    res["all_pass"] = bool(res["direct_comparison"]["pass"] and res["influence_fd_max_abs_diff"] < 1e-3)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "stage3_reproduction.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps(res, indent=2))
    return 0 if res["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
