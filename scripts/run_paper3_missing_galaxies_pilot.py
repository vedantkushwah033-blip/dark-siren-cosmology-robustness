#!/usr/bin/env python3
"""Synthetic pilot for Paper 3: Bayesian hierarchical missing-galaxy population model.

Low-redshift redshift-only Poisson point-process benchmark. The unobserved galaxy
population is marginalized at the intensity level; this is not an exact shared
finite-latent-catalogue sampler and is not an LVK analysis.
"""
from __future__ import annotations
import argparse
import base64
import csv
import gzip
import hashlib
import json
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.special import expit, gammaln
from scipy.stats import norm

C_KM_S = 299792.458
Z_MIN, Z_MAX = 0.01, 0.25
LAMBDA_TRUE = 3000.0
ALPHA_TRUE, BETA_TRUE = 0.8, -1.4
H0_TRUE = 70.0
N_EVENTS = 10
N_REPLICATES_DEFAULT = 500
SEED_DEFAULT = 20261205


def redshift_pdf(z: np.ndarray) -> np.ndarray:
    return 3.0 * z**2 / (Z_MAX**3 - Z_MIN**3)


def distance_base(z: np.ndarray, omega_m: float = 0.3) -> np.ndarray:
    """Flat-LCDM luminosity distance at H0=70 km/s/Mpc."""
    zg = np.linspace(0.0, Z_MAX, 5001)
    inv_e = 1.0 / np.sqrt(omega_m * (1.0 + zg)**3 + (1.0 - omega_m))
    dz = np.diff(zg)
    integ = np.concatenate([[0.0], np.cumsum(0.5 * (inv_e[1:] + inv_e[:-1]) * dz)])
    dc = (C_KM_S / 70.0) * np.interp(z, zg, integ)
    return (1.0 + z) * dc


def weighted_quantile(grid: np.ndarray, prob: np.ndarray, q: float) -> float:
    cdf = np.cumsum(prob)
    return float(np.interp(q, cdf / cdf[-1], grid))


def summarize_h0(grid: np.ndarray, posterior: np.ndarray) -> dict:
    p = posterior / posterior.sum()
    return {
        "median": weighted_quantile(grid, p, 0.50),
        "lo68": weighted_quantile(grid, p, 0.16),
        "hi68": weighted_quantile(grid, p, 0.84),
        "lo95": weighted_quantile(grid, p, 0.025),
        "hi95": weighted_quantile(grid, p, 0.975),
        "normalization": float(p.sum()),
    }


def simulate_dataset(seed: int, n_events: int = N_EVENTS) -> dict:
    rng = np.random.default_rng(seed)
    n_parent = int(rng.poisson(LAMBDA_TRUE))
    u = rng.uniform(size=n_parent)
    z_parent = (Z_MIN**3 + u * (Z_MAX**3 - Z_MIN**3)) ** (1.0 / 3.0)
    x_parent = 2.0 * (z_parent - Z_MIN) / (Z_MAX - Z_MIN) - 1.0
    p_in = expit(ALPHA_TRUE + BETA_TRUE * x_parent)
    observed = rng.uniform(size=n_parent) < p_in
    z_obs, z_miss = z_parent[observed], z_parent[~observed]
    host_idx = rng.integers(0, n_parent, size=n_events)
    z_host = z_parent[host_idx]
    d_true = distance_base(z_host) * 70.0 / H0_TRUE
    sigma = np.maximum(20.0, 0.07 * d_true)
    d_obs = rng.normal(d_true, sigma)
    return {
        "seed": seed, "n_parent": n_parent, "z_parent": z_parent,
        "z_obs": z_obs, "z_miss": z_miss, "z_host": z_host,
        "host_idx": host_idx, "p_inclusion": p_in, "observed": observed,
        "d_true": d_true, "d_obs": d_obs, "sigma": sigma,
    }


def fit_dataset(data: dict, n_h: int = 41, n_a: int = 11,
                n_b: int = 11, n_zq: int = 400) -> tuple[dict, dict]:
    h_grid = np.linspace(55.0, 85.0, n_h)
    a_grid = np.linspace(-0.4, 2.0, n_a)
    b_grid = np.linspace(-3.0, 0.5, n_b)
    zq = np.linspace(Z_MIN, Z_MAX, n_zq, endpoint=False) + (Z_MAX - Z_MIN) / (2*n_zq)
    dz = (Z_MAX - Z_MIN) / n_zq
    wq = redshift_pdf(zq) * dz
    wq /= wq.sum()
    xq = 2.0 * (zq - Z_MIN) / (Z_MAX - Z_MIN) - 1.0
    dbase_q = distance_base(zq)

    z_obs, d_obs, sigma = data["z_obs"], data["d_obs"], data["sigma"]
    n_obs = len(z_obs)
    if n_obs == 0:
        raise RuntimeError("Synthetic catalogue unexpectedly contains no observed galaxies.")

    bin_edges = np.linspace(Z_MIN, Z_MAX, 11)
    obs_counts, _ = np.histogram(z_obs, bins=bin_edges)
    q_bins = np.digitize(zq, bin_edges[1:-1], right=False)
    lam = LAMBDA_TRUE

    dbase_obs = distance_base(z_obs)
    dbase_parent = distance_base(data["z_parent"])
    dist_grid = dbase_q[None, :] * 70.0 / h_grid[:, None]
    lgrid = norm.pdf(d_obs[:, None, None], loc=dist_grid[None, :, :],
                     scale=sigma[:, None, None])
    obs_dist = dbase_obs[None, :] * 70.0 / h_grid[:, None]
    lobs = norm.pdf(d_obs[:, None, None], loc=obs_dist[None, :, :],
                    scale=sigma[:, None, None]).sum(axis=2)
    oracle_dist = dbase_parent[None, :] * 70.0 / h_grid[:, None]
    loracle = norm.pdf(d_obs[:, None, None], loc=oracle_dist[None, :, :],
                       scale=sigma[:, None, None]).sum(axis=2)

    logpost = np.full((len(a_grid), len(b_grid), len(h_grid)), -np.inf)
    for ia, alpha in enumerate(a_grid):
        for ib, beta in enumerate(b_grid):
            c_q = expit(alpha + beta * xq)
            mu_bins = np.bincount(q_bins, weights=lam * wq * c_q, minlength=10)
            mu_bins = np.maximum(mu_bins, 1e-12)
            log_cat = float(np.sum(obs_counts*np.log(mu_bins) - mu_bins -
                                   gammaln(obs_counts + 1)))
            missing_intensity = lam * wq * (1.0 - c_q)
            missing_count = float(missing_intensity.sum())
            missing_term = np.einsum("khz,z->kh", lgrid, missing_intensity,
                                     optimize=True)
            event_density = (lobs + missing_term) / (n_obs + missing_count)
            logpost[ia, ib, :] = log_cat + np.log(
                np.maximum(event_density, 1e-300)).sum(axis=0)

    flat = logpost.ravel()
    maxlog = np.max(flat)
    norm_const = maxlog + np.log(np.exp(flat - maxlog).sum())
    joint = np.exp(logpost - norm_const)
    h_hier = joint.sum(axis=(0, 1))
    h_hier /= h_hier.sum()

    log_obs = np.log(np.maximum(lobs / n_obs, 1e-300)).sum(axis=0)
    p_obs = np.exp(log_obs - np.max(log_obs))
    p_obs /= p_obs.sum()
    log_oracle = np.log(np.maximum(loracle / len(data["z_parent"]), 1e-300)).sum(axis=0)
    p_oracle = np.exp(log_oracle - np.max(log_oracle))
    p_oracle /= p_oracle.sum()

    ab_post = joint.sum(axis=2)
    ab_post /= ab_post.sum()
    summaries = {
        "hierarchical": summarize_h0(h_grid, h_hier),
        "observed_only": summarize_h0(h_grid, p_obs),
        "oracle_simulation_only": summarize_h0(h_grid, p_oracle),
        "alpha_posterior_mean": float(np.sum(ab_post * a_grid[:, None])),
        "beta_posterior_mean": float(np.sum(ab_post * b_grid[None, :])),
        "n_observed": int(n_obs),
        "n_parent": int(data["n_parent"]),
        "n_missing_true_simulation": int(len(data["z_miss"])),
        "n_events": int(len(d_obs)),
        "posterior_joint_normalization": float(joint.sum()),
    }
    details = {
        "h_grid": h_grid.tolist(),
        "hierarchical_h0_posterior": h_hier.tolist(),
        "observed_only_h0_posterior": p_obs.tolist(),
        "oracle_h0_posterior": p_oracle.tolist(),
        "alpha_grid": a_grid.tolist(),
        "beta_grid": b_grid.tolist(),
        "alpha_beta_posterior": ab_post.tolist(),
    }
    return summaries, details


def run(replicates: int, seed: int, output: Path) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    rows = []
    start = time.time()
    galaxies_gz = output / "paper3_raw_galaxies.csv.gz"
    events_gz = output / "paper3_raw_gw_events.csv.gz"

    with gzip.open(galaxies_gz, "wt", newline="", encoding="utf-8") as gf, \
         gzip.open(events_gz, "wt", newline="", encoding="utf-8") as ef:
        gw, ew = csv.writer(gf), csv.writer(ef)
        gw.writerow(["replicate","seed","galaxy_id","redshift","catalogued",
                     "true_inclusion_probability","n_gw_events_assigned"])
        ew.writerow(["replicate","seed","event_id","host_galaxy_id","host_catalogued",
                     "host_redshift","true_distance_mpc","observed_distance_mpc",
                     "distance_sigma_mpc","true_H0"])
        for r in range(replicates):
            run_seed = seed + 10007*r
            data = simulate_dataset(run_seed)
            summary, details = fit_dataset(data)
            host_counts = np.bincount(data["host_idx"], minlength=data["n_parent"])
            for gid in range(data["n_parent"]):
                gw.writerow([r,run_seed,gid,f"{data['z_parent'][gid]:.8f}",
                             int(data["observed"][gid]),
                             f"{data['p_inclusion'][gid]:.8f}",int(host_counts[gid])])
            for eid,gid in enumerate(data["host_idx"]):
                ew.writerow([r,run_seed,eid,int(gid),int(data["observed"][gid]),
                             f"{data['z_host'][eid]:.8f}",f"{data['d_true'][eid]:.8f}",
                             f"{data['d_obs'][eid]:.8f}",f"{data['sigma'][eid]:.8f}",H0_TRUE])
            if r == 0:
                (output/"paper3_example_posterior.json").write_text(
                    json.dumps({"seed":run_seed,"summaries":summary,"posterior":details},
                               indent=2)+"\n",encoding="utf-8")
            row = {"replicate":r,"seed":run_seed,"true_H0":H0_TRUE}
            for arm, arm_summary in summary.items():
                if isinstance(arm_summary, dict):
                    for key,value in arm_summary.items():
                        row[f"{arm}_{key}"] = value
                else:
                    row[arm] = arm_summary
            rows.append(row)
            if (r+1)%25 == 0 or r+1 == replicates:
                print(f"completed {r+1}/{replicates} replicates",flush=True)

    df = pd.DataFrame(rows)
    raw_path = output/"paper3_pilot_replicates.csv"
    df.to_csv(raw_path,index=False)

    def wilson(successes: int, trials: int, z: float = 1.959963984540054):
        phat = successes/trials
        denom = 1+z*z/trials
        center = (phat+z*z/(2*trials))/denom
        half = z*np.sqrt(phat*(1-phat)/trials+z*z/(4*trials*trials))/denom
        return [float(center-half),float(center+half)]

    metrics = {}
    for arm in ("hierarchical","observed_only","oracle_simulation_only"):
        med = df[f"{arm}_median"].to_numpy()
        lo68,hi68 = df[f"{arm}_lo68"].to_numpy(),df[f"{arm}_hi68"].to_numpy()
        lo95,hi95 = df[f"{arm}_lo95"].to_numpy(),df[f"{arm}_hi95"].to_numpy()
        err = med-H0_TRUE
        c68 = int(np.sum((lo68<=H0_TRUE)&(H0_TRUE<=hi68)))
        c95 = int(np.sum((lo95<=H0_TRUE)&(H0_TRUE<=hi95)))
        metrics[arm] = {
            "replicates":int(replicates),"bias_median":float(err.mean()),
            "rmse_median":float(np.sqrt(np.mean(err**2))),
            "median_absolute_error":float(np.median(np.abs(err))),
            "coverage68":c68/replicates,"coverage68_wilson95":wilson(c68,replicates),
            "coverage95":c95/replicates,"coverage95_wilson95":wilson(c95,replicates),
            "mean_width68":float(np.mean(hi68-lo68)),
            "mean_width95":float(np.mean(hi95-lo95)),
        }
    metrics["completeness_parameter_recovery"] = {
        "alpha_true":ALPHA_TRUE,
        "alpha_mean_estimate":float(df["alpha_posterior_mean"].mean()),
        "alpha_bias":float(df["alpha_posterior_mean"].mean()-ALPHA_TRUE),
        "alpha_rmse":float(np.sqrt(np.mean((df["alpha_posterior_mean"]-ALPHA_TRUE)**2))),
        "beta_true":BETA_TRUE,
        "beta_mean_estimate":float(df["beta_posterior_mean"].mean()),
        "beta_bias":float(df["beta_posterior_mean"].mean()-BETA_TRUE),
        "beta_rmse":float(np.sqrt(np.mean((df["beta_posterior_mean"]-BETA_TRUE)**2))),
    }
    result = {
        "status":"exploratory_pilot_not_publication_result",
        "paper":"Paper 3: Bayesian Hierarchical Modelling of Missing Galaxy Populations in Dark-Siren Cosmology",
        "replicates":replicates,"seed":seed,
        "true_parameters":{"H0":H0_TRUE,"parent_ppp_rate":LAMBDA_TRUE,
                           "completeness_intercept":ALPHA_TRUE,
                           "completeness_slope":BETA_TRUE,
                           "n_events_per_replicate":N_EVENTS},
        "metrics":metrics,"runtime_seconds":time.time()-start,
        "limitations":[
            "Synthetic low-redshift redshift-only model; no real GW or survey data.",
            "Known parent redshift-shape and fixed parent PPP rate; these are not inferred.",
            "Missing galaxies are marginalized through PPP intensity, not sampled as a shared finite latent catalogue.",
            "GW event likelihood uses normalized expected galaxy intensity, not exact shared-realization marginalization.",
            "Catalogue likelihood is coarsened to ten redshift-bin Poisson counts.",
            "No sky position, luminosity, stellar mass, detector selection, peculiar velocity, or redshift measurement error.",
            "Exploratory grid posterior; no publication-grade calibration claim."
        ]}
    summary_path = output/"paper3_pilot_summary.json"
    summary_path.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")

    check_data = simulate_dataset(seed)
    coarse,_ = fit_dataset(check_data,n_h=41,n_a=11,n_b=11,n_zq=400)
    fine,_ = fit_dataset(check_data,n_h=81,n_a=15,n_b=15,n_zq=800)
    grid_check = {
        "seed":seed,"coarse_h0_median":coarse["hierarchical"]["median"],
        "fine_h0_median":fine["hierarchical"]["median"],
        "absolute_median_difference":abs(coarse["hierarchical"]["median"]-fine["hierarchical"]["median"]),
        "coarse_95_interval":[coarse["hierarchical"]["lo95"],coarse["hierarchical"]["hi95"]],
        "fine_95_interval":[fine["hierarchical"]["lo95"],fine["hierarchical"]["hi95"]],
        "interpretation":"single-dataset sensitivity diagnostic, not a general convergence proof"}
    (output/"paper3_grid_refinement_check.json").write_text(
        json.dumps(grid_check,indent=2)+"\n",encoding="utf-8")

    # Split galaxy-level records into 50-replicate chunks for manageable Git storage.
    encoded_files, chunk_gz, chunk_writer, current_chunk = [], None, None, None
    with gzip.open(galaxies_gz,"rt",newline="",encoding="utf-8") as source:
        reader = csv.DictReader(source)
        for row in reader:
            cid = int(row["replicate"])//50
            if cid != current_chunk:
                if chunk_gz is not None:
                    chunk_gz.close()
                chunk_path = output/f"paper3_raw_galaxies_reps_{cid*50:03d}_{cid*50+49:03d}.csv.gz"
                chunk_gz = gzip.open(chunk_path,"wt",newline="",encoding="utf-8")
                chunk_writer = csv.DictWriter(chunk_gz,fieldnames=reader.fieldnames)
                chunk_writer.writeheader()
                encoded_files.append(chunk_path)
                current_chunk = cid
            chunk_writer.writerow(row)
        if chunk_gz is not None:
            chunk_gz.close()
    encoded_files.append(events_gz)
    b64_files = []
    for p in encoded_files:
        q = output/(p.name+".b64")
        q.write_text(base64.b64encode(p.read_bytes()).decode("ascii")+"\n",encoding="ascii")
        b64_files.append(q)

    manifest = {
        "python":platform.python_version(),"numpy":np.__version__,
        "pandas":pd.__version__,"scipy":scipy.__version__,
        "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "replicate_csv_sha256":hashlib.sha256(raw_path.read_bytes()).hexdigest(),
        "summary_sha256":hashlib.sha256(summary_path.read_bytes()).hexdigest(),
        "raw_galaxy_rows":sum(1 for _ in gzip.open(galaxies_gz,"rt",encoding="utf-8"))-1,
        "raw_event_rows":sum(1 for _ in gzip.open(events_gz,"rt",encoding="utf-8"))-1,
        "raw_base64_exports":{p.name:{"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),
                                      "bytes":p.stat().st_size} for p in b64_files},
        "runtime_seconds":time.time()-start}
    (output/"paper3_pilot_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n",
                                                     encoding="utf-8")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--replicates",type=int,default=N_REPLICATES_DEFAULT)
    parser.add_argument("--seed",type=int,default=SEED_DEFAULT)
    parser.add_argument("--output",type=Path,default=Path("artifacts/paper3_pilot"))
    args = parser.parse_args()
    print(json.dumps(run(args.replicates,args.seed,args.output),indent=2))
