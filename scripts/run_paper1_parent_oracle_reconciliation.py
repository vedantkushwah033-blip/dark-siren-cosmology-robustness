#!/usr/bin/env python3
"""Paper 1: repeat full-parent oracle coverage on 10 fixed parents from the 100-rep campaign.

This is a reconciliation experiment, not a production estimator comparison.
It generates 200 detected-event replicates per selected parent using exact
truncated-normal sampling conditional on the detection threshold, then evaluates
the exact discrete finite-parent, selection-normalized likelihood on the
original 281-point H0 grid. All replicate-level outputs are preserved.
"""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.special import logsumexp, log_ndtr, ndtr, ndtri
from scipy.stats import t
C_KM_S = 299792.458

def draw_detected_distances(rng, z, host_weights, h0_true, sigma, threshold, n_events):
    mu = C_KM_S * z / h0_true
    p_detect = ndtr((mu - threshold) / sigma)
    p_host = host_weights * p_detect
    p_host = p_host / p_host.sum()
    ids = rng.choice(z.size, size=n_events, replace=True, p=p_host)
    selected_mu = mu[ids]
    lower = ndtr((threshold - selected_mu) / sigma)
    u = lower + rng.random(n_events) * (1.0 - lower)
    d = selected_mu + sigma * ndtri(u)
    if np.any(d < threshold):
        raise ArithmeticError("conditional event sampler generated an undetected event")
    return d

def posterior_quantiles(distances, means, logw, log_detection, hgrid, sigma):
    log_num = np.zeros(hgrid.size)
    log_const = np.log(sigma * np.sqrt(2.0 * np.pi))
    for d in distances:
        logpdf = -0.5 * ((d - means) / sigma) ** 2 - log_const
        log_num += logsumexp(logpdf + logw[None, :], axis=1)
    loglike = log_num - len(distances) * log_detection
    density = np.exp(loglike - np.max(loglike))
    density /= trapezoid(density, hgrid)
    cdf = np.r_[0.0, np.cumsum(0.5 * (density[1:] + density[:-1]) * np.diff(hgrid))]
    cdf /= cdf[-1]
    q = np.interp([0.025, 0.05, 0.16, 0.50, 0.84, 0.95, 0.975], cdf, hgrid)
    return q

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("artifact_root", type=Path)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--parents", type=int, default=10)
    ap.add_argument("--replicates-per-parent", type=int, default=200)
    ap.add_argument("--seed", type=int, default=990000)
    ap.add_argument("--h0-points", type=int, default=281)
    args = ap.parse_args()
    root = args.artifact_root
    manifest = json.loads((root / "manifest.json").read_text())
    bad = [n for n,h in manifest.items() if not (root/n).is_file() or hashlib.sha256((root/n).read_bytes()).hexdigest()!=h]
    if bad:
        raise AssertionError(f"source artifact manifest mismatch: {bad[:10]}")
    ledger = pd.read_csv(root / "replicate_ledger.csv")
    if len(ledger) != 600 or ledger.replicate.nunique() != 100:
        raise AssertionError("unexpected source campaign ledger dimensions")
    hgrid = np.linspace(20.0, 300.0, args.h0_points)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    rows=[]
    for rep in range(args.parents):
        cell=f"gp0_n100_r{rep:03d}"
        cfg=json.loads((root / "replicates" / cell / "config.json").read_text())
        parent=pd.read_csv(root / "replicates" / cell / "truth" / "analysis_parent_truth.csv")
        z=parent.redshift.to_numpy(float)
        gen=cfg["analysis_generator_config"]
        zmin,zmax=map(float,gen["redshift_domain"])
        sigma=float(gen["sigma_mpc"]); threshold=float(gen["detection_threshold_mpc"])
        h0_true=float(gen["h0_true_km_s_mpc"]); n_events=int(gen["n_detected_events"])
        host=1.0+1.5*(z-zmin)/(zmax-zmin)
        means=C_KM_S*z[None,:]/hgrid[:,None]
        logw=np.log(host)-logsumexp(np.log(host))
        log_detection=logsumexp(log_ndtr((means-threshold)/sigma)+logw[None,:],axis=1)
        rng=np.random.default_rng(args.seed+rep)
        for sim in range(args.replicates_per_parent):
            distances=draw_detected_distances(rng,z,host,h0_true,sigma,threshold,n_events)
            q=posterior_quantiles(distances,means,logw,log_detection,hgrid,sigma)
            rows.append({
                "parent_replicate":rep,"event_replicate":sim,"source_cell":cell,
                "h0_true":h0_true,"n_events":n_events,
                "median":q[3],"median_bias":q[3]-h0_true,
                "q025":q[0],"q05":q[1],"q16":q[2],"q84":q[4],"q95":q[5],"q975":q[6],
                "covered68":int(q[2]<=h0_true<=q[4]),
                "covered90":int(q[1]<=h0_true<=q[5]),
                "covered95":int(q[0]<=h0_true<=q[6]),
                "width68":q[4]-q[2],
                "source_parent_n":len(z),"sigma_mpc":sigma,"threshold_mpc":threshold,
                "seed":args.seed+rep
            })
    frame=pd.DataFrame(rows)
    frame.to_csv(out/"replicates.csv",index=False)
    parent_summary=frame.groupby("parent_replicate").agg(
        n=("median_bias","size"),mean_median_bias=("median_bias","mean"),
        coverage68=("covered68","mean"),coverage90=("covered90","mean"),
        coverage95=("covered95","mean"),mean_width68=("width68","mean")
    ).reset_index()
    parent_summary.to_csv(out/"parent_summary.csv",index=False)
    n=len(frame); k=int(frame.covered68.sum()); p=k/n
    # Wilson interval and parent-cluster standard error are both reported.
    zz=1.959963984540054; den=1+zz*zz/n
    center=(p+zz*zz/(2*n))/den
    half=zz*np.sqrt(p*(1-p)/n+zz*zz/(4*n*n))/den
    cluster_se=float(parent_summary.coverage68.std(ddof=1)/np.sqrt(len(parent_summary)))
    bias=frame.median_bias.to_numpy(float)
    summary={
        "status":"COMPLETED","parents":args.parents,"replicates_per_parent":args.replicates_per_parent,
        "total_replicates":n,"h0_grid_points":args.h0_points,"h0_grid_min":20.0,"h0_grid_max":300.0,
        "h0_true":float(frame.h0_true.iloc[0]),"mean_median_bias":float(bias.mean()),
        "median_bias_sd":float(bias.std(ddof=1)),"median_bias_mcse":float(bias.std(ddof=1)/np.sqrt(n)),
        "rmse":float(np.sqrt(np.mean(bias**2))),"coverage68":p,
        "coverage68_wilson95_low":float(center-half),"coverage68_wilson95_high":float(center+half),
        "coverage68_parent_cluster_se":cluster_se,
        "coverage90":float(frame.covered90.mean()),"coverage95":float(frame.covered95.mean()),
        "mean_width68":float(frame.width68.mean()),
        "interpretation":"Fixed-parent repeated-sampling diagnostic on 10 parent frames drawn from the 100-replicate campaign; not SBC."
    }
    (out/"summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True))
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(hashes,indent=2,sort_keys=True))
    print(json.dumps(summary,indent=2))
if __name__=="__main__":
    main()
