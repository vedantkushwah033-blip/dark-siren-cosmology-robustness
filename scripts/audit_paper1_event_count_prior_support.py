#!/usr/bin/env python3
"""Paper 1: nested event-count sensitivity to prior upper support.

For each fixed parent/H0 replicate, generate 20 detected distances once and
analyse nested prefixes of 4, 10, and 20 events under Uniform(20,300) and
Uniform(20,1000). This is an exploratory diagnostic, not a final powered study.
"""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.special import logsumexp, log_ndtr, ndtr, ndtri
from run_paper1_parent_oracle_reconciliation import C_KM_S, draw_detected_distances

def posterior(d, cache):
    hgrid, means, logw, logdet, logconst = cache
    lognum = np.zeros(len(hgrid))
    # Chunk event dimension to limit memory while keeping vectorized reductions.
    for start in range(0, len(d), 4):
        ds = np.asarray(d[start:start+4])
        lp = -0.5*((ds[:,None,None]-means[None,:,:])/140.0)**2 - logconst + logw[None,None,:]
        mx = np.max(lp, axis=2)
        lognum += np.sum(mx + np.log(np.sum(np.exp(lp-mx[:,:,None]), axis=2)), axis=0)
    loglike = lognum - len(d)*logdet
    density = np.exp(loglike-np.max(loglike))
    density /= trapezoid(density, hgrid)
    cdf = np.r_[0.0, np.cumsum(0.5*(density[1:]+density[:-1])*np.diff(hgrid))]
    cdf /= cdf[-1]
    q = np.interp([.025,.05,.16,.5,.84,.95,.975], cdf, hgrid)
    mass_above_300 = 1.0-float(np.interp(300.0,hgrid,cdf))
    return q,mass_above_300

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("artifact_root",type=Path)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--h0-values",type=float,nargs="+",default=[70.,230.,290.])
    ap.add_argument("--events",type=int,nargs="+",default=[4,10,20])
    ap.add_argument("--parents",type=int,default=10)
    ap.add_argument("--replicates-per-parent",type=int,default=5)
    ap.add_argument("--seed",type=int,default=2026120900)
    ap.add_argument("--grid-spacing",type=float,default=.5)
    a=ap.parse_args()
    if sorted(a.events)!=[4,10,20]: raise ValueError("this implementation expects nested event counts 4, 10, and 20")
    root=a.artifact_root
    manifest=json.loads((root/"manifest.json").read_text())
    bad=[n for n,h in manifest.items() if not (root/n).is_file() or hashlib.sha256((root/n).read_bytes()).hexdigest()!=h]
    if bad: raise AssertionError(f"source artifact manifest mismatch: {bad[:10]}")
    out=a.output_dir;out.mkdir(parents=True,exist_ok=True)
    supports=[(20.,300.),(20.,1000.)]
    parents=[];cache={}
    for rep in range(a.parents):
        base=root/"replicates"/f"gp0_n100_r{rep:03d}"
        cfg=json.loads((base/"config.json").read_text())["analysis_generator_config"]
        tab=pd.read_csv(base/"truth"/"analysis_parent_truth.csv")
        z=tab.redshift.to_numpy(float);zmin,zmax=map(float,cfg["redshift_domain"])
        host=1.+1.5*(z-zmin)/(zmax-zmin)
        sigma=float(cfg["sigma_mpc"]);threshold=float(cfg["detection_threshold_mpc"])
        parents.append((z,host,sigma,threshold))
        for lo,up in supports:
            hgrid=np.linspace(lo,up,int(round((up-lo)/a.grid_spacing))+1)
            means=C_KM_S*z[None,:]/hgrid[:,None]
            logw=np.log(host)-logsumexp(np.log(host))
            logdet=logsumexp(log_ndtr((means-threshold)/sigma)+logw[None,:],axis=1)
            cache[(rep,up)]=(hgrid,means,logw,logdet,np.log(sigma*np.sqrt(2*np.pi)))
    rows=[]
    for h0 in a.h0_values:
        for rep,(z,host,sigma,threshold) in enumerate(parents):
            rng=np.random.default_rng(a.seed+rep*100000+int(h0)*100)
            for sim in range(a.replicates_per_parent):
                d20=draw_detected_distances(rng,z,host,h0,sigma,threshold,20)
                for n_events in a.events:
                    for lo,up in supports:
                        q,mass=posterior(d20[:n_events],cache[(rep,up)])
                        rows.append({"h0_true":h0,"parent_replicate":rep,"event_replicate":sim,
                          "n_events":n_events,"prior_lower":lo,"prior_upper":up,
                          "posterior_median":float(q[3]),"median_bias":float(q[3]-h0),
                          "q025":float(q[0]),"q05":float(q[1]),"q16":float(q[2]),
                          "q84":float(q[4]),"q95":float(q[5]),"q975":float(q[6]),
                          "covered68":int(q[2]<=h0<=q[4]),"covered90":int(q[1]<=h0<=q[5]),
                          "covered95":int(q[0]<=h0<=q[6]),"width68":float(q[4]-q[2]),
                          "posterior_mass_above_300":mass,"seed":a.seed+rep*100000+int(h0)*100})
    df=pd.DataFrame(rows);df.to_csv(out/"event_count_prior_support_replicates.csv",index=False)
    summary=df.groupby(["h0_true","n_events","prior_upper"]).agg(
      n=("median_bias","size"),mean_bias=("median_bias","mean"),
      rmse=("median_bias",lambda x:float(np.sqrt(np.mean(x**2)))),
      coverage68=("covered68","mean"),coverage90=("covered90","mean"),coverage95=("covered95","mean"),
      mean_posterior_mass_above_300=("posterior_mass_above_300","mean"),
      median_posterior_mass_above_300=("posterior_mass_above_300","median"),
      mean_width68=("width68","mean")).reset_index()
    summary.to_csv(out/"event_count_prior_support_summary.csv",index=False)
    parent=df.groupby(["h0_true","n_events","prior_upper","parent_replicate"]).agg(
      n=("median_bias","size"),mean_bias=("median_bias","mean"),
      coverage68=("covered68","mean"),coverage90=("covered90","mean"),coverage95=("covered95","mean"),
      mean_mass_above_300=("posterior_mass_above_300","mean")).reset_index()
    parent.to_csv(out/"event_count_prior_support_parent_summary.csv",index=False)
    design={"status":"COMPLETED","h0_values":a.h0_values,"events":a.events,
      "parents":a.parents,"replicates_per_parent":a.replicates_per_parent,
      "total_event_datasets":a.parents*a.replicates_per_parent*len(a.h0_values),
      "posterior_fits":len(df),"prior_supports":[list(x) for x in supports],
      "grid_spacing":a.grid_spacing,"seed":a.seed,
      "interpretation":"Exploratory nested event-count/prior-support sensitivity; not a powered final calibration study."}
    (out/"event_count_prior_support_design.json").write_text(json.dumps(design,indent=2,sort_keys=True))
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(hashes,indent=2,sort_keys=True))
    print(summary.to_string(index=False));print(json.dumps(design,indent=2))
if __name__=="__main__":main()
