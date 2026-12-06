#!/usr/bin/env python3
"""Exact replay of paired parent/GW event streams for a Paper 1 oracle audit."""
from __future__ import annotations
import argparse, hashlib, json, math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.special import logsumexp, ndtr, log_ndtr

C=299792.458

def seed_for(master,replicate,stream):
    return int(np.random.SeedSequence([master,replicate,stream]).generate_state(1,dtype=np.uint32)[0])

def generate_exact(seed,n_parent=1200,n_detected=4,z_min=.01,z_max=.40,
                   h0_true=70.,sigma=140.,threshold=250.):
    rng=np.random.default_rng(seed)
    grid=np.linspace(z_min,z_max,20001)
    intensity=1+2.2*np.exp(-.5*((grid-.105)/.025)**2)+1.6*np.exp(-.5*((grid-.275)/.040)**2)
    inc=np.r_[0,np.cumsum(.5*(intensity[1:]+intensity[:-1])*np.diff(grid))]
    inc/=inc[-1]
    z=np.interp(rng.random(n_parent),inc,grid)
    pcat=.10+.90/(1+np.exp((z-.22)/.05))
    _=rng.random(n_parent)<pcat
    base=1+1.5*(z-z_min)/(z_max-z_min)
    host_p=base/base.sum()
    accepted=[]; n_acc=0; attempts=0
    max_attempts=max(100000,n_detected*2000)
    while n_acc<n_detected and attempts<max_attempts:
        batch=min(max(1000,2*(n_detected-n_acc)),max_attempts-attempts)
        ids=rng.choice(n_parent,size=batch,replace=True,p=host_p)
        distances=rng.normal(C*z[ids]/h0_true,sigma)
        detected=distances>=threshold
        if np.any(detected):
            take=min(n_detected-n_acc,int(detected.sum()))
            accepted.extend(distances[detected][:take].tolist())
            n_acc+=take
        attempts+=batch
    if n_acc!=n_detected: raise RuntimeError("failed to regenerate fixed detected-event count")
    return z,np.asarray(accepted)

def quantiles(z,distances,hgrid,h0_true=70.,sigma=140.,threshold=250.,z_min=.01,z_max=.40):
    base=1+1.5*(z-z_min)/(z_max-z_min)
    logw=np.log(base)-logsumexp(np.log(base))
    means=C*z[None,:]/hgrid[:,None]
    logbeta=logsumexp(log_ndtr((means-threshold)/sigma)+logw[None,:],axis=1)
    lognum=np.zeros(hgrid.size)
    for d in distances:
        logpdf=-.5*((d-means)/sigma)**2-math.log(sigma*math.sqrt(2*math.pi))
        lognum+=logsumexp(logpdf+logw[None,:],axis=1)
    ll=lognum-len(distances)*logbeta
    density=np.exp(ll-ll.max()); density/=trapezoid(density,hgrid)
    cdf=np.r_[0,np.cumsum(.5*(density[1:]+density[:-1])*np.diff(hgrid))]
    cdf/=cdf[-1]
    return np.interp([.16,.50,.84,.05,.95,.025,.975],cdf,hgrid)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--output-dir",type=Path,required=True)
    p.add_argument("--replicates",type=int,default=100)
    p.add_argument("--master-seed",type=int,default=2026111927)
    p.add_argument("--n-parent",type=int,default=1200)
    p.add_argument("--n-detected",type=int,default=4)
    p.add_argument("--h0-true",type=float,default=70.)
    p.add_argument("--sigma-mpc",type=float,default=140.)
    p.add_argument("--threshold-mpc",type=float,default=250.)
    p.add_argument("--grid-min",type=float,default=20.)
    p.add_argument("--grid-max",type=float,default=300.)
    p.add_argument("--grid-points",type=int,default=281)
    p.add_argument("--refined-grid-points",type=int,default=561)
    a=p.parse_args(); out=a.output_dir; out.mkdir(parents=True,exist_ok=True)
    coarse=np.linspace(a.grid_min,a.grid_max,a.grid_points)
    fine=np.linspace(a.grid_min,a.grid_max,a.refined_grid_points)
    rows=[]; gridrows=[]; parent_rows=[]; event_rows=[]
    for rep in range(a.replicates):
        z,ds=generate_exact(seed_for(a.master_seed,rep,0),a.n_parent,a.n_detected,
            h0_true=a.h0_true,sigma=a.sigma_mpc,threshold=a.threshold_mpc)
        base_weights=1+1.5*(z-.01)/(.40-.01)
        parent_rows.extend({"parent_replicate":rep,"galaxy_index":i,"redshift":float(zz),"base_host_weight":float(base_weights[i])} for i,zz in enumerate(z))
        event_rows.extend({"parent_replicate":rep,"event_index":i,"distance_mpc":float(d)} for i,d in enumerate(ds))
        q1=quantiles(z,ds,coarse,a.h0_true,a.sigma_mpc,a.threshold_mpc)
        q2=quantiles(z,ds,fine,a.h0_true,a.sigma_mpc,a.threshold_mpc)
        rows.append({"replicate":rep,"median_bias":float(q1[1]-a.h0_true),
            "covered68":int(q1[0]<=a.h0_true<=q1[2]),
            "covered90":int(q1[3]<=a.h0_true<=q1[4]),
            "covered95":int(q1[5]<=a.h0_true<=q1[6]),
            "width68":float(q1[2]-q1[0]),
            **{f"{name}_281":float(v) for name,v in zip(["q16","median","q84","q05","q95","q025","q975"],q1)},
            **{f"{name}_561":float(v) for name,v in zip(["q16","median","q84","q05","q95","q025","q975"],q2)}})
        gridrows.append({"replicate":rep,"median_281":float(q1[1]),
                         "median_561":float(q2[1]),
                         "absolute_median_shift":float(abs(q1[1]-q2[1]))})
    df=pd.DataFrame(rows); df.to_csv(out/f"exact_original_{a.replicates}_replicates.csv",index=False,float_format="%.10g")
    if a.replicates==100:
        df.to_csv(out/"exact_original_100_replicates.csv",index=False,float_format="%.10g")
    gd=pd.DataFrame(gridrows); gd.to_csv(out/"grid_refinement.csv",index=False,float_format="%.10g")
    pd.DataFrame(parent_rows).to_csv(out/"parent_population.csv",index=False,float_format="%.10g")
    pd.DataFrame(event_rows).to_csv(out/"event_observations.csv",index=False,float_format="%.10g")
    summary={"status":"EXACT_REPLAY_COMPLETE","replicates":len(df),
        "master_seed":a.master_seed,"seed_stream":0,"n_parent":a.n_parent,
        "n_detected":a.n_detected,"h0_true":a.h0_true,"sigma_mpc":a.sigma_mpc,
        "threshold_mpc":a.threshold_mpc,"grid_points":a.grid_points,
        "refined_grid_points":a.refined_grid_points,
        "mean_median_bias":float(df.median_bias.mean()),
        "rmse":float(np.sqrt(np.mean(df.median_bias.to_numpy()**2))),
        "coverage68":float(df.covered68.mean()),"coverage90":float(df.covered90.mean()),
        "coverage95":float(df.covered95.mean()),
        "max_absolute_median_grid_shift":float(gd.absolute_median_shift.max()),
        "mean_absolute_median_grid_shift":float(gd.absolute_median_shift.mean()),
        "interpretation":"Regenerates the exact parent and detected-event random streams from the declared master-seed mapping for the requested replicate count; oracle posterior uses the full finite parent and declared selected likelihood."}
    (out/"summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    manifest={str(x.relative_to(out)):hashlib.sha256(x.read_bytes()).hexdigest()
        for x in sorted(out.rglob("*")) if x.is_file() and x.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n")
    print(json.dumps(summary,indent=2))
if __name__=="__main__": main()
