#!/usr/bin/env python3
"""Same-parent full-parent oracle repeated-sampling follow-up for Paper 1.

Reuses the 100 analysis-parent RNG seeds from the 2026-11-19 fixed-truth
campaign, but generates 20 new independent detected-event sets per parent.
This is not a replay of the original event draws. It tests whether the
single-draw-per-parent 100-replicate coverage result is a Monte Carlo outlier.
"""
from __future__ import annotations
import argparse, hashlib, json, math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.special import logsumexp, ndtr, ndtri, log_ndtr
from scipy.stats import norm

C_KM_S=299792.458

def seed_for(master:int,replicate:int,stream:int)->int:
    return int(np.random.SeedSequence([master,replicate,stream]).generate_state(1,dtype=np.uint32)[0])

def parent_sample(seed:int,n_parent:int,z_min:float,z_max:float)->np.ndarray:
    rng=np.random.default_rng(seed)
    grid=np.linspace(z_min,z_max,20001)
    intensity=1+2.2*np.exp(-.5*((grid-.105)/.025)**2)+1.6*np.exp(-.5*((grid-.275)/.040)**2)
    increments=.5*(intensity[1:]+intensity[:-1])*np.diff(grid)
    cdf=np.r_[0,np.cumsum(increments)]; cdf/=cdf[-1]
    z=np.interp(rng.random(n_parent),cdf,grid)
    # Consume the catalogue-retention stream exactly as the parent generator does.
    pcat=.10+.90/(1+np.exp((z-.22)/.05))
    _=rng.random(n_parent)<pcat
    return z

def draw_detected(rng:np.random.Generator,z:np.ndarray,events:int,h0:float,
                  sigma:float,threshold:float,z_min:float,z_max:float)->tuple[np.ndarray,np.ndarray]:
    base=1+1.5*(z-z_min)/(z_max-z_min)
    mu=C_KM_S*z/h0
    pdet=ndtr((mu-threshold)/sigma)
    host_p=base*pdet; host_p/=host_p.sum()
    ids=rng.choice(len(z),size=events,replace=True,p=host_p)
    selected_mu=mu[ids]
    lower=ndtr((threshold-selected_mu)/sigma)
    u=lower+rng.random(events)*(1-lower)
    return selected_mu+sigma*ndtri(u),ids

def posterior_quantiles(z:np.ndarray,distances:np.ndarray,grid:np.ndarray,
                        h0:float,sigma:float,threshold:float,
                        z_min:float,z_max:float)->np.ndarray:
    base=1+1.5*(z-z_min)/(z_max-z_min)
    logw=np.log(base)-logsumexp(np.log(base))
    means=C_KM_S*z[None,:]/grid[:,None]
    log_beta=logsumexp(log_ndtr((means-threshold)/sigma)+logw[None,:],axis=1)
    log_num=np.zeros(grid.size)
    for d in distances:
        logpdf=-.5*((d-means)/sigma)**2-math.log(sigma*math.sqrt(2*math.pi))
        log_num+=logsumexp(logpdf+logw[None,:],axis=1)
    loglike=log_num-len(distances)*log_beta
    density=np.exp(loglike-np.max(loglike)); density/=trapezoid(density,grid)
    cdf=np.r_[0,np.cumsum(.5*(density[1:]+density[:-1])*np.diff(grid))]
    cdf/=cdf[-1]
    return np.interp([.16,.50,.84,.05,.95,.025,.975],cdf,grid)

def cluster_bootstrap(df:pd.DataFrame,column:str,B:int,seed:int)->list[float]:
    rng=np.random.default_rng(seed)
    groups=[g[column].to_numpy(float) for _,g in df.groupby("parent_replicate")]
    values=np.empty(B)
    for b in range(B):
        indices=rng.integers(0,len(groups),len(groups))
        values[b]=np.concatenate([groups[i] for i in indices]).mean()
    return list(map(float,np.quantile(values,[.025,.5,.975])))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--output-dir",type=Path,required=True)
    p.add_argument("--parents",type=int,default=100)
    p.add_argument("--parent-size",type=int,default=1200)
    p.add_argument("--events-per-parent",type=int,default=20)
    p.add_argument("--events-per-set",type=int,default=4)
    p.add_argument("--master-seed",type=int,default=2026111927)
    p.add_argument("--event-seed-base",type=int,default=8810000)
    p.add_argument("--h0-true",type=float,default=70.0)
    p.add_argument("--sigma-mpc",type=float,default=140.0)
    p.add_argument("--threshold-mpc",type=float,default=250.0)
    p.add_argument("--z-min",type=float,default=.01)
    p.add_argument("--z-max",type=float,default=.40)
    p.add_argument("--grid-points",type=int,default=281)
    p.add_argument("--grid-min",type=float,default=20.0)
    p.add_argument("--grid-max",type=float,default=300.0)
    p.add_argument("--bootstrap-reps",type=int,default=20000)
    a=p.parse_args()
    if a.parents<2 or a.events_per_parent<1 or a.parent_size<100 or a.grid_points<21:
        p.error("invalid replication dimensions")
    out=a.output_dir; out.mkdir(parents=True,exist_ok=True)
    grid=np.linspace(a.grid_min,a.grid_max,a.grid_points)
    rows=[]; event_rows=[]; parent_rows=[]
    for rep in range(a.parents):
        z=parent_sample(seed_for(a.master_seed,rep,0),a.parent_size,a.z_min,a.z_max)
        base_weights=1+1.5*(z-a.z_min)/(a.z_max-a.z_min)
        parent_rows.extend({"parent_replicate":rep,"galaxy_index":i,"redshift":float(zz),"base_host_weight":float(base_weights[i])} for i,zz in enumerate(z))
        rng=np.random.default_rng(a.event_seed_base+rep*a.events_per_parent)
        for j in range(a.events_per_parent):
            ds,host_ids=draw_detected(rng,z,a.events_per_set,a.h0_true,a.sigma_mpc,
                             a.threshold_mpc,a.z_min,a.z_max)
            for event_index,(distance,host_id) in enumerate(zip(ds,host_ids)):
                event_rows.append({"parent_replicate":rep,"event_replicate":j,"event_index":event_index,
                    "distance_mpc":float(distance),"latent_host_index":int(host_id),
                    "latent_host_redshift":float(z[host_id])})
            q=posterior_quantiles(z,ds,grid,a.h0_true,a.sigma_mpc,
                                  a.threshold_mpc,a.z_min,a.z_max)
            rows.append({"parent_replicate":rep,"event_replicate":j,
                "median_bias":float(q[1]-a.h0_true),
                "covered68":int(q[0]<=a.h0_true<=q[2]),
                "covered90":int(q[3]<=a.h0_true<=q[4]),
                "covered95":int(q[5]<=a.h0_true<=q[6]),
                "width68":float(q[2]-q[0]),
                "q16":float(q[0]),"median":float(q[1]),"q84":float(q[2]),
                "q05":float(q[3]),"q95":float(q[4]),"q025":float(q[5]),"q975":float(q[6])})
    df=pd.DataFrame(rows).sort_values(["parent_replicate","event_replicate"])
    df.to_csv(out/"replicates.csv",index=False,float_format="%.10g")
    pd.DataFrame(parent_rows).to_csv(out/"parent_population.csv",index=False,float_format="%.10g")
    pd.DataFrame(event_rows).to_csv(out/"event_observations.csv",index=False,float_format="%.10g")
    parent=df.groupby("parent_replicate").agg(
        n=("median_bias","size"),mean_median_bias=("median_bias","mean"),
        rmse=("median_bias",lambda x:float(np.sqrt(np.mean(np.asarray(x)**2)))),
        coverage68=("covered68","mean"),coverage90=("covered90","mean"),
        coverage95=("covered95","mean"),mean_width68=("width68","mean")).reset_index()
    parent.to_csv(out/"parent_summary.csv",index=False,float_format="%.10g")
    summary={"status":"DIAGNOSTIC_COMPLETE","design":"same parent RNG seeds as original fixed-truth campaign; new independent event draws",
        "parent_seed_master":a.master_seed,"parent_seed_stream":0,
        "parent_populations":a.parents,"parent_size":a.parent_size,
        "event_sets_per_parent":a.events_per_parent,"total_event_sets":len(df),
        "events_per_set":a.events_per_set,"h0_true":a.h0_true,
        "sigma_mpc":a.sigma_mpc,"threshold_mpc":a.threshold_mpc,
        "grid_points":a.grid_points,"grid_min":a.grid_min,"grid_max":a.grid_max,
        "mean_median_bias":float(df.median_bias.mean()),
        "rmse":float(np.sqrt(np.mean(df.median_bias.to_numpy()**2))),
        "mean_width68":float(df.width68.mean()),
        "coverage68":float(df.covered68.mean()),"coverage90":float(df.covered90.mean()),
        "coverage95":float(df.covered95.mean()),"bootstrap_reps":a.bootstrap_reps,
        "bias_parent_cluster_bootstrap_95":cluster_bootstrap(df,"median_bias",a.bootstrap_reps,20261215),
        "coverage68_parent_cluster_bootstrap_95":cluster_bootstrap(df,"covered68",a.bootstrap_reps,20261216),
        "coverage90_parent_cluster_bootstrap_95":cluster_bootstrap(df,"covered90",a.bootstrap_reps,20261217),
        "coverage95_parent_cluster_bootstrap_95":cluster_bootstrap(df,"covered95",a.bootstrap_reps,20261218),
        "interpretation":"Fixed-truth repeated-sampling diagnostic, not SBC. The event streams are newly generated, not a replay of the original campaign event samples."}
    (out/"summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    manifest={str(x.relative_to(out)):hashlib.sha256(x.read_bytes()).hexdigest()
        for x in sorted(out.rglob("*")) if x.is_file() and x.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n")
    print(json.dumps(summary,indent=2))
if __name__=="__main__": main()
