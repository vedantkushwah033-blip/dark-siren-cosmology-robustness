#!/usr/bin/env python3
"""Synthetic identifiability experiment for parent PPP rate Lambda and constant completeness c.

The catalogue likelihood constrains Lambda*c. The shared-PPP GW likelihood may
add information about Lambda*(1-c) through the latent missing population.
H0 is held fixed at its generating value to isolate this two-parameter question.
This is a redshift-only synthetic benchmark, not an analysis of real GW data.
"""
from __future__ import annotations
import argparse, csv, hashlib, importlib.util, json, math, platform, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit, logsumexp

HERE=Path(__file__).resolve().parent
SPEC=importlib.util.spec_from_file_location("paper3_core", HERE/"run_paper3_exact_shared_latent_ppp.py")
CORE=importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(CORE)

LAMBDA_TRUE=1200.0
C_TRUE=0.55
H0_TRUE=70.0
N_EVENTS=4
LAMBDA_GRID=np.linspace(450.0,2200.0,31)
C_GRID=np.linspace(0.15,0.95,31)
ZQ=np.linspace(CORE.Z_MIN,CORE.Z_MAX,120,endpoint=False)+(CORE.Z_MAX-CORE.Z_MIN)/240
N_BINS=8

def simulate_constant(seed:int):
    rng=np.random.default_rng(seed)
    n=int(rng.poisson(LAMBDA_TRUE))
    u=rng.uniform(size=n)
    z=(CORE.Z_MIN**3+u*(CORE.Z_MAX**3-CORE.Z_MIN**3))**(1/3)
    observed=rng.uniform(size=n)<C_TRUE
    hosts=rng.integers(0,n,size=N_EVENTS)
    zh=z[hosts]
    dtrue=CORE.distance_base(zh)*70/H0_TRUE
    sigma=np.maximum(15.0,0.06*dtrue)
    dobs=rng.normal(dtrue,sigma)
    return {"seed":seed,"z_parent":z,"observed":observed,"z_obs":z[observed],
            "z_miss":z[~observed],"host_idx":hosts,"z_host":zh,
            "d_true":dtrue,"d_obs":dobs,"sigma":sigma,"n_parent":n}

def weighted_quantile(grid,weights,q):
    w=np.asarray(weights,dtype=float)
    w=w/w.sum()
    return float(np.interp(q,np.cumsum(w),np.asarray(grid,dtype=float)))

def fit_grid(data):
    # The exact PPP function recomputes C_r for every set partition. Cache each
    # coefficient within one (Lambda,c) cell; this changes no numerical result.
    original=CORE.coefficient_C
    logp=np.empty((len(LAMBDA_GRID),len(C_GRID)))
    try:
        for i,lam in enumerate(LAMBDA_GRID):
            for j,c in enumerate(C_GRID):
                alpha=float(math.log(c/(1-c)))
                cache={}
                def cached(mu,nobs,k,r,n_tail=100):
                    key=(round(float(mu),12),int(nobs),int(k),int(r),int(n_tail))
                    if key not in cache:
                        cache[key]=original(mu,nobs,k,r,n_tail)
                    return cache[key]
                CORE.coefficient_C=cached
                lc=CORE.catalogue_loglik(data["z_obs"],alpha,0.0,lam=lam,bins=N_BINS)
                le=CORE.exact_shared_ppp_likelihood(data["d_obs"],data["sigma"],
                    data["z_obs"],H0_TRUE,alpha,0.0,ZQ,lam=lam)
                logp[i,j]=lc+math.log(max(le,1e-300))
    finally:
        CORE.coefficient_C=original
    logp-=logsumexp(logp)
    post=np.exp(logp)
    pl=post.sum(axis=1); pc=post.sum(axis=0)
    lm=float(np.sum(post*LAMBDA_GRID[:,None]))
    cm=float(np.sum(post*C_GRID[None,:]))
    cov=float(np.sum(post*(LAMBDA_GRID[:,None]-lm)*(C_GRID[None,:]-cm)))
    vl=float(np.sum(pl*(LAMBDA_GRID-lm)**2))
    vc=float(np.sum(pc*(C_GRID-cm)**2))
    corr=cov/math.sqrt(max(vl*vc,1e-300))
    boundary=float(post[0,:].sum()+post[-1,:].sum()+post[:,0].sum()+post[:,-1].sum()-post[0,0]-post[0,-1]-post[-1,0]-post[-1,-1])
    return post, {
      "lambda_median":weighted_quantile(LAMBDA_GRID,pl,.5),
      "lambda_lo68":weighted_quantile(LAMBDA_GRID,pl,.16),
      "lambda_hi68":weighted_quantile(LAMBDA_GRID,pl,.84),
      "lambda_lo95":weighted_quantile(LAMBDA_GRID,pl,.025),
      "lambda_hi95":weighted_quantile(LAMBDA_GRID,pl,.975),
      "completeness_median":weighted_quantile(C_GRID,pc,.5),
      "completeness_lo68":weighted_quantile(C_GRID,pc,.16),
      "completeness_hi68":weighted_quantile(C_GRID,pc,.84),
      "completeness_lo95":weighted_quantile(C_GRID,pc,.025),
      "completeness_hi95":weighted_quantile(C_GRID,pc,.975),
      "posterior_correlation_lambda_c":float(corr),
      "posterior_boundary_mass":boundary,
      "posterior_mean_lambda":lm,"posterior_mean_completeness":cm,
      "posterior_mean_observed_intensity":float(np.sum(post*LAMBDA_GRID[:,None]*C_GRID[None,:])),
      "posterior_mean_missing_intensity":float(np.sum(post*LAMBDA_GRID[:,None]*(1-C_GRID[None,:])))
    }

def run(replicates,seed,out):
    out.mkdir(parents=True,exist_ok=True)
    t0=time.time(); summary=[]; posterior_rows=[]; galaxy_rows=[]; event_rows=[]
    for r in range(replicates):
        d=simulate_constant(seed+10007*r)
        post,fit=fit_grid(d)
        row={"replicate":r,"seed":d["seed"],"n_parent":d["n_parent"],
             "n_observed":len(d["z_obs"]),"n_missing":len(d["z_miss"]),**fit}
        summary.append(row)
        for i,lam in enumerate(LAMBDA_GRID):
            for j,c in enumerate(C_GRID):
                posterior_rows.append([r,lam,c,float(post[i,j])])
        host_counts=np.bincount(d["host_idx"],minlength=d["n_parent"])
        for gid,z in enumerate(d["z_parent"]):
            galaxy_rows.append([r,d["seed"],gid,float(z),int(d["observed"][gid]),int(host_counts[gid])])
        for eid,gid in enumerate(d["host_idx"]):
            event_rows.append([r,d["seed"],eid,int(gid),int(d["observed"][gid]),
              float(d["z_host"][eid]),float(d["d_true"][eid]),float(d["d_obs"][eid]),
              float(d["sigma"][eid]),H0_TRUE])
        if (r+1)%5==0 or r+1==replicates:
            print(f"completed {r+1}/{replicates}",flush=True)
    sdf=pd.DataFrame(summary)
    sdf.to_csv(out/"lambda_completeness_replicates.csv",index=False)
    pd.DataFrame(posterior_rows,columns=["replicate","lambda","completeness","posterior_mass"]).to_csv(
      out/"lambda_completeness_posterior_grids.csv.gz",index=False,compression="gzip")
    pd.DataFrame(galaxy_rows,columns=["replicate","seed","galaxy_id","redshift","catalogued","host_event_count"]).to_csv(
      out/"lambda_completeness_galaxies.csv.gz",index=False,compression="gzip")
    pd.DataFrame(event_rows,columns=["replicate","seed","event_id","host_galaxy_id","host_catalogued",
      "host_redshift","true_distance_mpc","observed_distance_mpc","distance_sigma_mpc","true_H0"]).to_csv(
      out/"lambda_completeness_events.csv",index=False)
    metrics={}
    for name,true,lo,hi in [
      ("lambda",LAMBDA_TRUE,"lambda_lo68","lambda_hi68"),
      ("completeness",C_TRUE,"completeness_lo68","completeness_hi68")]:
        med=sdf[f"{name}_median"].to_numpy()
        metrics[name]={"bias":float(np.mean(med-true)),
          "rmse":float(np.sqrt(np.mean((med-true)**2))),
          "coverage68":float(np.mean((sdf[lo]<=true)&(true<=sdf[hi])))}
    result={"status":"completed_synthetic_lambda_completeness_identifiability",
      "replicates":replicates,"seed":seed,"truth":{"lambda":LAMBDA_TRUE,
      "completeness":C_TRUE,"H0_fixed":H0_TRUE,"n_events":N_EVENTS},
      "grid":{"lambda":[float(LAMBDA_GRID[0]),float(LAMBDA_GRID[-1]),len(LAMBDA_GRID)],
      "completeness":[float(C_GRID[0]),float(C_GRID[-1]),len(C_GRID)]},
      "metrics":metrics,
      "mean_posterior_correlation":float(sdf.posterior_correlation_lambda_c.mean()),
      "median_posterior_boundary_mass":float(sdf.posterior_boundary_mass.median()),
      "mean_n_observed":float(sdf.n_observed.mean()),
      "runtime_seconds":time.time()-t0,
      "limitations":["Synthetic redshift-only parent PPP.",
      "H0 is fixed at truth to isolate Lambda-completeness identifiability.",
      "Uniform host probability; no sky positions, galaxy marks, clustering or detector selection.",
      "Uniform grid priors over the stated finite parameter ranges.",
      "Catalogue likelihood is binned; conclusions require bin/grid/prior sensitivity audits."]}
    (out/"lambda_completeness_summary.json").write_text(json.dumps(result,indent=2)+"\n")
    manifest={"files":{},"replicates":replicates,"seed":seed,
      "python":platform.python_version(),"numpy":np.__version__,"pandas":pd.__version__,
      "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    for p in sorted(out.iterdir()):
        if p.is_file() and p.name!="manifest.json":
            manifest["files"][p.name]={"bytes":p.stat().st_size,
              "sha256":hashlib.sha256(p.read_bytes()).hexdigest()}
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print(json.dumps(result,indent=2),flush=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--replicates",type=int,default=30)
    ap.add_argument("--seed",type=int,default=20261209)
    ap.add_argument("--output",type=Path,default=Path("artifacts/paper3_lambda_completeness_20261209"))
    a=ap.parse_args()
    if a.replicates<1: raise SystemExit("--replicates must be positive")
    run(a.replicates,a.seed,a.output)

if __name__=="__main__": main()
