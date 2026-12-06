#!/usr/bin/env python3
"""Compare catalogue-only and catalogue+dark-siren information on (Lambda,c).

Synthetic redshift-only PPP benchmark. H0 is fixed at truth to isolate the
identifiability geometry. The joint arm adds the exact shared-missing-PPP GW
likelihood; the catalogue-only arm uses the observed catalogue likelihood only.
"""
from __future__ import annotations
import argparse, csv, hashlib, importlib.util, json, math, platform, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp

HERE=Path(__file__).resolve().parent
SPEC=importlib.util.spec_from_file_location("lambda_base",HERE/"run_paper3_lambda_completeness_identifiability.py")
BASE=importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(BASE)
CORE=BASE.CORE
LAMBDA_TRUE=BASE.LAMBDA_TRUE
C_TRUE=BASE.C_TRUE
H0_TRUE=BASE.H0_TRUE
N_EVENTS=BASE.N_EVENTS
LAMBDA_GRID=BASE.LAMBDA_GRID
C_GRID=BASE.C_GRID
ZQ=BASE.ZQ
N_BINS=BASE.N_BINS

def summarize(post):
    pl=post.sum(axis=1); pc=post.sum(axis=0)
    lm=float(np.sum(post*LAMBDA_GRID[:,None]))
    cm=float(np.sum(post*C_GRID[None,:]))
    cov=float(np.sum(post*(LAMBDA_GRID[:,None]-lm)*(C_GRID[None,:]-cm)))
    vl=float(np.sum(pl*(LAMBDA_GRID-lm)**2))
    vc=float(np.sum(pc*(C_GRID-cm)**2))
    corr=cov/math.sqrt(max(vl*vc,1e-300))
    boundary=float(post[0,:].sum()+post[-1,:].sum()+post[:,0].sum()+post[:,-1].sum()
      -post[0,0]-post[0,-1]-post[-1,0]-post[-1,-1])
    return {
      "lambda_median":BASE.weighted_quantile(LAMBDA_GRID,pl,.5),
      "lambda_lo68":BASE.weighted_quantile(LAMBDA_GRID,pl,.16),
      "lambda_hi68":BASE.weighted_quantile(LAMBDA_GRID,pl,.84),
      "lambda_lo95":BASE.weighted_quantile(LAMBDA_GRID,pl,.025),
      "lambda_hi95":BASE.weighted_quantile(LAMBDA_GRID,pl,.975),
      "completeness_median":BASE.weighted_quantile(C_GRID,pc,.5),
      "completeness_lo68":BASE.weighted_quantile(C_GRID,pc,.16),
      "completeness_hi68":BASE.weighted_quantile(C_GRID,pc,.84),
      "completeness_lo95":BASE.weighted_quantile(C_GRID,pc,.025),
      "completeness_hi95":BASE.weighted_quantile(C_GRID,pc,.975),
      "posterior_correlation_lambda_c":float(corr),
      "posterior_boundary_mass":boundary,
      "posterior_mean_lambda":lm,"posterior_mean_completeness":cm
    }

def fit_comparison(data):
    original=CORE.coefficient_C
    logcat=np.empty((len(LAMBDA_GRID),len(C_GRID)))
    logjoint=np.empty_like(logcat)
    try:
      for i,lam in enumerate(LAMBDA_GRID):
        for j,c in enumerate(C_GRID):
          alpha=float(math.log(c/(1-c)))
          cache={}
          def cached(mu,nobs,k,r,n_tail=100):
            key=(round(float(mu),12),int(nobs),int(k),int(r),int(n_tail))
            if key not in cache: cache[key]=original(mu,nobs,k,r,n_tail)
            return cache[key]
          CORE.coefficient_C=cached
          lc=CORE.catalogue_loglik(data["z_obs"],alpha,0.0,lam=lam,bins=N_BINS)
          le=CORE.exact_shared_ppp_likelihood(data["d_obs"],data["sigma"],data["z_obs"],
             H0_TRUE,alpha,0.0,ZQ,lam=lam)
          logcat[i,j]=lc
          logjoint[i,j]=lc+math.log(max(le,1e-300))
    finally:
      CORE.coefficient_C=original
    pc=np.exp(logcat-logsumexp(logcat))
    pj=np.exp(logjoint-logsumexp(logjoint))
    return {"catalogue_only":pc,"catalogue_plus_dark_sirens":pj}, {
      "catalogue_only":summarize(pc),
      "catalogue_plus_dark_sirens":summarize(pj)
    }

def run(replicates,seed,out):
    out.mkdir(parents=True,exist_ok=True)
    t0=time.time(); summaries=[]; posterior_rows=[]; galaxy_rows=[]; event_rows=[]
    for r in range(replicates):
      d=BASE.simulate_constant(seed+10007*r)
      posts,fit=fit_comparison(d)
      row={"replicate":r,"seed":d["seed"],"n_parent":d["n_parent"],
        "n_observed":len(d["z_obs"]),"n_missing":len(d["z_miss"])}
      for arm,vals in fit.items():
        for key,value in vals.items(): row[f"{arm}_{key}"]=value
      summaries.append(row)
      for i,lam in enumerate(LAMBDA_GRID):
        for j,c in enumerate(C_GRID):
          posterior_rows.append([r,lam,c,float(posts["catalogue_only"][i,j]),
            float(posts["catalogue_plus_dark_sirens"][i,j])])
      host_counts=np.bincount(d["host_idx"],minlength=d["n_parent"])
      for gid,z in enumerate(d["z_parent"]):
        galaxy_rows.append([r,d["seed"],gid,float(z),int(d["observed"][gid]),int(host_counts[gid])])
      for eid,gid in enumerate(d["host_idx"]):
        event_rows.append([r,d["seed"],eid,int(gid),int(d["observed"][gid]),
          float(d["z_host"][eid]),float(d["d_true"][eid]),float(d["d_obs"][eid]),
          float(d["sigma"][eid]),H0_TRUE])
      if (r+1)%10==0 or r+1==replicates: print(f"completed {r+1}/{replicates}",flush=True)
    df=pd.DataFrame(summaries)
    df.to_csv(out/"lambda_completeness_comparison_replicates.csv",index=False)
    pd.DataFrame(posterior_rows,columns=["replicate","lambda","completeness",
      "catalogue_only_posterior_mass","joint_posterior_mass"]).to_csv(
      out/"lambda_completeness_comparison_posterior_grids.csv.gz",index=False,compression="gzip")
    pd.DataFrame(galaxy_rows,columns=["replicate","seed","galaxy_id","redshift","catalogued",
      "host_event_count"]).to_csv(out/"lambda_completeness_comparison_galaxies.csv.gz",index=False,compression="gzip")
    pd.DataFrame(event_rows,columns=["replicate","seed","event_id","host_galaxy_id","host_catalogued",
      "host_redshift","true_distance_mpc","observed_distance_mpc","distance_sigma_mpc","true_H0"]).to_csv(
      out/"lambda_completeness_comparison_events.csv",index=False)
    metrics={}
    for arm in ("catalogue_only","catalogue_plus_dark_sirens"):
      metrics[arm]={}
      for name,true in (("lambda",LAMBDA_TRUE),("completeness",C_TRUE)):
        med=df[f"{arm}_{name}_median"].to_numpy()
        lo=df[f"{arm}_{name}_lo68"].to_numpy()
        hi=df[f"{arm}_{name}_hi68"].to_numpy()
        metrics[arm][name]={"bias":float(np.mean(med-true)),
          "rmse":float(np.sqrt(np.mean((med-true)**2))),
          "coverage68":float(np.mean((lo<=true)&(true<=hi))),
          "mean_width68":float(np.mean(hi-lo))}
    summary={"status":"completed_catalogue_only_vs_dark_siren_identifiability",
      "replicates":replicates,"seed":seed,"truth":{"lambda":LAMBDA_TRUE,
      "completeness":C_TRUE,"H0_fixed":H0_TRUE,"n_events":N_EVENTS},
      "grid":{"lambda":[float(LAMBDA_GRID[0]),float(LAMBDA_GRID[-1]),len(LAMBDA_GRID)],
      "completeness":[float(C_GRID[0]),float(C_GRID[-1]),len(C_GRID)]},
      "metrics":metrics,
      "mean_posterior_correlation":{
        arm:float(df[f"{arm}_posterior_correlation_lambda_c"].mean())
        for arm in ("catalogue_only","catalogue_plus_dark_sirens")},
      "median_posterior_boundary_mass":{
        arm:float(df[f"{arm}_posterior_boundary_mass"].median())
        for arm in ("catalogue_only","catalogue_plus_dark_sirens")},
      "mean_n_observed":float(df.n_observed.mean()),
      "runtime_seconds":time.time()-t0,
      "limitations":["Synthetic redshift-only parent PPP.",
        "H0 fixed at truth to isolate Lambda-completeness geometry.",
        "Uniform host probability; no sky positions, galaxy marks, clustering or detector selection.",
        "Uniform priors over finite Lambda and completeness grids.",
        "Binned catalogue likelihood; sensitivity to bin count, grid and prior bounds remains to be audited."]}
    (out/"lambda_completeness_comparison_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    manifest={"files":{},"replicates":replicates,"seed":seed,
      "python":platform.python_version(),"numpy":np.__version__,"pandas":pd.__version__,
      "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    for p in sorted(out.iterdir()):
      if p.is_file() and p.name!="manifest.json":
        manifest["files"][p.name]={"bytes":p.stat().st_size,
          "sha256":hashlib.sha256(p.read_bytes()).hexdigest()}
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print(json.dumps(summary,indent=2),flush=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--replicates",type=int,default=100)
    ap.add_argument("--seed",type=int,default=20261210)
    ap.add_argument("--output",type=Path,default=Path("artifacts/paper3_lambda_completeness_comparison_20261210"))
    a=ap.parse_args()
    if a.replicates<1: raise SystemExit("--replicates must be positive")
    run(a.replicates,a.seed,a.output)

if __name__=="__main__": main()
