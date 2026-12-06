#!/usr/bin/env python3
"""Prior/grid/bin sensitivity for the synthetic Paper 3 Lambda-completeness benchmark.

Paired synthetic datasets are analysed under five prespecified finite-grid and
binning configurations. Both catalogue-only and catalogue+dark-siren posteriors
are retained. This is a sensitivity audit, not real-data inference.
"""
from __future__ import annotations
import argparse, hashlib, importlib.util, json, platform, time
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
SPEC=importlib.util.spec_from_file_location("comparison",HERE/"run_paper3_lambda_completeness_comparison.py")
CMP=importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(CMP)

CONFIGS={
 "baseline": {"lambda":[450.,2200.,31],"completeness":[.15,.95,31],"bins":8},
 "wide_prior": {"lambda":[200.,3000.,41],"completeness":[.05,.99,41],"bins":8},
 "narrow_prior": {"lambda":[700.,1800.,31],"completeness":[.30,.80,31],"bins":8},
 "coarse_bins": {"lambda":[450.,2200.,31],"completeness":[.15,.95,31],"bins":4},
 "fine_bins": {"lambda":[450.,2200.,31],"completeness":[.15,.95,31],"bins":16},
}

def configure(cfg):
    CMP.LAMBDA_GRID=np.linspace(*cfg["lambda"])
    CMP.C_GRID=np.linspace(*cfg["completeness"])
    CMP.N_BINS=cfg["bins"]

def run(replicates,seed,out):
    out.mkdir(parents=True,exist_ok=True)
    t0=time.time(); rows=[]; grids=[]; galaxies=[]; events=[]
    for r in range(replicates):
        d=CMP.BASE.simulate_constant(seed+10007*r)
        host_counts=np.bincount(d["host_idx"],minlength=d["n_parent"])
        for name,cfg in CONFIGS.items():
            configure(cfg)
            posts,fits=CMP.fit_comparison(d)
            for arm,fit in fits.items():
                row={"replicate":r,"seed":d["seed"],"configuration":name,
                     "arm":arm,"n_parent":d["n_parent"],"n_observed":len(d["z_obs"]),
                     **fit}
                rows.append(row)
            for i,lam in enumerate(CMP.LAMBDA_GRID):
                for j,c in enumerate(CMP.C_GRID):
                    grids.append([r,d["seed"],name,float(lam),float(c),
                        float(posts["catalogue_only"][i,j]),
                        float(posts["catalogue_plus_dark_sirens"][i,j])])
        for gid,z in enumerate(d["z_parent"]):
            galaxies.append([r,d["seed"],gid,float(z),int(d["observed"][gid]),int(host_counts[gid])])
        for eid,gid in enumerate(d["host_idx"]):
            events.append([r,d["seed"],eid,int(gid),int(d["observed"][gid]),
                float(d["z_host"][eid]),float(d["d_true"][eid]),float(d["d_obs"][eid]),
                float(d["sigma"][eid]),CMP.H0_TRUE])
        if (r+1)%5==0 or r+1==replicates:
            print(f"completed paired dataset {r+1}/{replicates}",flush=True)
    df=pd.DataFrame(rows)
    df.to_csv(out/"lambda_completeness_sensitivity_replicates.csv",index=False)
    pd.DataFrame(grids,columns=["replicate","seed","configuration","lambda","completeness",
       "catalogue_only_posterior_mass","joint_posterior_mass"]).to_csv(
       out/"lambda_completeness_sensitivity_posterior_grids.csv.gz",index=False,compression="gzip")
    pd.DataFrame(galaxies,columns=["replicate","seed","galaxy_id","redshift","catalogued",
       "host_event_count"]).to_csv(out/"lambda_completeness_sensitivity_galaxies.csv.gz",
       index=False,compression="gzip")
    pd.DataFrame(events,columns=["replicate","seed","event_id","host_galaxy_id","host_catalogued",
       "host_redshift","true_distance_mpc","observed_distance_mpc","distance_sigma_mpc",
       "true_H0"]).to_csv(out/"lambda_completeness_sensitivity_events.csv",index=False)
    metrics={}
    for (cfg,arm),g in df.groupby(["configuration","arm"],sort=False):
        metrics.setdefault(cfg,{})[arm]={}
        for param,true in (("lambda",CMP.LAMBDA_TRUE),("completeness",CMP.C_TRUE)):
            med=g[f"{param}_median"].to_numpy()
            lo=g[f"{param}_lo68"].to_numpy(); hi=g[f"{param}_hi68"].to_numpy()
            metrics[cfg][arm][param]={
              "bias":float(np.mean(med-true)),
              "rmse":float(np.sqrt(np.mean((med-true)**2))),
              "coverage68":float(np.mean((lo<=true)&(true<=hi))),
              "mean_width68":float(np.mean(hi-lo))}
        metrics[cfg][arm]["mean_posterior_correlation"]=float(g.posterior_correlation_lambda_c.mean())
        metrics[cfg][arm]["median_boundary_mass"]=float(g.posterior_boundary_mass.median())
    summary={"status":"completed_prior_grid_binning_sensitivity",
      "replicates":replicates,"seed":seed,
      "truth":{"lambda":CMP.LAMBDA_TRUE,"completeness":CMP.C_TRUE,
               "H0_fixed":CMP.H0_TRUE,"n_events":CMP.N_EVENTS},
      "configurations":CONFIGS,"metrics":metrics,
      "limitations":["Synthetic redshift-only parent PPP.",
        "H0 fixed at truth; uniform host probability; no sky positions, marks, clustering or detector selection.",
        "Uniform finite-grid priors and binned catalogue likelihood.",
        "Finite pilot replicate count; sensitivity results are conditional on this simulator."]}
    summary["runtime_seconds"]=time.time()-t0
    (out/"lambda_completeness_sensitivity_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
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
    ap.add_argument("--replicates",type=int,default=20)
    ap.add_argument("--seed",type=int,default=20261211)
    ap.add_argument("--output",type=Path,default=Path("artifacts/paper3_lambda_completeness_sensitivity_20261211"))
    a=ap.parse_args()
    if a.replicates<1: raise SystemExit("--replicates must be positive")
    run(a.replicates,a.seed,a.output)
if __name__=="__main__": main()
