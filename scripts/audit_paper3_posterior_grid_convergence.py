#!/usr/bin/env python3
"""Posterior-grid convergence audit for the Paper 3 shared-PPP pilot.

Runs the same deterministic synthetic dataset at nested grid resolutions and
compares H0 marginal summaries and interpolated marginal densities. This is a
numerical-resolution diagnostic, not evidence of model correctness.
"""
from __future__ import annotations
import argparse, hashlib, json, platform, time
from pathlib import Path
import numpy as np
import scipy
import pandas as pd
import run_paper3_exact_shared_latent_ppp as model

def density_on_common_grid(prob, n):
    x=np.linspace(55.0,85.0,len(prob))
    target=np.linspace(55.0,85.0,n)
    y=np.interp(target,x,np.asarray(prob,dtype=float))
    area=np.trapezoid(y,target)
    return target, y/area if area>0 else y

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--seed",type=int,default=20261206)
    p.add_argument("--output",type=Path,default=Path("artifacts/paper3_grid_convergence_20261206"))
    p.add_argument("--levels",default="13,7,7,180;25,13,13,240;41,21,21,320",
                   help="semicolon-separated nH,nAlpha,nBeta,nZ grid levels")
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    data=model.simulate(a.seed)
    levels=[]
    for item in a.levels.split(";"):
        nh,na,nb,nz=map(int,item.split(","))
        t=time.time()
        fit=model.posterior_for_dataset(data,n_h=nh,n_a=na,n_b=nb,n_z=nz)
        arm=fit["exact_shared_latent"]
        levels.append({"grid":{"n_h0":nh,"n_alpha":na,"n_beta":nb,"n_z":nz},
          "median":arm["median"],"lo68":arm["lo68"],"hi68":arm["hi68"],
          "lo95":arm["lo95"],"hi95":arm["hi95"],
          "posterior_h0":arm["posterior"],
          "h0_boundary_mass":float(arm["posterior"][0]+arm["posterior"][-1]),
          "runtime_seconds":time.time()-t})
        print("completed",levels[-1]["grid"],flush=True)
    ref=levels[-1]
    xref,pref=density_on_common_grid(ref["posterior_h0"],301)
    for row in levels:
        x,q=density_on_common_grid(row["posterior_h0"],301)
        row["density_l1_to_finest"]=float(np.trapezoid(np.abs(q-pref),x))
        row["median_difference_to_finest"]=float(row["median"]-ref["median"])
        row["lo68_difference_to_finest"]=float(row["lo68"]-ref["lo68"])
        row["hi68_difference_to_finest"]=float(row["hi68"]-ref["hi68"])
        row.pop("posterior_h0")
    result={"status":"completed_grid_resolution_diagnostic",
      "seed":a.seed,"true_H0":model.H0_TRUE,"n_observed":len(data["z_obs"]),
      "n_parent":data["n_parent"],"levels":levels,
      "interpretation":"Finest grid is a numerical reference, not ground truth. "
        "Check stabilization of quantiles, density L1 distance, and boundary mass.",
      "limitations":["One synthetic realization only.",
        "Grid ranges remain fixed at H0=[55,85], alpha=[-0.2,1.8], beta=[-2.8,0.2].",
        "No model-misspecification or astrophysical realism is tested."],
      "software":{"python":platform.python_version(),"numpy":np.__version__,
                  "pandas":pd.__version__,"scipy":scipy.__version__},
      "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    path=a.output/"paper3_grid_convergence.json"
    path.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))
if __name__=="__main__": main()
