#!/usr/bin/env python3
"""Paper 1: analytic H0->infinity limit of the selection-normalized likelihood.

Generates nested 4/10/20-event samples and compares the finite-grid profile
likelihood with its exact high-H0 asymptote. This is an identifiability audit
for the existing finite-parent oracle, not an IPW or missing-host model.
"""
from __future__ import annotations
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp,log_ndtr
from run_paper1_parent_oracle_reconciliation import C_KM_S,draw_detected_distances

def loglike_profile(distances,cache,sigma,chunk_size=4):
    hgrid,means,logw,logdet,logconst=cache
    lognum=np.zeros(len(hgrid))
    for start in range(0,len(distances),chunk_size):
        ds=np.asarray(distances[start:start+chunk_size])
        lp=-0.5*((ds[:,None,None]-means[None,:,:])/sigma)**2-logconst+logw[None,None,:]
        mx=np.max(lp,axis=2)
        lognum+=np.sum(mx+np.log(np.sum(np.exp(lp-mx[:,:,None]),axis=2)),axis=0)
    return lognum-len(distances)*logdet

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("artifact_root",type=Path)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--h0-values",type=float,nargs="+",default=[70.,230.,290.])
    ap.add_argument("--events",type=int,nargs="+",default=[4,10,20])
    ap.add_argument("--parents",type=int,default=10)
    ap.add_argument("--replicates-per-parent",type=int,default=5)
    ap.add_argument("--seed",type=int,default=2026120900)
    ap.add_argument("--h0-min",type=float,default=20.)
    ap.add_argument("--h0-max",type=float,default=1000.)
    ap.add_argument("--grid-spacing",type=float,default=.5)
    a=ap.parse_args()
    if sorted(a.events)!=[4,10,20]: raise ValueError("expected nested event counts 4, 10, 20")
    root=a.artifact_root;manifest=json.loads((root/"manifest.json").read_text())
    bad=[n for n,h in manifest.items() if not (root/n).is_file() or hashlib.sha256((root/n).read_bytes()).hexdigest()!=h]
    if bad: raise AssertionError(f"source artifact manifest mismatch: {bad[:10]}")
    out=a.output_dir;out.mkdir(parents=True,exist_ok=True)
    hgrid=np.linspace(a.h0_min,a.h0_max,int(round((a.h0_max-a.h0_min)/a.grid_spacing))+1)
    parents=[];caches=[]
    for rep in range(a.parents):
        base=root/"replicates"/f"gp0_n100_r{rep:03d}"
        cfg=json.loads((base/"config.json").read_text())["analysis_generator_config"]
        tab=pd.read_csv(base/"truth"/"analysis_parent_truth.csv")
        z=tab.redshift.to_numpy(float);zmin,zmax=map(float,cfg["redshift_domain"])
        host=1.+1.5*(z-zmin)/(zmax-zmin)
        sigma=float(cfg["sigma_mpc"]);threshold=float(cfg["detection_threshold_mpc"])
        logw=np.log(host)-logsumexp(np.log(host))
        means=C_KM_S*z[None,:]/hgrid[:,None]
        logdet=logsumexp(log_ndtr((means-threshold)/sigma)+logw[None,:],axis=1)
        caches.append((hgrid,means,logw,logdet,np.log(sigma*np.sqrt(2*np.pi))))
        parents.append((z,host,sigma,threshold))
    rows=[]
    for h0 in a.h0_values:
        for rep,(z,host,sigma,threshold) in enumerate(parents):
            rng=np.random.default_rng(a.seed+rep*100000+int(h0)*100)
            d20=draw_detected_distances(rng,z,host,h0,sigma,threshold,20)
            for sim in range(a.replicates_per_parent):
                # Regenerate with the same replicate-specific stream for deterministic independent event sets.
                if sim:
                    d20=draw_detected_distances(rng,z,host,h0,sigma,threshold,20)
                for n_events in a.events:
                    d=d20[:n_events]
                    ll=loglike_profile(d,caches[rep],sigma)
                    inf_ll=float(np.sum(-.5*(d/sigma)**2-np.log(sigma*np.sqrt(2*np.pi)))-len(d)*log_ndtr(-threshold/sigma))
                    imax=int(np.argmax(ll))
                    row={"h0_true":h0,"parent_replicate":rep,"event_replicate":sim,"n_events":n_events,
                      "h0_at_grid_max":float(hgrid[imax]),"logL_max":float(ll[imax]),
                      "logL_infinity":inf_ll,"delta_max_minus_infinity":float(ll[imax]-inf_ll),
                      "delta_h0max_minus_infinity":float(np.interp(a.h0_max,hgrid,ll)-inf_ll),
                      "delta_h0max_minus_h0_300":float(np.interp(a.h0_max,hgrid,ll)-np.interp(300.,hgrid,ll))}
                    for val in [70.,150.,230.,290.,300.,500.,1000.]:
                        if a.h0_min<=val<=a.h0_max: row[f"logL_{int(val)}"]=float(np.interp(val,hgrid,ll))
                    rows.append(row)
    df=pd.DataFrame(rows);df.to_csv(out/"likelihood_asymptote_replicates.csv",index=False)
    summary=df.groupby(["h0_true","n_events"]).agg(
      n=("delta_max_minus_infinity","size"),mean_h0_at_grid_max=("h0_at_grid_max","mean"),
      mean_delta_max_minus_infinity=("delta_max_minus_infinity","mean"),
      median_delta_max_minus_infinity=("delta_max_minus_infinity","median"),
      mean_delta_h0max_minus_infinity=("delta_h0max_minus_infinity","mean"),
      mean_delta_h0max_minus_h0_300=("delta_h0max_minus_h0_300","mean")).reset_index()
    summary.to_csv(out/"likelihood_asymptote_summary.csv",index=False)
    parent=df.groupby(["h0_true","n_events","parent_replicate"]).agg(
      n=("delta_max_minus_infinity","size"),mean_h0_at_grid_max=("h0_at_grid_max","mean"),
      mean_delta_max_minus_infinity=("delta_max_minus_infinity","mean"),
      mean_delta_h0max_minus_infinity=("delta_h0max_minus_infinity","mean")).reset_index()
    parent.to_csv(out/"likelihood_asymptote_parent_summary.csv",index=False)
    design={"status":"COMPLETED","h0_values":a.h0_values,"events":a.events,"parents":a.parents,
      "replicates_per_parent":a.replicates_per_parent,"total_event_datasets":a.parents*a.replicates_per_parent*len(a.h0_values),
      "posterior_profile_fits":len(df),"h0_grid":[a.h0_min,a.h0_max],"grid_spacing":a.grid_spacing,
      "exact_limit":"As H0->infinity, mu_i=c*z_i/H0->0, so log L_inf=sum_j log Normal(d_j;0,sigma^2)-J*log Phi(-threshold/sigma), because host weights sum to one.",
      "interpretation":"Analytic likelihood-tail/identifiability audit; synthetic finite-parent model only."}
    (out/"likelihood_asymptote_design.json").write_text(json.dumps(design,indent=2,sort_keys=True))
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(hashes,indent=2,sort_keys=True))
    print(summary.to_string(index=False));print(json.dumps(design,indent=2))
if __name__=="__main__":main()
