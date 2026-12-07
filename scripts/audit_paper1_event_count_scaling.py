#!/usr/bin/env python3
"""Paper 1: paired event-count scaling of fixed-truth H0 calibration.

For each parent/H0/replicate, draw one maximum-length detected-event sample.
All event-count analyses use nested prefixes of that same sample, making the
comparison paired and reducing Monte Carlo noise. This is an oracle finite-
parent benchmark only; it does not yet test estimated catalogue inclusion.
"""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import kstest
from run_paper1_joint_sbc_oracle import posterior_summary, wilson
from run_paper1_parent_oracle_reconciliation import draw_detected_distances

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("artifact_root",type=Path)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--h0-values",type=float,nargs="+",default=[70.,150.])
    ap.add_argument("--event-counts",type=int,nargs="+",default=[1,2,4,8,16,32])
    ap.add_argument("--parents",type=int,default=10)
    ap.add_argument("--replicates-per-parent",type=int,default=100)
    ap.add_argument("--seed",type=int,default=2026120800)
    ap.add_argument("--h0-points",type=int,default=561)
    ap.add_argument("--h0-min",type=float,default=20.)
    ap.add_argument("--h0-max",type=float,default=300.)
    ap.add_argument("--bootstrap-draws",type=int,default=20000)
    a=ap.parse_args()
    if sorted(set(a.event_counts)) != sorted(a.event_counts) or min(a.event_counts)<1:
        raise ValueError("event-counts must be unique positive integers in ascending order")
    root=a.artifact_root
    manifest=json.loads((root/"manifest.json").read_text())
    bad=[n for n,h in manifest.items() if not (root/n).is_file() or hashlib.sha256((root/n).read_bytes()).hexdigest()!=h]
    if bad: raise AssertionError(f"source artifact manifest mismatch: {bad[:10]}")
    out=a.output_dir;out.mkdir(parents=True,exist_ok=True)
    hgrid=np.linspace(a.h0_min,a.h0_max,a.h0_points)
    max_events=max(a.event_counts); rows=[]
    for rep in range(a.parents):
        cell=f"gp0_n100_r{rep:03d}";base=root/"replicates"/cell
        cfg=json.loads((base/"config.json").read_text())
        parent=pd.read_csv(base/"truth"/"analysis_parent_truth.csv")
        z=parent.redshift.to_numpy(float);gen=cfg["analysis_generator_config"]
        zmin,zmax=map(float,gen["redshift_domain"])
        sigma=float(gen["sigma_mpc"]);threshold=float(gen["detection_threshold_mpc"])
        host=1.+1.5*(z-zmin)/(zmax-zmin)
        for hi,h0 in enumerate(a.h0_values):
            if not (a.h0_min<h0<a.h0_max): raise ValueError("H0 values must lie inside posterior support")
            rng=np.random.default_rng(a.seed+rep*1000000+hi*100000)
            for sim in range(a.replicates_per_parent):
                distances=draw_detected_distances(rng,z,host,h0,sigma,threshold,max_events)
                for nev in a.event_counts:
                    q,cdf=posterior_summary(distances[:nev],z,host,sigma,threshold,hgrid)
                    rows.append({"parent_replicate":rep,"event_replicate":sim,"h0_true":h0,
                      "n_events":nev,"posterior_median":float(q[3]),"median_bias":float(q[3]-h0),
                      "posterior_cdf_at_truth":float(np.interp(h0,hgrid,cdf)),
                      "q16":float(q[2]),"q84":float(q[4]),"q05":float(q[1]),"q95":float(q[5]),
                      "q025":float(q[0]),"q975":float(q[6]),
                      "covered68":int(q[2]<=h0<=q[4]),"covered90":int(q[1]<=h0<=q[5]),
                      "covered95":int(q[0]<=h0<=q[6]),"width68":float(q[4]-q[2]),
                      "seed":a.seed+rep*1000000+hi*100000})
    df=pd.DataFrame(rows);df.to_csv(out/"event_count_scaling_replicates.csv",index=False)
    parent=df.groupby(["h0_true","n_events","parent_replicate"]).agg(
      n=("median_bias","size"),mean_bias=("median_bias","mean"),
      pit_mean=("posterior_cdf_at_truth","mean"),coverage68=("covered68","mean"),
      coverage90=("covered90","mean"),coverage95=("covered95","mean"),
      mean_width68=("width68","mean")).reset_index()
    parent.to_csv(out/"event_count_scaling_parent_summary.csv",index=False)
    summaries=[]
    rng=np.random.default_rng(a.seed+987654321)
    for (h0,nev),g in df.groupby(["h0_true","n_events"]):
        ps=parent[(parent.h0_true==h0)&(parent.n_events==nev)]
        ks=kstest(g.posterior_cdf_at_truth,"uniform")
        row={"h0_true":float(h0),"n_events":int(nev),"n_replicates":len(g),
          "mean_median_bias":float(g.median_bias.mean()),
          "rmse":float(np.sqrt(np.mean(g.median_bias**2))),
          "pit_mean":float(g.posterior_cdf_at_truth.mean()),
          "pit_ks_statistic":float(ks.statistic),"pit_ks_pvalue":float(ks.pvalue),
          "coverage68_parent_cluster_se":float(ps.coverage68.std(ddof=1)/np.sqrt(len(ps))),
          "mean_width68":float(g.width68.mean())}
        for lev,col in [("68","covered68"),("90","covered90"),("95","covered95")]:
            k=int(g[col].sum());lo,up=wilson(k,len(g))
            row[f"coverage{lev}"]=k/len(g);row[f"coverage{lev}_wilson95_low"]=lo;row[f"coverage{lev}_wilson95_high"]=up
            vals=ps[col.replace("covered","coverage")].to_numpy(float)
            boots=np.mean(vals[rng.integers(0,len(vals),size=(a.bootstrap_draws,len(vals)))],axis=1)
            row[f"coverage{lev}_parent_bootstrap95_low"]=float(np.quantile(boots,.025))
            row[f"coverage{lev}_parent_bootstrap95_high"]=float(np.quantile(boots,.975))
        summaries.append(row)
    sdf=pd.DataFrame(summaries);sdf.to_csv(out/"event_count_scaling_summary.csv",index=False)
    design={"status":"COMPLETED","design":"Paired nested-prefix fixed-truth event-count scaling in the exact finite-parent oracle model.",
      "h0_values":a.h0_values,"event_counts":a.event_counts,"parents":a.parents,
      "replicates_per_parent_per_h0":a.replicates_per_parent,
      "event_sets":a.parents*a.replicates_per_parent*len(a.h0_values),
      "posterior_evaluations":a.parents*a.replicates_per_parent*len(a.h0_values)*len(a.event_counts),
      "maximum_events_drawn_per_set":max_events,"h0_prior":f"Uniform({a.h0_min:g},{a.h0_max:g})",
      "h0_grid_points":a.h0_points,"h0_grid_spacing":float(np.diff(hgrid)[0]),
      "pairing":"For each parent/H0/replicate, every event-count analysis uses the first n events of the same maximum-length detected sample.",
      "scope_warning":"Oracle parent-frame experiment; does not evaluate estimated catalogue inclusion probabilities or real survey catalogues."}
    (out/"event_count_scaling_design.json").write_text(json.dumps(design,indent=2,sort_keys=True))
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(hashes,indent=2,sort_keys=True))
    print(sdf.to_string(index=False));print(json.dumps(design,indent=2))
if __name__=="__main__":main()
