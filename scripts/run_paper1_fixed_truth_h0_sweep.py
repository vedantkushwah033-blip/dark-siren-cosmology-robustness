#!/usr/bin/env python3
"""Paper 1: conditional fixed-truth H0 calibration sweep across prior support.

Extended run: 14 fixed H0 values; 1,000 replicates per value across 10 parent frames.
"""
from __future__ import annotations
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import kstest
from run_paper1_joint_sbc_oracle import posterior_summary,wilson
from run_paper1_parent_oracle_reconciliation import C_KM_S,draw_detected_distances

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("artifact_root",type=Path)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--h0-values",type=float,nargs="+",default=[30.,70.,150.,230.,290.])
    ap.add_argument("--parents",type=int,default=10)
    ap.add_argument("--replicates-per-parent",type=int,default=100)
    ap.add_argument("--seed",type=int,default=2026120700)
    ap.add_argument("--h0-points",type=int,default=561)
    ap.add_argument("--h0-min",type=float,default=20.)
    ap.add_argument("--h0-max",type=float,default=300.)
    a=ap.parse_args()
    root=a.artifact_root
    manifest=json.loads((root/"manifest.json").read_text())
    bad=[n for n,h in manifest.items() if not (root/n).is_file() or hashlib.sha256((root/n).read_bytes()).hexdigest()!=h]
    if bad: raise AssertionError(f"source artifact manifest mismatch: {bad[:10]}")
    out=a.output_dir;out.mkdir(parents=True,exist_ok=True)
    hgrid=np.linspace(a.h0_min,a.h0_max,a.h0_points)
    rows=[]
    for rep in range(a.parents):
        cell=f"gp0_n100_r{rep:03d}";base=root/"replicates"/cell
        cfg=json.loads((base/"config.json").read_text())
        parent=pd.read_csv(base/"truth"/"analysis_parent_truth.csv")
        z=parent.redshift.to_numpy(float);gen=cfg["analysis_generator_config"]
        zmin,zmax=map(float,gen["redshift_domain"])
        sigma=float(gen["sigma_mpc"]);threshold=float(gen["detection_threshold_mpc"])
        nev=int(gen["n_detected_events"]);host=1.+1.5*(z-zmin)/(zmax-zmin)
        for hi,h0 in enumerate(a.h0_values):
            if not (a.h0_min < h0 < a.h0_max): raise ValueError("fixed H0 values must be interior to prior support")
            rng=np.random.default_rng(a.seed+rep*100000+hi*10000)
            for sim in range(a.replicates_per_parent):
                d=draw_detected_distances(rng,z,host,h0,sigma,threshold,nev)
                q,cdf=posterior_summary(d,z,host,sigma,threshold,hgrid)
                pit=float(np.interp(h0,hgrid,cdf))
                rows.append({"parent_replicate":rep,"h0_true":h0,"event_replicate":sim,
                  "posterior_median":float(q[3]),"median_bias":float(q[3]-h0),
                  "posterior_cdf_at_truth":pit,"q025":float(q[0]),"q05":float(q[1]),
                  "q16":float(q[2]),"q84":float(q[4]),"q95":float(q[5]),"q975":float(q[6]),
                  "covered68":int(q[2]<=h0<=q[4]),"covered90":int(q[1]<=h0<=q[5]),
                  "covered95":int(q[0]<=h0<=q[6]),"seed":a.seed+rep*100000+hi*10000})
    df=pd.DataFrame(rows);df.to_csv(out/"fixed_truth_h0_sweep_replicates.csv",index=False)
    parent=df.groupby(["h0_true","parent_replicate"]).agg(n=("median_bias","size"),
      mean_bias=("median_bias","mean"),pit_mean=("posterior_cdf_at_truth","mean"),
      coverage68=("covered68","mean"),coverage90=("covered90","mean"),coverage95=("covered95","mean")).reset_index()
    parent.to_csv(out/"fixed_truth_h0_sweep_parent_summary.csv",index=False)
    summaries=[]
    for h0,g in df.groupby("h0_true"):
        ks=kstest(g.posterior_cdf_at_truth,"uniform")
        ps=parent[parent.h0_true==h0]
        row={"h0_true":float(h0),"n":len(g),"mean_median_bias":float(g.median_bias.mean()),
          "rmse":float(np.sqrt(np.mean(g.median_bias**2))),
          "pit_mean":float(g.posterior_cdf_at_truth.mean()),"pit_ks_statistic":float(ks.statistic),
          "pit_ks_pvalue":float(ks.pvalue)}
        for level,col in [("68","covered68"),("90","covered90"),("95","covered95")]:
            k=int(g[col].sum());lo,hi=wilson(k,len(g))
            row[f"coverage{level}"]=k/len(g);row[f"coverage{level}_wilson95_low"]=lo;row[f"coverage{level}_wilson95_high"]=hi
        row["coverage68_parent_cluster_se"]=float(ps.coverage68.std(ddof=1)/np.sqrt(len(ps)))
        summaries.append(row)
    sdf=pd.DataFrame(summaries);sdf.to_csv(out/"fixed_truth_h0_sweep_summary.csv",index=False)
    summary={"status":"COMPLETED","design":"Fixed-truth repeated-sampling calibration at multiple H0 values; uniform prior on [20,300] used in every posterior.",
      "h0_values":[float(x) for x in a.h0_values],"parents":a.parents,"replicates_per_parent_per_h0":a.replicates_per_parent,
      "total_replicates":len(df),"events_per_replicate":nev,"h0_grid_points":a.h0_points,
      "h0_grid_spacing":float(np.diff(hgrid)[0]),"interpretation":"Conditional fixed-truth coverage and posterior-CDF PIT by H0; complements global prior-predictive SBC and is not itself SBC."}
    (out/"fixed_truth_h0_sweep_design.json").write_text(json.dumps(summary,indent=2,sort_keys=True))
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(hashes,indent=2,sort_keys=True))
    print(sdf.to_string(index=False));print(json.dumps(summary,indent=2))
if __name__=="__main__":main()
