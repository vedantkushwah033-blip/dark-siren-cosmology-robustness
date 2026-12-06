#!/usr/bin/env python3
"""Paper 1: paired H0-grid resolution audit on the 2,000 fixed-parent oracle draws."""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp, log_ndtr
from run_paper1_parent_oracle_reconciliation import (
    C_KM_S, draw_detected_distances, posterior_quantiles
)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("artifact_root",type=Path)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--parents",type=int,default=10)
    ap.add_argument("--replicates-per-parent",type=int,default=200)
    ap.add_argument("--seed",type=int,default=990000)
    ap.add_argument("--coarse-points",type=int,default=281)
    ap.add_argument("--fine-points",type=int,default=561)
    a=ap.parse_args()
    root=a.artifact_root
    manifest=json.loads((root/"manifest.json").read_text())
    bad=[n for n,h in manifest.items() if not (root/n).is_file() or hashlib.sha256((root/n).read_bytes()).hexdigest()!=h]
    if bad: raise AssertionError(f"source artifact hash mismatch: {bad[:10]}")
    out=a.output_dir; out.mkdir(parents=True,exist_ok=True)
    grids={k:np.linspace(20.,300.,n) for k,n in [("coarse",a.coarse_points),("fine",a.fine_points)]}
    rows=[]
    for rep in range(a.parents):
        cell=f"gp0_n100_r{rep:03d}"
        base=root/"replicates"/cell
        cfg=json.loads((base/"config.json").read_text())
        parent=pd.read_csv(base/"truth"/"analysis_parent_truth.csv")
        z=parent.redshift.to_numpy(float)
        gen=cfg["analysis_generator_config"]
        zmin,zmax=map(float,gen["redshift_domain"])
        sigma=float(gen["sigma_mpc"]); threshold=float(gen["detection_threshold_mpc"])
        h0=float(gen["h0_true_km_s_mpc"]); nev=int(gen["n_detected_events"])
        host=1.+1.5*(z-zmin)/(zmax-zmin)
        qcache={}
        for label,hgrid in grids.items():
            means=C_KM_S*z[None,:]/hgrid[:,None]
            logw=np.log(host)-logsumexp(np.log(host))
            logdet=logsumexp(log_ndtr((means-threshold)/sigma)+logw[None,:],axis=1)
            qcache[label]=(means,logw,logdet,hgrid)
        rng=np.random.default_rng(a.seed+rep)
        for sim in range(a.replicates_per_parent):
            d=draw_detected_distances(rng,z,host,h0,sigma,threshold,nev)
            q={}
            for label,(means,logw,logdet,hgrid) in qcache.items():
                q[label]=posterior_quantiles(d,means,logw,logdet,hgrid,sigma)
            qc,qf=q["coarse"],q["fine"]
            rows.append({
                "parent_replicate":rep,"event_replicate":sim,"source_cell":cell,
                "coarse_median":qc[3],"fine_median":qf[3],
                "median_abs_shift":abs(qf[3]-qc[3]),
                "coarse_q16":qc[2],"fine_q16":qf[2],
                "coarse_q84":qc[4],"fine_q84":qf[4],
                "q16_abs_shift":abs(qf[2]-qc[2]),"q84_abs_shift":abs(qf[4]-qc[4]),
                "coarse_covered68":int(qc[2]<=h0<=qc[4]),
                "fine_covered68":int(qf[2]<=h0<=qf[4]),
                "coarse_covered90":int(qc[1]<=h0<=qc[5]),
                "fine_covered90":int(qf[1]<=h0<=qf[5]),
                "coarse_covered95":int(qc[0]<=h0<=qc[6]),
                "fine_covered95":int(qf[0]<=h0<=qf[6]),
                "h0_true":h0,"n_events":nev,"seed":a.seed+rep
            })
    df=pd.DataFrame(rows); df.to_csv(out/"grid_resolution_replicates.csv",index=False)
    ps=df.groupby("parent_replicate").agg(
        n=("median_abs_shift","size"),
        mean_abs_median_shift=("median_abs_shift","mean"),
        max_abs_median_shift=("median_abs_shift","max"),
        coverage68_coarse=("coarse_covered68","mean"),
        coverage68_fine=("fine_covered68","mean")
    ).reset_index()
    ps.to_csv(out/"grid_resolution_parent_summary.csv",index=False)
    n=len(df)
    summary={
        "status":"COMPLETED","parents":a.parents,"replicates_per_parent":a.replicates_per_parent,
        "total_replicates":n,"coarse_grid_points":a.coarse_points,"fine_grid_points":a.fine_points,
        "coarse_grid_spacing":280/(a.coarse_points-1),"fine_grid_spacing":280/(a.fine_points-1),
        "mean_absolute_median_shift":float(df.median_abs_shift.mean()),
        "median_absolute_median_shift":float(df.median_abs_shift.median()),
        "p95_absolute_median_shift":float(df.median_abs_shift.quantile(.95)),
        "max_absolute_median_shift":float(df.median_abs_shift.max()),
        "mean_absolute_q16_shift":float(df.q16_abs_shift.mean()),
        "max_absolute_q16_shift":float(df.q16_abs_shift.max()),
        "mean_absolute_q84_shift":float(df.q84_abs_shift.mean()),
        "max_absolute_q84_shift":float(df.q84_abs_shift.max()),
        "coverage68_coarse":float(df.coarse_covered68.mean()),
        "coverage68_fine":float(df.fine_covered68.mean()),
        "coverage90_coarse":float(df.coarse_covered90.mean()),
        "coverage90_fine":float(df.fine_covered90.mean()),
        "coverage95_coarse":float(df.coarse_covered95.mean()),
        "coverage95_fine":float(df.fine_covered95.mean()),
        "coverage68_changed_replicates":int((df.coarse_covered68!=df.fine_covered68).sum()),
        "interpretation":"Paired numerical-grid sensitivity on identical generated events and fixed parent frames; not SBC."
    }
    (out/"grid_resolution_summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True))
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(hashes,indent=2,sort_keys=True))
    print(json.dumps(summary,indent=2))
if __name__=="__main__": main()
