#!/usr/bin/env python3
"""Paper 1: paired prior-upper-bound sensitivity at interior and boundary-adjacent H0."""
from __future__ import annotations
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp,log_ndtr
from scipy.stats import kstest
from run_paper1_joint_sbc_oracle import posterior_summary,wilson
from run_paper1_parent_oracle_reconciliation import C_KM_S,draw_detected_distances

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("artifact_root",type=Path)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--h0-values",type=float,nargs="+",default=[70.,290.])
    ap.add_argument("--parents",type=int,default=10)
    ap.add_argument("--replicates-per-parent",type=int,default=100)
    ap.add_argument("--seed",type=int,default=2026120700)
    ap.add_argument("--prior-supports",type=float,nargs="+",default=[20.,300.,20.,500.])
    ap.add_argument("--grid-spacing",type=float,default=.5)
    a=ap.parse_args()
    if len(a.prior_supports)%2: raise ValueError("prior-supports must be lower/upper pairs")
    supports=list(zip(a.prior_supports[::2],a.prior_supports[1::2]))
    root=a.artifact_root;manifest=json.loads((root/"manifest.json").read_text())
    bad=[n for n,h in manifest.items() if not (root/n).is_file() or hashlib.sha256((root/n).read_bytes()).hexdigest()!=h]
    if bad: raise AssertionError(f"source artifact manifest mismatch: {bad[:10]}")
    out=a.output_dir;out.mkdir(parents=True,exist_ok=True)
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
            # Seed slot follows the explicit H0 order supplied on the command line.
            sweep_index=hi
            rng=np.random.default_rng(a.seed+rep*100000+sweep_index*10000)
            for sim in range(a.replicates_per_parent):
                d=draw_detected_distances(rng,z,host,h0,sigma,threshold,nev)
                for lo,up in supports:
                    ngrid=int(round((up-lo)/a.grid_spacing))+1
                    hgrid=np.linspace(lo,up,ngrid)
                    q,cdf=posterior_summary(d,z,host,sigma,threshold,hgrid)
                    rows.append({"parent_replicate":rep,"h0_true":h0,"event_replicate":sim,
                      "prior_lower":lo,"prior_upper":up,"posterior_median":float(q[3]),
                      "median_bias":float(q[3]-h0),"posterior_cdf_at_truth":float(np.interp(h0,hgrid,cdf)),
                      "q025":float(q[0]),"q05":float(q[1]),"q16":float(q[2]),
                      "q84":float(q[4]),"q95":float(q[5]),"q975":float(q[6]),
                      "covered68":int(q[2]<=h0<=q[4]),"covered90":int(q[1]<=h0<=q[5]),
                      "covered95":int(q[0]<=h0<=q[6]),"width68":float(q[4]-q[2]),
                      "n_events":nev,"seed":a.seed+rep*100000+sweep_index*10000})
    df=pd.DataFrame(rows);df.to_csv(out/"prior_upper_bound_sensitivity_replicates.csv",index=False)
    ps=df.groupby(["h0_true","prior_lower","prior_upper","parent_replicate"]).agg(
      n=("median_bias","size"),mean_bias=("median_bias","mean"),pit_mean=("posterior_cdf_at_truth","mean"),
      coverage68=("covered68","mean"),coverage90=("covered90","mean"),coverage95=("covered95","mean"),
      mean_width68=("width68","mean")).reset_index()
    ps.to_csv(out/"prior_upper_bound_sensitivity_parent_summary.csv",index=False)
    sums=[]
    for (h0,lo,up),g in df.groupby(["h0_true","prior_lower","prior_upper"]):
      ks=kstest(g.posterior_cdf_at_truth,"uniform");row={"h0_true":float(h0),"prior_lower":float(lo),"prior_upper":float(up),
       "n":len(g),"mean_median_bias":float(g.median_bias.mean()),"rmse":float(np.sqrt(np.mean(g.median_bias**2))),
       "pit_mean":float(g.posterior_cdf_at_truth.mean()),"pit_ks_statistic":float(ks.statistic),"pit_ks_pvalue":float(ks.pvalue),
       "mean_width68":float(g.width68.mean())}
      for lev,col in [("68","covered68"),("90","covered90"),("95","covered95")]:
       k=int(g[col].sum());l,u2=wilson(k,len(g));row[f"coverage{lev}"]=k/len(g);row[f"coverage{lev}_wilson95_low"]=l;row[f"coverage{lev}_wilson95_high"]=u2
      sums.append(row)
    sdf=pd.DataFrame(sums);sdf.to_csv(out/"prior_upper_bound_sensitivity_summary.csv",index=False)
    # Paired per-event changes for every wider prior support versus the 20-300 baseline.
    if (20.,300.) in supports:
      x=df[(df.prior_lower==20.)&(df.prior_upper==300.)].set_index(["h0_true","parent_replicate","event_replicate"])
      paired=[]
      for h0 in a.h0_values:
       xx=x.loc[h0]
       for up in [u for lo,u in supports if lo==20. and u!=300.]:
        yy=df[(df.prior_lower==20.)&(df.prior_upper==up)].set_index(["h0_true","parent_replicate","event_replicate"]).loc[h0]
        for metric in ["posterior_median","median_bias","width68","posterior_cdf_at_truth"]:
         delta=yy[metric].to_numpy()-xx[metric].to_numpy()
         paired.append({"h0_true":h0,"metric":metric,"comparison":f"prior upper {up:g} minus 300","n":len(delta),
          "mean_expanded_minus_original":float(delta.mean()),"mean_absolute_change":float(np.abs(delta).mean()),
          "max_absolute_change":float(np.abs(delta).max())})
      pd.DataFrame(paired).to_csv(out/"prior_upper_bound_sensitivity_paired_differences.csv",index=False)
    design={"status":"COMPLETED","design":"Paired prior-upper-bound sensitivity; identical event draws analysed under all requested Uniform(lower,upper) supports.",
      "h0_values":a.h0_values,"parents":a.parents,"replicates_per_parent_per_h0":a.replicates_per_parent,
      "total_event_sets":a.parents*a.replicates_per_parent*len(a.h0_values),"events_per_set":nev,
      "prior_supports":[list(s) for s in supports],"grid_spacing":a.grid_spacing,
      "interpretation":"Tests prior-boundary sensitivity; does not alter the likelihood or event generator."}
    (out/"prior_upper_bound_sensitivity_design.json").write_text(json.dumps(design,indent=2,sort_keys=True))
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(hashes,indent=2,sort_keys=True))
    print(sdf.to_string(index=False));print(json.dumps(design,indent=2))
if __name__=="__main__":main()
