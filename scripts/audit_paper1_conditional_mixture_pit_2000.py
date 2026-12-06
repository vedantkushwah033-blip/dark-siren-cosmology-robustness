#!/usr/bin/env python3
"""Paper 1: verify detected-distance generator with exact conditional-mixture PITs."""
from __future__ import annotations
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp, ndtr
from scipy.stats import kstest
from run_paper1_parent_oracle_reconciliation import draw_detected_distances,C_KM_S

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("artifact_root",type=Path)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--parents",type=int,default=10)
    ap.add_argument("--replicates-per-parent",type=int,default=200)
    ap.add_argument("--seed",type=int,default=990000)
    a=ap.parse_args()
    root=a.artifact_root
    manifest=json.loads((root/"manifest.json").read_text())
    bad=[n for n,h in manifest.items() if not (root/n).is_file() or hashlib.sha256((root/n).read_bytes()).hexdigest()!=h]
    if bad: raise AssertionError(f"source artifact manifest mismatch: {bad[:10]}")
    out=a.output_dir; out.mkdir(parents=True,exist_ok=True)
    rows=[]; parent_rows=[]
    for rep in range(a.parents):
        cell=f"gp0_n100_r{rep:03d}"; base=root/"replicates"/cell
        cfg=json.loads((base/"config.json").read_text())
        parent=pd.read_csv(base/"truth"/"analysis_parent_truth.csv")
        z=parent.redshift.to_numpy(float); gen=cfg["analysis_generator_config"]
        zmin,zmax=map(float,gen["redshift_domain"])
        sigma=float(gen["sigma_mpc"]); threshold=float(gen["detection_threshold_mpc"])
        h0=float(gen["h0_true_km_s_mpc"]); nev=int(gen["n_detected_events"])
        host=1.+1.5*(z-zmin)/(zmax-zmin); mu=C_KM_S*z/h0
        pdet=ndtr((mu-threshold)/sigma)
        denom=float(np.sum(host*pdet))
        rng=np.random.default_rng(a.seed+rep)
        vals=[]
        for sim in range(a.replicates_per_parent):
            ds=draw_detected_distances(rng,z,host,h0,sigma,threshold,nev)
            for j,d in enumerate(ds):
                numerator=float(np.sum(host*(ndtr((d-mu)/sigma)-ndtr((threshold-mu)/sigma))))
                pit=numerator/denom
                if not (0.0 <= pit <= 1.0+1e-12): raise AssertionError(f"invalid PIT {pit}")
                vals.append(pit)
                rows.append({"parent_replicate":rep,"event_replicate":sim,"event_index":j,"distance_mpc":float(d),"pit":pit,"h0_true":h0,"seed":a.seed+rep})
        x=np.asarray(vals); ks=kstest(x,"uniform")
        parent_rows.append({"parent_replicate":rep,"n_events":len(x),"pit_mean":float(x.mean()),"pit_variance":float(x.var(ddof=1)),"ks_statistic":float(ks.statistic),"ks_pvalue":float(ks.pvalue),"min_pit":float(x.min()),"max_pit":float(x.max())})
    df=pd.DataFrame(rows); ps=pd.DataFrame(parent_rows)
    df.to_csv(out/"conditional_mixture_pit_events.csv",index=False)
    ps.to_csv(out/"conditional_mixture_pit_parent_summary.csv",index=False)
    ks=kstest(df.pit.to_numpy(),"uniform")
    summary={
      "status":"COMPLETED","parents":a.parents,"replicates_per_parent":a.replicates_per_parent,
      "events_per_replicate":int(df.event_index.max()+1),"total_event_distances":len(df),
      "pit_mean":float(df.pit.mean()),"pit_variance":float(df.pit.var(ddof=1)),
      "pit_quantiles":{str(q):float(df.pit.quantile(q)) for q in [0.01,0.05,0.16,0.5,0.84,0.95,0.99]},
      "ks_statistic":float(ks.statistic),"ks_pvalue":float(ks.pvalue),
      "parent_ks_pvalues_min":float(ps.ks_pvalue.min()),"parent_ks_pvalues_max":float(ps.ks_pvalue.max()),
      "all_parent_ks_pvalues":ps.ks_pvalue.tolist(),
      "interpretation":"Conditional-mixture PIT diagnostic for generated detected distances under the exact finite-parent likelihood at true H0; not posterior SBC."
    }
    (out/"conditional_mixture_pit_summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True))
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(hashes,indent=2,sort_keys=True))
    print(json.dumps(summary,indent=2))
if __name__=="__main__":main()
