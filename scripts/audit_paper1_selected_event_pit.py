#!/usr/bin/env python3
"""PIT audit for the finite-parent selected-event generator in Paper 1."""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.stats import kstest

C_KM_S=299792.458


def cluster_bootstrap(values_by_parent, reps, seed):
    rng=np.random.default_rng(seed)
    n=len(values_by_parent)
    means=np.empty(reps); variances=np.empty(reps)
    for b in range(reps):
        idx=rng.integers(0,n,n)
        x=np.concatenate([values_by_parent[i] for i in idx])
        means[b]=x.mean(); variances[b]=x.var(ddof=1)
    return {
      "mean_pit_ci95":[float(x) for x in np.quantile(means,[.025,.975])],
      "variance_pit_ci95":[float(x) for x in np.quantile(variances,[.025,.975])]
    }


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--streams",nargs="+",type=Path,required=True,
                   help="Directories containing parent_population.csv and event_observations.csv")
    p.add_argument("--output-dir",type=Path,required=True)
    p.add_argument("--h0-true",type=float,default=70.0)
    p.add_argument("--sigma-mpc",type=float,default=140.0)
    p.add_argument("--threshold-mpc",type=float,default=250.0)
    p.add_argument("--bootstrap-reps",type=int,default=20000)
    p.add_argument("--seed",type=int,default=20261299)
    a=p.parse_args()
    out=a.output_dir.resolve(); out.mkdir(parents=True,exist_ok=True)
    rows=[]; parent_rows=[]; stream_summaries=[]; input_meta=[]
    for stream_dir in a.streams:
        stream_dir=stream_dir.resolve()
        pp=stream_dir/"parent_population.csv"
        ep=stream_dir/"event_observations.csv"
        parent=pd.read_csv(pp); events=pd.read_csv(ep)
        stream=stream_dir.name
        if parent.parent_replicate.nunique()!=100 or events.parent_replicate.nunique()!=100:
            raise AssertionError(f"{stream}: expected 100 parent groups")
        for rep in range(100):
            pg=parent[parent.parent_replicate==rep].sort_values("galaxy_index")
            eg=events[events.parent_replicate==rep].sort_values(["event_replicate","event_index"])
            z=pg.redshift.to_numpy(float)
            b=pg.base_host_weight.to_numpy(float)
            d=eg.distance_mpc.to_numpy(float)
            if len(z)!=1200 or len(d)==0:
                raise AssertionError(f"{stream}, parent {rep}: unexpected parent/event size")
            mu=C_KM_S*z/a.h0_true
            pdet=ndtr((mu-a.threshold_mpc)/a.sigma_mpc)
            denom=float(np.sum(b*pdet))
            lower=ndtr((a.threshold_mpc-mu)/a.sigma_mpc)
            pit=[]
            for event_row in eg.itertuples(index=False):
                distance=float(event_row.distance_mpc)
                u=float(np.sum(b*(ndtr((distance-mu)/a.sigma_mpc)-lower))/denom)
                u=min(1.0,max(0.0,u))
                pit.append(u)
                rows.append({"stream":stream,"parent_replicate":rep,
                    "event_replicate":int(getattr(event_row,"event_replicate",-1)),
                    "event_index":int(event_row.event_index),
                    "distance_mpc":distance,"pit":u})
            parent_rows.append({"stream":stream,"parent_replicate":rep,
                "n_events":len(pit),"mean_pit":float(np.mean(pit)),
                "variance_pit":float(np.var(pit,ddof=1)) if len(pit)>1 else float("nan")})
        stream_df=pd.DataFrame([r for r in rows if r["stream"]==stream])
        ks=kstest(stream_df.pit,"uniform")
        stream_summaries.append({"stream":stream,"events":len(stream_df),
            "mean_pit":float(stream_df.pit.mean()),
            "variance_pit":float(stream_df.pit.var(ddof=1)),
            "ks_statistic_descriptive":float(ks.statistic),
            "ks_pvalue_naive_descriptive":float(ks.pvalue)})
        input_meta.append({"stream":stream,"parent_file_sha256":hashlib.sha256(pp.read_bytes()).hexdigest(),
            "event_file_sha256":hashlib.sha256(ep.read_bytes()).hexdigest(),
            "parent_rows":len(parent),"event_rows":len(events)})
    pit=pd.DataFrame(rows); parent_df=pd.DataFrame(parent_rows)
    # Resample parent IDs, pooling all streams within a parent cluster.
    by_parent=[g.pit.to_numpy(float) for _,g in pit.groupby("parent_replicate",sort=True)]
    boot=cluster_bootstrap(by_parent,a.bootstrap_reps,a.seed)
    pooled_ks=kstest(pit.pit,"uniform")
    pooled={"status":"RECONSTRUCTED","events":len(pit),
        "parents":int(pit.parent_replicate.nunique()),"streams":len(a.streams),
        "mean_pit":float(pit.pit.mean()),"variance_pit":float(pit.pit.var(ddof=1)),
        "ks_statistic_descriptive":float(pooled_ks.statistic),
        "ks_pvalue_naive_descriptive":float(pooled_ks.pvalue),
        "decile_counts":np.histogram(pit.pit,bins=np.linspace(0,1,11))[0].astype(int).tolist(),
        "parent_cluster_bootstrap_reps":a.bootstrap_reps,"bootstrap_seed":a.seed,
        **boot,"stream_summaries":stream_summaries,"inputs":input_meta,
        "warning":"Naive pooled KS p-values ignore within-parent dependence; parent-cluster bootstrap intervals are the primary uncertainty summary."}
    pit.to_csv(out/"pit_values.csv",index=False,float_format="%.12g")
    parent_df.to_csv(out/"parent_pit_summary.csv",index=False,float_format="%.12g")
    parent_pooled=pit.groupby("parent_replicate").pit.agg(
        n_events="count",mean_pit="mean",variance_pit="var"
    ).reset_index()
    parent_pooled.to_csv(out/"parent_pit_summary_pooled.csv",index=False,float_format="%.12g")
    (out/"summary.json").write_text(json.dumps(pooled,indent=2,sort_keys=True)+"\n")
    manifest={str(x.relative_to(out)):hashlib.sha256(x.read_bytes()).hexdigest()
        for x in sorted(out.rglob("*")) if x.is_file() and x.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n")
    print(json.dumps(pooled,indent=2))

if __name__=="__main__":
    main()
