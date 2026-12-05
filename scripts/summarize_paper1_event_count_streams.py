#!/usr/bin/env python3
"""Pool independent Paper 1 event-count streams with parent-cluster uncertainty."""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd


def cluster_bootstrap_ci(frame: pd.DataFrame, column: str, reps: int, seed: int):
    groups=[g[column].to_numpy(float) for _,g in frame.groupby("parent_replicate",sort=True)]
    if len(groups)<2:
        raise ValueError("at least two parent clusters are required")
    rng=np.random.default_rng(seed)
    vals=np.empty(reps,float)
    for b in range(reps):
        idx=rng.integers(0,len(groups),len(groups))
        vals[b]=np.concatenate([groups[i] for i in idx]).mean()
    return [float(x) for x in np.quantile(vals,[.025,.975])]


def summarize(frame: pd.DataFrame, reps: int, seed: int):
    parent=frame.groupby("parent_replicate").agg(
        n=("median_bias","size"),
        mean_median_bias=("median_bias","mean"),
        rmse=("median_bias",lambda x:float(np.sqrt(np.mean(np.asarray(x)**2)))),
        coverage68=("covered68","mean"),
        coverage90=("covered90","mean"),
        coverage95=("covered95","mean"),
        mean_width68=("width68","mean"),
    ).reset_index()
    result={
        "replicates":int(len(frame)),
        "parents":int(frame.parent_replicate.nunique()),
        "mean_median_bias":float(frame.median_bias.mean()),
        "rmse":float(np.sqrt(np.mean(frame.median_bias.to_numpy(float)**2))),
        "coverage68":float(frame.covered68.mean()),
        "coverage90":float(frame.covered90.mean()),
        "coverage95":float(frame.covered95.mean()),
        "mean_width68":float(frame.width68.mean()),
        "parent_cluster_bootstrap_replicates":int(reps),
        "mean_median_bias_cluster_ci95":cluster_bootstrap_ci(frame,"median_bias",reps,seed),
        "coverage68_cluster_ci95":cluster_bootstrap_ci(frame,"covered68",reps,seed+1),
        "coverage90_cluster_ci95":cluster_bootstrap_ci(frame,"covered90",reps,seed+2),
        "coverage95_cluster_ci95":cluster_bootstrap_ci(frame,"covered95",reps,seed+3),
        "parent_summary":parent,
    }
    return result,parent


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",nargs="+",type=Path,required=True)
    p.add_argument("--output-dir",type=Path,required=True)
    p.add_argument("--event-count",type=int,required=True)
    p.add_argument("--bootstrap-reps",type=int,default=20000)
    p.add_argument("--seed",type=int,default=20261205)
    a=p.parse_args()
    frames=[]; input_meta=[]
    for i,path in enumerate(a.inputs):
        path=path.resolve()
        f=pd.read_csv(path)
        required={"parent_replicate","event_replicate","median_bias","covered68","covered90","covered95","width68"}
        missing=required-set(f.columns)
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        if "n_events" in f and set(f.n_events.astype(int))!={a.event_count}:
            raise ValueError(f"{path}: event-count column does not match {a.event_count}")
        if f.parent_replicate.nunique()!=100:
            raise ValueError(f"{path}: expected 100 parent replicates")
        if f.duplicated(["parent_replicate","event_replicate"]).any():
            raise ValueError(f"{path}: duplicate parent/event replicate keys")
        f=f.copy()
        f["stream_id"]=i
        f["stream_source"]=path.name
        frames.append(f)
        input_meta.append({"path":str(path),"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
                           "rows":int(len(f)),"parents":int(f.parent_replicate.nunique())})
    pooled=pd.concat(frames,ignore_index=True)
    if set(pooled.parent_replicate.astype(int))!=set(range(100)):
        raise ValueError("pooled parent replicate IDs must be 0..99")
    # Require every input stream to have the same parent count; event sets may differ.
    out=a.output_dir.resolve(); out.mkdir(parents=True,exist_ok=True)
    pooled.to_csv(out/"replicates_pooled.csv",index=False,float_format="%.12g")
    stream_rows=[]
    for stream_id,g in pooled.groupby("stream_id",sort=True):
        s,_=summarize(g,a.bootstrap_reps,a.seed+10*int(stream_id))
        stream_rows.append({"stream_id":int(stream_id),"source":str(g.stream_source.iloc[0]),
            **{k:v for k,v in s.items() if k!="parent_summary"}})
    stream_df=pd.DataFrame(stream_rows)
    stream_df.to_json(out/"stream_summary.json",orient="records",indent=2)
    summary,parent=summarize(pooled,a.bootstrap_reps,a.seed+1000)
    parent.to_csv(out/"parent_summary.csv",index=False,float_format="%.12g")
    summary.pop("parent_summary")
    summary.update({"status":"REPRODUCIBLE_POOLED_SUMMARY","event_count":a.event_count,
                    "streams":len(frames),"inputs":input_meta,"bootstrap_seed":a.seed})
    (out/"summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    manifest={str(x.relative_to(out)):hashlib.sha256(x.read_bytes()).hexdigest()
        for x in sorted(out.rglob("*")) if x.is_file() and x.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n")
    print(json.dumps(summary,indent=2))

if __name__=="__main__":
    main()
