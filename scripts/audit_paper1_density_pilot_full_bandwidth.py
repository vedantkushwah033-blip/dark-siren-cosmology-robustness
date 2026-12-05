#!/usr/bin/env python3
"""Recompute paired full-bandwidth IAE contrasts from Paper 1 density-pilot ZIPs."""
from __future__ import annotations
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t


ARMS=[
 "A_catalogue_only","B_parent_oracle","C_known_probability_ipw",
 "D_map_plugin_ipw","E_posterior_mean_density"
]
PAIRS=[
 ("D-A","D_map_plugin_ipw","A_catalogue_only"),
 ("D-C","D_map_plugin_ipw","C_known_probability_ipw"),
 ("C-B","C_known_probability_ipw","B_parent_oracle"),
 ("E-D","E_posterior_mean_density","D_map_plugin_ipw"),
]


def verify_zip(zf: zipfile.ZipFile):
    if zf.testzip() is not None:
        raise AssertionError("ZIP CRC check failed")
    files_verified=0; manifests=0
    for manifest_path in [n for n in zf.namelist() if n.endswith("/manifest.json")]:
        m=json.loads(zf.read(manifest_path))
        prefix=manifest_path.rsplit("/",1)[0]+"/"
        for name,meta in m["files"].items():
            full=prefix+name
            try: data=zf.read(full)
            except KeyError: raise AssertionError(f"missing manifest file {full}")
            if len(data)!=int(meta["bytes"]):
                raise AssertionError(f"byte-count mismatch {full}")
            if hashlib.sha256(data).hexdigest()!=meta["sha256"]:
                raise AssertionError(f"SHA-256 mismatch {full}")
            files_verified+=1
        manifests+=1
    if manifests<20:
        raise AssertionError(f"expected root plus child manifests, found {manifests}")
    return {"manifests_verified":manifests,"manifest_entries_verified":files_verified}


def load_metrics(zip_path: Path):
    zf=zipfile.ZipFile(zip_path)
    verification=verify_zip(zf)
    candidates=[n for n in zf.namelist() if n.endswith("density_metrics_all_replicates.csv")]
    if len(candidates)!=1:
        raise AssertionError(f"{zip_path}: expected one density metrics CSV, found {candidates}")
    frame=pd.read_csv(zf.open(candidates[0]))
    return zf,frame,verification,candidates[0]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--floor-000",type=Path,required=True)
    p.add_argument("--floor-010",type=Path,required=True)
    p.add_argument("--floor-025",type=Path,required=True)
    p.add_argument("--output-dir",type=Path,required=True)
    p.add_argument("--expected-replicates",type=int,default=20)
    a=p.parse_args()
    inputs={"0.00":a.floor_000,"0.10":a.floor_010,"0.25":a.floor_025}
    rows=[]; provenance={}; weight_frames=[]; density_frames=[]
    for floor,path in inputs.items():
        zf,df,verification,metrics_path=load_metrics(path)
        density_frames.append(df.assign(floor=floor))
        for weight_path in [n for n in zf.namelist() if n.endswith("/results/weight_diagnostics.csv")]:
            parts=Path(weight_path).parts
            rep_part=next((x for x in parts if x.startswith("replicate_")),None)
            if rep_part is None:
                raise AssertionError(f"cannot parse replicate from {weight_path}")
            rep=int(rep_part.split("_")[1])
            w=pd.read_csv(zf.open(weight_path))
            w=w[w.arm=="D_map_plugin_ipw"].copy()
            w["floor"]=floor; w["replicate"]=rep
            weight_frames.append(w)
        provenance[floor]={"zip_path":str(path),"zip_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
            "metrics_path":metrics_path,"rows":len(df),**verification}
        for nv in (100,300,1000):
            for bandwidth in (0.012,0.016,0.024,0.032,0.040):
                sub=df[(df.validation_size==nv)&
                       np.isclose(df.absolute_bandwidth_sd,bandwidth)&
                       df.arm.isin(ARMS)]
                pivot=sub.pivot(index="replicate",columns="arm",values="iae")
                if len(pivot)!=a.expected_replicates or pivot[ARMS].isna().any().any():
                    raise AssertionError(f"unbalanced paired cell: floor={floor}, n={nv}, h={bandwidth}; expected {a.expected_replicates}, got {len(pivot)}")
                for label,x,y in PAIRS:
                    delta=(pivot[x]-pivot[y]).to_numpy(float)
                    n=len(delta); mean=float(delta.mean())
                    se=float(delta.std(ddof=1)/np.sqrt(n))
                    crit=float(t.ppf(.975,n-1))
                    rows.append({"floor":floor,"validation_size":nv,
                        "bandwidth_sd":bandwidth,"contrast":label,"n":n,
                        "mean":mean,"mcse":se,"ci_low":mean-crit*se,
                        "ci_high":mean+crit*se})
    result=pd.DataFrame(rows)
    out=a.output_dir.resolve(); out.mkdir(parents=True,exist_ok=True)
    result.to_csv(out/"paired_contrasts.csv",index=False,float_format="%.12g")
    weights=pd.concat(weight_frames,ignore_index=True)
    weight_summary=weights.groupby(["floor","validation_size"]).agg(
        n=("replicate","nunique"),mean_kish_ess=("kish_ess","mean"),
        sd_kish_ess=("kish_ess","std"),mean_kish_ess_fraction=("kish_ess_fraction","mean"),
        mean_maximum_normalized_weight=("maximum_normalized_weight","mean"),
        mean_top_1_percent_mass=("top_1_percent_mass","mean"),
        mean_top_5_percent_mass=("top_5_percent_mass","mean")
    ).reset_index()
    weight_summary.to_csv(out/"weight_diagnostic_summary.csv",index=False,float_format="%.12g")
    density_all=pd.concat(density_frames,ignore_index=True)
    density_iae=density_all[(density_all.validation_size==1000)&density_all.arm.isin(ARMS)].groupby(
        ["floor","arm"]).iae.agg(mean_iae="mean",sd_iae="std",n_rows="size").reset_index()
    density_iae.to_csv(out/"density_iae_by_floor.csv",index=False,float_format="%.12g")
    summary={"status":"REPRODUCED_FROM_RAW_ZIP_ARTIFACTS","paired_contrast_cells":len(result),
        "replicates_per_cell":a.expected_replicates,
        "inputs":provenance,"ci_method":f"paired t interval with n={a.expected_replicates} and df={a.expected_replicates-1}",
        "weight_diagnostic_rows":len(weights),"density_iae_summary_rows":len(density_iae)}
    for contrast in ("D-A","D-C"):
        g=result[result.contrast==contrast].copy()
        g["significant"]=(g.ci_low>0)|(g.ci_high<0)
        summary[contrast+"_significance_counts"]={}
        for floor in ("0.00","0.10","0.25"):
            summary[contrast+"_significance_counts"][floor]={}
            for nv in (100,300,1000):
                cell=g[(g.floor==floor)&(g.validation_size==nv)]
                summary[contrast+"_significance_counts"][floor][str(nv)]={
                    "significant_cells":int(cell.significant.sum()),
                    "total_bandwidths":int(len(cell)),
                    "mean_range":[float(cell["mean"].min()),float(cell["mean"].max())]}
    g=result[(result.contrast=="D-A")&(result.validation_size==1000)]
    summary["n1000_D_minus_A_ranges"]={
        floor:[float(g[g.floor==floor]["mean"].min()),float(g[g.floor==floor]["mean"].max())]
        for floor in ("0.00","0.10","0.25")}
    (out/"summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    manifest={x.name:hashlib.sha256(x.read_bytes()).hexdigest()
        for x in out.iterdir() if x.is_file() and x.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n")
    print(json.dumps(summary,indent=2))

if __name__=="__main__":
    main()
