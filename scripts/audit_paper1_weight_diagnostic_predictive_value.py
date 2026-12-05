#!/usr/bin/env python3
"""Exploratory validation of Paper 1 weight diagnostics against paired H0 outcomes."""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr


def bootstrap_spearman_ci(x, y, reps, seed):
    x=np.asarray(x,float); y=np.asarray(y,float)
    rng=np.random.default_rng(seed)
    values=np.empty(reps,float)
    for b in range(reps):
        idx=rng.integers(0,len(x),len(x))
        rx=rankdata(x[idx]); ry=rankdata(y[idx])
        sx=rx.std(); sy=ry.std()
        values[b]=np.corrcoef(rx,ry)[0,1] if sx>0 and sy>0 else np.nan
    values=values[np.isfinite(values)]
    if not len(values):
        return [float("nan"),float("nan")],0
    return [float(v) for v in np.quantile(values,[.025,.975])],int(len(values))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--paired-csv",type=Path,required=True)
    p.add_argument("--output-dir",type=Path,required=True)
    p.add_argument("--bootstrap-reps",type=int,default=2000)
    p.add_argument("--seed",type=int,default=20261700)
    a=p.parse_args()
    df=pd.read_csv(a.paired_csv)
    required={"gamma","n_validation","status","min_catalogue_kish_ess",
        "max_normalized_weight","bias_difference_ipw_minus_oracle",
        "covered68","covered90","covered95"}
    missing=required-set(df.columns)
    if missing:
        raise ValueError(f"paired CSV missing columns: {sorted(missing)}")
    rows=[]
    outcomes={
      "absolute_median_bias_difference":lambda g:np.abs(g.bias_difference_ipw_minus_oracle.to_numpy(float)),
      "noncoverage68":lambda g:1-g.covered68.to_numpy(float),
      "noncoverage90":lambda g:1-g.covered90.to_numpy(float),
      "noncoverage95":lambda g:1-g.covered95.to_numpy(float),
    }
    diagnostics={
      "minimum_catalogue_kish_ess":lambda g:g.min_catalogue_kish_ess.to_numpy(float),
      "maximum_normalized_weight":lambda g:g.max_normalized_weight.to_numpy(float),
    }
    for (gamma,nval),g in df.groupby(["gamma","n_validation"],sort=True):
        g=g[g.status=="SUCCESS"].dropna(subset=[
            "min_catalogue_kish_ess","max_normalized_weight",
            "bias_difference_ipw_minus_oracle","covered68","covered90","covered95"])
        for dname,xfun in diagnostics.items():
            x=xfun(g)
            for oname,yfun in outcomes.items():
                y=yfun(g)
                rho=float(spearmanr(x,y).statistic)
                ci,nboot=bootstrap_spearman_ci(x,y,a.bootstrap_reps,
                    a.seed+int(float(gamma)*100)+int(nval)+len(dname)+len(oname))
                rows.append({"gamma":float(gamma),"n_validation":int(nval),
                    "n":len(g),"diagnostic":dname,"outcome":oname,
                    "spearman_rho":rho,"bootstrap95_low":ci[0],
                    "bootstrap95_high":ci[1],"bootstrap_valid":nboot,
                    "bootstrap_reps":a.bootstrap_reps})
    out=a.output_dir.resolve(); out.mkdir(parents=True,exist_ok=True)
    result=pd.DataFrame(rows)
    result.to_csv(out/"diagnostic_correlations.csv",index=False,float_format="%.12g")
    summary={"status":"EXPLORATORY_DESCRIPTIVE","groups":int(result.shape[0]),
        "bootstrap_reps":a.bootstrap_reps,"seed":a.seed,
        "interpretation":"Correlations are within gamma/validation strata and describe association only. Their direction can vary by misspecification condition; they are not validated predictive thresholds and do not establish causality.",
        "source_csv_sha256":hashlib.sha256(a.paired_csv.read_bytes()).hexdigest()}
    (out/"summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    manifest={str(x.relative_to(out)):hashlib.sha256(x.read_bytes()).hexdigest()
        for x in sorted(out.rglob("*")) if x.is_file() and x.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n")
    print(result.to_string(index=False))
    print(json.dumps(summary,indent=2))

if __name__=="__main__":
    main()
