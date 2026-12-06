#!/usr/bin/env python3
"""Grouped CV of weight diagnostics with gamma-specific effect interactions."""
from __future__ import annotations
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata

def auc(y,p):
    y=np.asarray(y,int);p=np.asarray(p,float);n1=int(y.sum());n0=len(y)-n1
    if n1==0 or n0==0:return float("nan")
    r=rankdata(p);return float((r[y==1].sum()-n1*(n1+1)/2)/(n1*n0))

def fit_logit(X,y,lam):
    X1=np.column_stack([np.ones(len(X)),X]);y=np.asarray(y,float)
    def fun(b):
        eta=X1@b;loss=np.logaddexp(0,eta).sum()-y@eta+.5*lam*(b[1:]@b[1:])
        grad=X1.T@(expit(eta)-y);grad[1:]+=lam*b[1:]
        return loss,grad
    res=minimize(fun,np.zeros(X1.shape[1]),jac=True,method="L-BFGS-B")
    if not np.isfinite(res.fun):raise RuntimeError("non-finite logistic fit")
    return res.x

def fit_linear(X,y,lam):
    X1=np.column_stack([np.ones(len(X)),X]);P=np.eye(X1.shape[1])*lam;P[0,0]=0
    return np.linalg.solve(X1.T@X1+P,X1.T@np.asarray(y,float))

def binmetrics(y,p):
    p=np.clip(np.asarray(p,float),1e-8,1-1e-8);y=np.asarray(y,int)
    return {"brier":float(np.mean((p-y)**2)),"auc":auc(y,p),
            "logloss":float(-np.mean(y*np.log(p)+(1-y)*np.log(1-p)))}

def linmetrics(y,p):
    e=np.asarray(p,float)-np.asarray(y,float)
    return {"mae":float(np.mean(np.abs(e))),"rmse":float(np.sqrt(np.mean(e**2)))}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--paired-csv",type=Path,required=True)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--folds",type=int,default=5)
    ap.add_argument("--bootstrap-reps",type=int,default=2000)
    ap.add_argument("--seed",type=int,default=2026121301)
    ap.add_argument("--ridge-penalty",type=float,default=1.0)
    a=ap.parse_args()
    df=pd.read_csv(a.paired_csv)
    req={"replicate","gamma","n_validation","status","min_catalogue_kish_ess","max_normalized_weight",
         "bias_difference_ipw_minus_oracle","covered68","covered90","covered95"}
    if req-set(df.columns):raise ValueError(f"missing columns: {sorted(req-set(df.columns))}")
    df=df[df.status=="SUCCESS"].copy().reset_index(drop=True)
    gammas=sorted(df.gamma.unique().tolist());cells=sorted((float(g),int(n)) for g,n in zip(df.gamma,df.n_validation))
    cellkeys=df.gamma.astype(str)+"|"+df.n_validation.astype(str)
    cellcats=sorted(cellkeys.unique())
    cond=np.column_stack([(cellkeys==k).to_numpy(float) for k in cellcats[1:]])
    gd=np.column_stack([(df.gamma.to_numpy()==g).astype(float) for g in gammas[1:]])
    raw=np.column_stack([np.log(df.min_catalogue_kish_ess.to_numpy(float)),
                         np.log(df.max_normalized_weight.to_numpy(float))])
    groups=df.replicate.to_numpy(int);uniq=np.unique(groups)
    if len(uniq)<a.folds:raise ValueError("insufficient replicate groups")
    rng=np.random.default_rng(a.seed);shuf=uniq.copy();rng.shuffle(shuf)
    foldmap={g:i%a.folds for i,g in enumerate(shuf)}
    folds=np.array([foldmap[g] for g in groups])
    targets={"noncoverage68":1-df.covered68.to_numpy(int),
             "noncoverage90":1-df.covered90.to_numpy(int),
             "noncoverage95":1-df.covered95.to_numpy(int),
             "absolute_median_bias_difference":np.abs(df.bias_difference_ipw_minus_oracle.to_numpy(float))}
    models=["condition_only","condition_plus_global_diagnostics","condition_plus_gamma_interactions"]
    predrows=[]
    for f in range(a.folds):
        tr=folds!=f;te=~tr
        mu=raw[tr].mean(axis=0);sd=raw[tr].std(axis=0);sd=np.where(sd>0,sd,1.)
        diag=(raw-mu)/sd
        inter=np.column_stack([diag[:,j,None]*gd for j in range(diag.shape[1])]).reshape(len(df),-1)
        Xs=[cond,np.column_stack([cond,diag]),np.column_stack([cond,diag,inter])]
        for name,y in targets.items():
            for model,X in zip(models,Xs):
                if name.startswith("noncoverage"):
                    b=fit_logit(X[tr],y[tr],a.ridge_penalty)
                    p=expit(np.column_stack([np.ones(te.sum()),X[te]])@b)
                else:
                    b=fit_linear(X[tr],y[tr],a.ridge_penalty)
                    p=np.column_stack([np.ones(te.sum()),X[te]])@b
                for rowidx,val in zip(np.flatnonzero(te),p):
                    predrows.append({"row_index":int(rowidx),"replicate":int(groups[rowidx]),
                      "gamma":float(df.gamma.iloc[rowidx]),"n_validation":int(df.n_validation.iloc[rowidx]),
                      "fold":f,"outcome":name,"model":model,"observed":float(y[rowidx]),"prediction":float(val)})
    pred=pd.DataFrame(predrows);out=a.output_dir.resolve();out.mkdir(parents=True,exist_ok=True)
    pred.to_csv(out/"grouped_cv_predictions.csv",index=False,float_format="%.12g")
    metricrows=[]
    for (outcome,model),g in pred.groupby(["outcome","model"]):
        y=g.observed.to_numpy(float);p=g.prediction.to_numpy(float)
        met=binmetrics(y,p) if outcome.startswith("noncoverage") else linmetrics(y,p)
        metricrows.append({"outcome":outcome,"model":model,"n":len(g),**met})
    metrics=pd.DataFrame(metricrows);metrics.to_csv(out/"grouped_cv_metrics.csv",index=False,float_format="%.12g")
    # Paired cluster bootstrap: resample complete replicate groups and compare models.
    byrep={int(k):g for k,g in pred.groupby("replicate")};ids=np.array(sorted(byrep))
    rng=np.random.default_rng(a.seed+1);bootrows=[]
    for b in range(a.bootstrap_reps):
        parts=[]
        for draw_index,k in enumerate(rng.choice(ids,size=len(ids),replace=True)):
            part=byrep[int(k)].copy();part["bootstrap_instance"]=draw_index;parts.append(part)
        sample=pd.concat(parts,ignore_index=True)
        for outcome,g in sample.groupby("outcome"):
            piv=g.pivot_table(index=["bootstrap_instance","gamma","n_validation","observed"],columns="model",values="prediction").reset_index()
            y=piv.observed.to_numpy(float)
            for m0,m1 in [("condition_only","condition_plus_global_diagnostics"),
                          ("condition_only","condition_plus_gamma_interactions"),
                          ("condition_plus_global_diagnostics","condition_plus_gamma_interactions")]:
                p0=piv[m0].to_numpy(float);p1=piv[m1].to_numpy(float)
                if outcome.startswith("noncoverage"):
                    a0=binmetrics(y,p0);a1=binmetrics(y,p1)
                    bootrows.append({"bootstrap":b,"outcome":outcome,"comparison":m1+" minus "+m0,
                      "brier_difference":a1["brier"]-a0["brier"],"auc_difference":a1["auc"]-a0["auc"],
                      "logloss_difference":a1["logloss"]-a0["logloss"]})
                else:
                    a0=linmetrics(y,p0);a1=linmetrics(y,p1)
                    bootrows.append({"bootstrap":b,"outcome":outcome,"comparison":m1+" minus "+m0,
                      "mae_difference":a1["mae"]-a0["mae"],"rmse_difference":a1["rmse"]-a0["rmse"]})
    boot=pd.DataFrame(bootrows);boot.to_csv(out/"grouped_cv_cluster_bootstrap.csv",index=False,float_format="%.12g")
    ci=[]
    for (outcome,comparison),g in boot.groupby(["outcome","comparison"]):
        row={"outcome":outcome,"comparison":comparison,"bootstrap_reps":a.bootstrap_reps}
        for col in [x for x in g.columns if x not in {"bootstrap","outcome","comparison"}]:
            row[col+"_low"]=float(g[col].quantile(.025));row[col+"_high"]=float(g[col].quantile(.975))
        ci.append(row)
    pd.DataFrame(ci).to_csv(out/"grouped_cv_cluster_bootstrap_intervals.csv",index=False,float_format="%.12g")
    design={"status":"COMPLETED","rows":len(df),"replicate_groups":int(len(uniq)),"folds":a.folds,
      "bootstrap_reps":a.bootstrap_reps,"seed":a.seed,"gamma_values":gammas,
      "models":models,"diagnostics":["log minimum catalogue Kish ESS","log maximum normalized weight"],
      "interactions":"Diagnostic slopes may differ by gamma category; all replicate rows are held out together.",
      "interpretation":"Grouped out-of-sample prediction only; no causal interpretation or universal threshold.",
      "source_csv_sha256":hashlib.sha256(a.paired_csv.read_bytes()).hexdigest()}
    (out/"design.json").write_text(json.dumps(design,indent=2,sort_keys=True)+"\n")
    manifest={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n")
    print(metrics.to_string(index=False));print(pd.DataFrame(ci).to_string(index=False))
if __name__=="__main__":main()
