#!/usr/bin/env python3
"""Group-held-out validation of Paper 1 weight diagnostics.

Compares a condition-only baseline (gamma x validation-size cell indicators)
with the same model augmented by log Kish ESS and log maximum normalized
weight. All rows from a parent/event replicate are kept in the same fold.
Associations are predictive diagnostics only, not causal effects.
"""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata

def auc_score(y,p):
    y=np.asarray(y,int);p=np.asarray(p,float)
    n1=int(y.sum());n0=len(y)-n1
    if n1==0 or n0==0:return float("nan")
    ranks=rankdata(p)
    return float((ranks[y==1].sum()-n1*(n1+1)/2)/(n1*n0))

def fit_logistic(X,y,lam=1.0):
    X1=np.column_stack([np.ones(len(X)),X]);y=np.asarray(y,float)
    def objective(beta):
        eta=X1@beta
        loss=np.logaddexp(0,eta).sum()-np.dot(y,eta)+.5*lam*np.dot(beta[1:],beta[1:])
        grad=X1.T@(expit(eta)-y);grad[1:]+=lam*beta[1:]
        return loss,grad
    res=minimize(objective,np.zeros(X1.shape[1]),jac=True,method="L-BFGS-B")
    if not res.success and not np.isfinite(res.fun):
        raise RuntimeError(f"logistic fit failed: {res.message}")
    return res.x

def fit_ridge(X,y,lam=1.0):
    X1=np.column_stack([np.ones(len(X)),X]);pen=np.eye(X1.shape[1])*lam;pen[0,0]=0
    return np.linalg.solve(X1.T@X1+pen,X1.T@np.asarray(y,float))

def grouped_folds(groups,n_splits,seed):
    unique=np.unique(groups)
    if len(unique)<n_splits:raise ValueError("not enough replicate groups for grouped CV")
    rng=np.random.default_rng(seed);unique=unique.copy();rng.shuffle(unique)
    assignments={g:i%n_splits for i,g in enumerate(unique)}
    fold=np.array([assignments[g] for g in groups],int)
    return fold

def binary_metrics(y,p):
    y=np.asarray(y,int);p=np.clip(np.asarray(p,float),1e-8,1-1e-8)
    return {"brier":float(np.mean((p-y)**2)),"auc":auc_score(y,p),
            "logloss":float(-np.mean(y*np.log(p)+(1-y)*np.log(1-p)))}

def continuous_metrics(y,p):
    e=np.asarray(p,float)-np.asarray(y,float)
    return {"mae":float(np.mean(np.abs(e))),"rmse":float(np.sqrt(np.mean(e**2)))}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--paired-csv",type=Path,required=True)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--folds",type=int,default=5)
    ap.add_argument("--bootstrap-reps",type=int,default=2000)
    ap.add_argument("--seed",type=int,default=2026121101)
    ap.add_argument("--ridge-penalty",type=float,default=1.0)
    a=ap.parse_args()
    df=pd.read_csv(a.paired_csv)
    required={"replicate","gamma","n_validation","status","min_catalogue_kish_ess",
      "max_normalized_weight","bias_difference_ipw_minus_oracle","covered68","covered90","covered95"}
    missing=required-set(df.columns)
    if missing:raise ValueError(f"paired CSV missing columns: {sorted(missing)}")
    df=df[df.status=="SUCCESS"].copy().reset_index(drop=True)
    if df.empty:raise ValueError("no successful paired rows")
    if (df[["min_catalogue_kish_ess","max_normalized_weight"]].to_numpy(float)<=0).any():
        raise ValueError("ESS and maximum normalized weight must be positive")
    # Six known experimental strata are represented as fixed condition indicators.
    keys=df.gamma.astype(str)+"|"+df.n_validation.astype(str)
    categories=sorted(keys.unique())
    dummies=np.column_stack([(keys==k).to_numpy(float) for k in categories[1:]])
    raw_diag=np.column_stack([np.log(df.min_catalogue_kish_ess.to_numpy(float)),
                              np.log(df.max_normalized_weight.to_numpy(float))])
    groups=df.replicate.to_numpy(int)
    fold=grouped_folds(groups,a.folds,a.seed)
    targets={
      "noncoverage68":1-df.covered68.to_numpy(int),
      "noncoverage90":1-df.covered90.to_numpy(int),
      "noncoverage95":1-df.covered95.to_numpy(int),
      "absolute_median_bias_difference":np.abs(df.bias_difference_ipw_minus_oracle.to_numpy(float))
    }
    pred_rows=[]
    for f in range(a.folds):
        test=fold==f;train=~test
        if not test.any() or not train.any():raise AssertionError("empty CV fold")
        mu=raw_diag[train].mean(axis=0);sd=raw_diag[train].std(axis=0);sd=np.where(sd>0,sd,1.)
        diag=(raw_diag-mu)/sd
        X0=dummies;X1=np.column_stack([dummies,diag])
        for name,y in targets.items():
            if name.startswith("noncoverage"):
                b0=fit_logistic(X0[train],y[train],a.ridge_penalty)
                b1=fit_logistic(X1[train],y[train],a.ridge_penalty)
                p0=expit(np.column_stack([np.ones(test.sum()),X0[test]])@b0)
                p1=expit(np.column_stack([np.ones(test.sum()),X1[test]])@b1)
            else:
                b0=fit_ridge(X0[train],y[train],a.ridge_penalty)
                b1=fit_ridge(X1[train],y[train],a.ridge_penalty)
                p0=np.column_stack([np.ones(test.sum()),X0[test]])@b0
                p1=np.column_stack([np.ones(test.sum()),X1[test]])@b1
            ix=np.flatnonzero(test)
            for k,rowidx in enumerate(ix):
                pred_rows.append({"row_index":int(rowidx),"replicate":int(groups[rowidx]),
                  "gamma":float(df.gamma.iloc[rowidx]),"n_validation":int(df.n_validation.iloc[rowidx]),
                  "fold":f,"outcome":name,"observed":float(y[rowidx]),
                  "condition_only_prediction":float(p0[k]),
                  "condition_plus_diagnostics_prediction":float(p1[k])})
    pred=pd.DataFrame(pred_rows)
    out=a.output_dir.resolve();out.mkdir(parents=True,exist_ok=True)
    pred.to_csv(out/"grouped_cv_predictions.csv",index=False,float_format="%.12g")
    metric_rows=[]
    for name,g in pred.groupby("outcome"):
        y=g.observed.to_numpy(float);p0=g.condition_only_prediction.to_numpy(float);p1=g.condition_plus_diagnostics_prediction.to_numpy(float)
        if name.startswith("noncoverage"):
            m0=binary_metrics(y,p0);m1=binary_metrics(y,p1)
            metric_rows.append({"outcome":name,"n":len(g),"baseline_brier":m0["brier"],"augmented_brier":m1["brier"],
              "brier_difference_augmented_minus_baseline":m1["brier"]-m0["brier"],
              "baseline_auc":m0["auc"],"augmented_auc":m1["auc"],"auc_difference":m1["auc"]-m0["auc"],
              "baseline_logloss":m0["logloss"],"augmented_logloss":m1["logloss"],
              "logloss_difference":m1["logloss"]-m0["logloss"]})
        else:
            m0=continuous_metrics(y,p0);m1=continuous_metrics(y,p1)
            metric_rows.append({"outcome":name,"n":len(g),"baseline_mae":m0["mae"],"augmented_mae":m1["mae"],
              "mae_difference_augmented_minus_baseline":m1["mae"]-m0["mae"],
              "baseline_rmse":m0["rmse"],"augmented_rmse":m1["rmse"],
              "rmse_difference":m1["rmse"]-m0["rmse"]})
    metrics=pd.DataFrame(metric_rows);metrics.to_csv(out/"grouped_cv_metrics.csv",index=False,float_format="%.12g")
    # Paired cluster bootstrap over replicate IDs, preserving all six condition rows.
    pred_groups={int(k):g for k,g in pred.groupby("replicate")}
    ids=np.array(sorted(pred_groups));rng=np.random.default_rng(a.seed+1);boot_rows=[]
    for b in range(a.bootstrap_reps):
        draw=rng.choice(ids,size=len(ids),replace=True)
        sample=pd.concat([pred_groups[int(k)] for k in draw],ignore_index=True)
        for name,g in sample.groupby("outcome"):
            y=g.observed.to_numpy(float);p0=g.condition_only_prediction.to_numpy(float);p1=g.condition_plus_diagnostics_prediction.to_numpy(float)
            if name.startswith("noncoverage"):
                m0=binary_metrics(y,p0);m1=binary_metrics(y,p1)
                boot_rows.append({"bootstrap":b,"outcome":name,"brier_difference":m1["brier"]-m0["brier"],
                    "auc_difference":m1["auc"]-m0["auc"],"logloss_difference":m1["logloss"]-m0["logloss"]})
            else:
                m0=continuous_metrics(y,p0);m1=continuous_metrics(y,p1)
                boot_rows.append({"bootstrap":b,"outcome":name,"mae_difference":m1["mae"]-m0["mae"],
                    "rmse_difference":m1["rmse"]-m0["rmse"]})
    boot=pd.DataFrame(boot_rows);boot.to_csv(out/"grouped_cv_cluster_bootstrap.csv",index=False,float_format="%.12g")
    ci_rows=[]
    for name,g in boot.groupby("outcome"):
        row={"outcome":name,"bootstrap_reps":a.bootstrap_reps}
        for col in [c for c in g.columns if c not in {"bootstrap","outcome"}]:
            row[f"{col}_low"]=float(g[col].quantile(.025))
            row[f"{col}_high"]=float(g[col].quantile(.975))
        ci_rows.append(row)
    ci=pd.DataFrame(ci_rows);ci.to_csv(out/"grouped_cv_cluster_bootstrap_intervals.csv",index=False,float_format="%.12g")
    design={"status":"COMPLETED","rows":len(df),"replicate_groups":int(df.replicate.nunique()),
      "folds":a.folds,"bootstrap_reps":a.bootstrap_reps,"seed":a.seed,
      "features":"Six condition-cell indicators; augmented model adds standardized log(min catalogue Kish ESS) and log(max normalized weight), standardized within training fold.",
      "validation":"Grouped cross-validation: all rows sharing a parent/event replicate are assigned to one fold; group bootstrap preserves replicate clusters.",
      "interpretation":"Incremental out-of-sample predictive value of two diagnostics over known condition labels. Predictive association only; not causal and not a universal diagnostic threshold.",
      "source_csv_sha256":hashlib.sha256(a.paired_csv.read_bytes()).hexdigest()}
    (out/"design.json").write_text(json.dumps(design,indent=2,sort_keys=True)+"\n")
    manifest={str(p.relative_to(out)):hashlib.sha256(p.read_bytes()).hexdigest()
      for p in sorted(out.rglob("*")) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n")
    print(metrics.to_string(index=False));print(ci.to_string(index=False));print(json.dumps(design,indent=2))
if __name__=="__main__":main()
