#!/usr/bin/env python3
"""Paper 1 score-aligned host-weight error and posterior-shift audit.

Reconstructs the first-order perturbation profile from the finite parent,
catalogue, validation-posterior quadrature and event data in each cell. The
score diagnostic is oracle-known in simulation and is not an observed-data
estimator. All replicate groups are held out together in predictive tests.
"""
from __future__ import annotations
import argparse,hashlib,json,re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit,logsumexp,log_ndtr,ndtr
from scipy.stats import norm

def verified_bytes(root,manifest,relative):
    path=root/relative
    if not path.is_file():raise FileNotFoundError(path)
    data=path.read_bytes()
    expected=manifest.get(relative)
    if expected is None:raise KeyError(f"{relative} absent from source manifest")
    actual=hashlib.sha256(data).hexdigest()
    if actual!=expected:raise AssertionError(f"SHA-256 mismatch for {relative}")
    return data

def posterior_summary(grid,loglike):
    density=np.exp(loglike-np.max(loglike))
    area=float(np.trapezoid(density,grid))
    if not np.isfinite(area) or area<=0:raise ArithmeticError("posterior normalization failed")
    density/=area
    cdf=np.r_[0.0,np.cumsum(.5*(density[1:]+density[:-1])*np.diff(grid))]
    cdf/=cdf[-1]
    median=float(np.interp(.5,cdf,grid))
    mean=float(np.trapezoid(grid*density,grid))
    return density,median,mean

def score_profile(root,manifest,cell_id,ledger_row):
    prefix=f"replicates/{cell_id}/"
    names={
      "config":"config.json",
      "parent":"truth/analysis_parent_truth.csv",
      "catalogue":"observable/analysis_catalogue.csv",
      "events":"observable/gw_events_observed.csv",
      "quadrature":"inclusion_quadrature_order_5.csv",
      "selected":"selected_likelihood_order_5.csv",
      "posterior":"h0_posterior_density_by_order.csv",
    }
    raw={k:verified_bytes(root,manifest,prefix+v) for k,v in names.items()}
    cfg=json.loads(raw["config"])
    parent=pd.read_csv(__import__("io").BytesIO(raw["parent"]))
    catalogue=pd.read_csv(__import__("io").BytesIO(raw["catalogue"]))
    events=pd.read_csv(__import__("io").BytesIO(raw["events"]))
    quadrature=pd.read_csv(__import__("io").BytesIO(raw["quadrature"]))
    selected=pd.read_csv(__import__("io").BytesIO(raw["selected"]))
    posterior=pd.read_csv(__import__("io").BytesIO(raw["posterior"]))
    gen=cfg["analysis_generator_config"];inf=cfg["inference"]
    z=parent.redshift.to_numpy(float);zc=catalogue.redshift.to_numpy(float)
    zmin,zmax=map(float,gen["redshift_domain"])
    base=1.+1.5*(z-zmin)/(zmax-zmin)
    base_cat=1.+1.5*(zc-zmin)/(zmax-zmin)
    p=base/base.sum()
    distance=events.distance_mpc.to_numpy(float)
    sigma=float(gen["sigma_mpc"]);threshold=float(gen["detection_threshold_mpc"])
    hgrid=np.sort(selected.H0.unique())
    coords=inf["coefficient_coordinates"]
    xcat=(zc-float(coords["center"]))/float(coords["scale"])
    id_to_index={int(v):i for i,v in enumerate(parent.object_id)}
    qbar=np.zeros(len(parent));qweights=quadrature.posterior_weight.to_numpy(float)
    node_ess=[];node_max=[]
    for _,node in quadrature.iterrows():
        pi=expit(float(node.theta_0)+float(node.theta_1)*xcat)
        raw_weight=base_cat/pi
        qcat=raw_weight/raw_weight.sum()
        q=np.zeros(len(parent))
        for oid,w in zip(catalogue.object_id,qcat):
            q[id_to_index[int(oid)]]=w
        qbar+=float(node.posterior_weight)*q
        node_ess.append(1./float(np.sum(qcat*qcat)))
        node_max.append(float(qcat.max()))
    dp=qbar-p
    means=299792.458*z[None,:]/hgrid[:,None]
    logp=np.log(p)
    log_numerators=[];d_numerators=[]
    for d in distance:
        kernel=norm.pdf(d,loc=means,scale=sigma)
        numerator=kernel@p
        delta_numerator=kernel@dp
        log_numerators.append(np.log(numerator))
        d_numerators.append(delta_numerator/numerator)
    selection=ndtr((means-threshold)/sigma)
    alpha=selection@p
    delta_alpha=(selection@dp)/alpha
    oracle_loglike=np.sum(log_numerators,axis=0)-len(distance)*np.log(alpha)
    # First-order delta log-likelihood induced by the posterior-mean host-weight perturbation.
    score_profile=np.sum(np.stack(d_numerators),axis=0)-len(distance)*delta_alpha
    ipw_loglike=selected.groupby("H0").marginal_log_likelihood.first().reindex(hgrid).to_numpy(float)
    if np.any(~np.isfinite(ipw_loglike)):raise ArithmeticError(f"non-finite IPW marginal likelihood in {cell_id}")
    exact_delta=ipw_loglike-oracle_loglike
    oracle_density,oracle_median,oracle_mean=posterior_summary(hgrid,oracle_loglike)
    ipw_density,ipw_median,ipw_mean=posterior_summary(hgrid,ipw_loglike)
    stored_density=posterior.set_index("H0").reindex(hgrid).density_order_5.to_numpy(float)
    density_error=float(np.max(np.abs(stored_density-ipw_density)))
    mean_score=float(np.trapezoid(oracle_density*score_profile,hgrid))
    mean_exact=float(np.trapezoid(oracle_density*exact_delta,hgrid))
    cov_score=float(np.trapezoid((hgrid-oracle_mean)*(score_profile-mean_score)*oracle_density,hgrid))
    cov_exact=float(np.trapezoid((hgrid-oracle_mean)*(exact_delta-mean_exact)*oracle_density,hgrid))
    corr=float(np.corrcoef(score_profile,exact_delta)[0,1])
    gamma=float(gen["catalogue_selection"]["gamma"])
    nval=int(cfg["validation_generator_config"]["n_validation"])
    return {
      "cell_id":cell_id,"replicate":int(ledger_row.replicate),"gamma":gamma,"n_validation":nval,
      "n_parent":len(parent),"n_catalogue":len(catalogue),"n_events":len(events),
      "score_shift_prediction":cov_score,"exact_delta_covariance":cov_exact,
      "actual_posterior_mean_shift":ipw_mean-oracle_mean,
      "actual_posterior_median_shift":ipw_median-oracle_median,
      "score_prediction_error":cov_score-(ipw_mean-oracle_mean),
      "exact_covariance_error":cov_exact-(ipw_mean-oracle_mean),
      "score_profile_correlation_with_exact_delta":corr,
      "score_profile_mean_absolute_error":float(np.mean(np.abs(score_profile-exact_delta))),
      "score_profile_at_true_h0":float(np.interp(float(gen["h0_true_km_s_mpc"]),hgrid,score_profile)),
      "exact_delta_at_true_h0":float(np.interp(float(gen["h0_true_km_s_mpc"]),hgrid,exact_delta)),
      "posterior_mean_host_l1_error":float(np.abs(dp).sum()),
      "posterior_mean_host_ess":float(1./np.sum(qbar*qbar)),
      "posterior_mean_host_max_weight":float(qbar.max()),
      "quadrature_mean_ess":float(np.dot(qweights,node_ess)),
      "quadrature_mean_max_weight":float(np.dot(qweights,node_max)),
      "min_catalogue_kish_ess":float(ledger_row.min_catalogue_kish_ess),
      "max_normalized_weight":float(ledger_row.max_normalized_weight),
      "ipw_median":ipw_median,"oracle_median":oracle_median,
      "ipw_mean":ipw_mean,"oracle_mean":oracle_mean,
      "posterior_density_reconstruction_error":density_error,
    }

def folds_by_group(groups,n_splits,seed):
    unique=np.unique(groups)
    if len(unique)<n_splits:raise ValueError("insufficient replicate groups")
    rng=np.random.default_rng(seed);unique=unique.copy();rng.shuffle(unique)
    mapping={g:i%n_splits for i,g in enumerate(unique)}
    return np.array([mapping[g] for g in groups],int)

def ridge_fit(X,y,lam):
    X1=np.column_stack([np.ones(len(X)),X]);pen=np.eye(X1.shape[1])*lam;pen[0,0]=0
    return np.linalg.solve(X1.T@X1+pen,X1.T@np.asarray(y,float))

def regression_metrics(y,p):
    e=np.asarray(p)-np.asarray(y)
    return {"mae":float(np.mean(np.abs(e))),"rmse":float(np.sqrt(np.mean(e*e))),
            "r2":float(1-np.sum(e*e)/np.sum((y-np.mean(y))**2))}

def grouped_cv(df,folds,bootstrap_reps,seed,lam):
    keys=df.gamma.astype(str)+"|"+df.n_validation.astype(str)
    categories=sorted(keys.unique())
    cond=np.column_stack([(keys==k).to_numpy(float) for k in categories[1:]])
    raw={
      "weight":np.column_stack([np.log(df.min_catalogue_kish_ess.to_numpy(float)),
                                np.log(df.max_normalized_weight.to_numpy(float))]),
      "score":df.score_shift_prediction.to_numpy(float)[:,None],
      "exact":df.exact_delta_covariance.to_numpy(float)[:,None],
    }
    models={
      "condition_only":[],
      "condition_plus_ess_maxweight":[],
      "condition_plus_score_alignment":[],
      "condition_plus_ess_maxweight_and_score":[],
      "condition_plus_exact_delta_covariance":[],
    }
    targets=["actual_posterior_mean_shift","actual_posterior_median_shift"]
    groups=df.replicate.to_numpy(int);fold_id=folds_by_group(groups,folds,seed)
    pred_rows=[]
    for f in range(folds):
        tr=fold_id!=f;te=~tr
        standardized={}
        for name,X in raw.items():
            mu=X[tr].mean(axis=0);sd=X[tr].std(axis=0);sd=np.where(sd>0,sd,1.)
            standardized[name]=(X-mu)/sd
        feature_sets={
          "condition_only":cond,
          "condition_plus_ess_maxweight":np.column_stack([cond,standardized["weight"]]),
          "condition_plus_score_alignment":np.column_stack([cond,standardized["score"]]),
          "condition_plus_ess_maxweight_and_score":np.column_stack([cond,standardized["weight"],standardized["score"]]),
          "condition_plus_exact_delta_covariance":np.column_stack([cond,standardized["exact"]]),
        }
        for target in targets:
            y=df[target].to_numpy(float)
            for model,X in feature_sets.items():
                beta=ridge_fit(X[tr],y[tr],lam)
                pred=np.column_stack([np.ones(te.sum()),X[te]])@beta
                for idx,value in zip(np.flatnonzero(te),pred):
                    pred_rows.append({"row_index":int(idx),"replicate":int(groups[idx]),
                      "gamma":float(df.gamma.iloc[idx]),"n_validation":int(df.n_validation.iloc[idx]),
                      "fold":f,"target":target,"model":model,"observed":float(y[idx]),"prediction":float(value)})
    pred=pd.DataFrame(pred_rows)
    metric_rows=[]
    for (target,model),g in pred.groupby(["target","model"]):
        metric_rows.append({"target":target,"model":model,"n":len(g),
          **regression_metrics(g.observed.to_numpy(),g.prediction.to_numpy())})
    metrics=pd.DataFrame(metric_rows)
    byrep={int(k):g for k,g in pred.groupby("replicate")};ids=np.array(sorted(byrep))
    rng=np.random.default_rng(seed+1);boot_rows=[]
    comparisons=[
      ("condition_only","condition_plus_ess_maxweight"),
      ("condition_only","condition_plus_score_alignment"),
      ("condition_plus_ess_maxweight","condition_plus_ess_maxweight_and_score"),
      ("condition_only","condition_plus_ess_maxweight_and_score"),
      ("condition_only","condition_plus_exact_delta_covariance"),
    ]
    for b in range(bootstrap_reps):
        parts=[]
        for instance,k in enumerate(rng.choice(ids,size=len(ids),replace=True)):
            x=byrep[int(k)].copy();x["bootstrap_instance"]=instance;parts.append(x)
        sample=pd.concat(parts,ignore_index=True)
        for target,g in sample.groupby("target"):
            piv=g.pivot_table(index=["bootstrap_instance","gamma","n_validation","observed"],columns="model",values="prediction").reset_index()
            y=piv.observed.to_numpy(float)
            for m0,m1 in comparisons:
                a=regression_metrics(y,piv[m0].to_numpy(float))
                bmet=regression_metrics(y,piv[m1].to_numpy(float))
                boot_rows.append({"bootstrap":b,"target":target,"comparison":m1+" minus "+m0,
                  "mae_difference":bmet["mae"]-a["mae"],"rmse_difference":bmet["rmse"]-a["rmse"],
                  "r2_difference":bmet["r2"]-a["r2"]})
    boot=pd.DataFrame(boot_rows);ci=[]
    for (target,comparison),g in boot.groupby(["target","comparison"]):
        r={"target":target,"comparison":comparison,"bootstrap_reps":bootstrap_reps}
        for col in ["mae_difference","rmse_difference","r2_difference"]:
            r[col+"_low"]=float(g[col].quantile(.025));r[col+"_high"]=float(g[col].quantile(.975))
        ci.append(r)
    return pred,metrics,boot,pd.DataFrame(ci)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--artifact-root",type=Path,required=True)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--folds",type=int,default=5)
    ap.add_argument("--bootstrap-reps",type=int,default=2000)
    ap.add_argument("--seed",type=int,default=2026121501)
    ap.add_argument("--ridge-penalty",type=float,default=1.0)
    a=ap.parse_args()
    root=a.artifact_root.resolve()
    manifest=json.loads((root/"manifest.json").read_text())
    ledger_bytes=verified_bytes(root,manifest,"replicate_ledger.csv")
    ledger=pd.read_csv(__import__("io").BytesIO(ledger_bytes))
    rows=[]
    for _,r in ledger[ledger.status=="SUCCESS"].iterrows():
        rows.append(score_profile(root,manifest,str(r.cell_id),r))
    df=pd.DataFrame(rows)
    if len(df)==0:raise RuntimeError("no successful cells were score-profiled")
    pred,metrics,boot,ci=grouped_cv(df,a.folds,a.bootstrap_reps,a.seed,a.ridge_penalty)
    out=a.output_dir.resolve();out.mkdir(parents=True,exist_ok=True)
    df.to_csv(out/"score_alignment_cell_results.csv",index=False,float_format="%.12g")
    pred.to_csv(out/"score_alignment_grouped_cv_predictions.csv",index=False,float_format="%.12g")
    metrics.to_csv(out/"score_alignment_grouped_cv_metrics.csv",index=False,float_format="%.12g")
    boot.to_csv(out/"score_alignment_grouped_cv_bootstrap.csv",index=False,float_format="%.12g")
    ci.to_csv(out/"score_alignment_grouped_cv_bootstrap_intervals.csv",index=False,float_format="%.12g")
    design={"status":"COMPLETED","successful_cells":len(df),"replicate_groups":int(df.replicate.nunique()),
      "folds":a.folds,"bootstrap_reps":a.bootstrap_reps,"seed":a.seed,"ridge_penalty":a.ridge_penalty,
      "source_artifact_manifest_entries":len(manifest),
      "score_alignment":"First-order log-likelihood perturbation profile integrated against the oracle H0 posterior to predict the IPW-minus-oracle posterior mean shift.",
      "models":["condition only","condition + min ESS/max weight","condition + score alignment","condition + ESS/max weight + score alignment","condition + exact log-likelihood perturbation covariance (oracle benchmark)"],
      "validation":"Grouped CV and replicate-cluster bootstrap keep all condition rows from a replicate together.",
      "limitations":"The score diagnostic uses the known finite-parent oracle distribution and is an oracle diagnostic in simulation, not a directly observed-data estimator.",
      "source_artifact_root":str(root)}
    (out/"design.json").write_text(json.dumps(design,indent=2,sort_keys=True)+"\n")
    output_manifest={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(output_manifest,indent=2,sort_keys=True)+"\n")
    print(metrics.to_string(index=False));print(ci.to_string(index=False));print(json.dumps(design,indent=2))
if __name__=="__main__":main()
