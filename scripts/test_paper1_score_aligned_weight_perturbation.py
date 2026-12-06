#!/usr/bin/env python3
"""Numerically verify the first-order score-aligned host-weight perturbation."""
from __future__ import annotations
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd

def loglik(p,K,S):
    # K has shape (events, galaxies); S has shape (galaxies,).
    return float(np.log(K@p).sum()-K.shape[0]*np.log(S@p))

def weighted_norm(p,x):
    return float(np.sqrt(np.dot(p,x*x)))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--seed",type=int,default=2026121401)
    a=ap.parse_args()
    rng=np.random.default_rng(a.seed)
    n=80;J=4;nh=12
    p=np.ones(n)/n
    K=np.exp(rng.normal(-2,.8,size=(J,nh,n)))
    S=rng.uniform(.05,.7,size=(nh,n))
    hidx=6;k=K[:,hidx,:];s=S[hidx,:]
    N=k@p;A=s@p
    g=(k/N[:,None]).sum(axis=0)-J*s/A
    mean_g=float(np.dot(p,g))
    base=loglik(p,k,s)
    raw=rng.normal(size=n);raw-=np.dot(p,raw);raw/=np.max(np.abs(raw))
    scale_rows=[];scales=[.1,.05,.025,.0125,.00625]
    residuals=[]
    for scale in scales:
        p_hat=p*(1+scale*raw);p_hat/=p_hat.sum()
        eps=p_hat/p-1
        exact=loglik(p_hat,k,s)-base
        linear=float(np.dot(p*eps,g))
        residual=abs(exact-linear);residuals.append(residual)
        scale_rows.append({"raw_perturbation_scale":scale,"max_abs_normalized_error":float(np.max(np.abs(eps))),
          "exact_loglik_change":exact,"first_order_change":linear,"absolute_remainder":residual})
    slope=float(np.polyfit(np.log(scales),np.log(residuals),1)[0])
    # Construct equal-norm, orthogonal and aligned perturbations.
    rng2=np.random.default_rng(a.seed+1)
    v0=rng2.normal(size=n);v0-=np.dot(p,v0)
    v=v0-(np.dot(p*v0,g)/np.dot(p*g,g))*g
    v-=np.dot(p,v)
    target_norm=.03
    eps_aligned=target_norm*g/weighted_norm(p,g)
    eps_orthogonal=target_norm*v/weighted_norm(p,v)
    def evaluate(eps):
        p_hat=p*(1+eps);p_hat/=p_hat.sum()
        actual_eps=p_hat/p-1
        exact=loglik(p_hat,k,s)-base
        linear=float(np.dot(p*actual_eps,g))
        ess=float(1/np.sum(p_hat**2))
        return {"exact_loglik_change":exact,"first_order_score_alignment":linear,
          "absolute_score_alignment":abs(linear),"kish_ess":ess,
          "weighted_error_norm":weighted_norm(p,actual_eps),
          "max_abs_relative_weight_error":float(np.max(np.abs(actual_eps)))}
    aligned=evaluate(eps_aligned);orthogonal=evaluate(eps_orthogonal)
    ess_relative_difference=abs(aligned["kish_ess"]-orthogonal["kish_ess"])/aligned["kish_ess"]
    summary={"status":"PASS","seed":a.seed,"n_galaxies":n,"n_events":J,"h0_grid_index":hidx,
      "weighted_mean_sensitivity":mean_g,"first_order_remainder_loglog_slope":slope,
      "same_ess_relative_difference":ess_relative_difference,
      "aligned_to_orthogonal_abs_loglik_change_ratio":abs(aligned["exact_loglik_change"])/max(abs(orthogonal["exact_loglik_change"]),1e-15),
      "aligned_perturbation":aligned,"orthogonal_perturbation":orthogonal,
      "interpretation":"At equal weighted error norm and equal Kish ESS, perturbations aligned with the event/selection sensitivity profile can change the selected log likelihood substantially more than orthogonal perturbations. ESS is therefore not a sufficient statistic for downstream H0 impact."}
    if abs(mean_g)>1e-10:raise AssertionError("sensitivity profile should have zero p-weighted mean")
    if not 1.8<slope<2.2:raise AssertionError(f"first-order remainder did not scale quadratically: slope={slope}")
    if ess_relative_difference>1e-10:raise AssertionError("equal-norm perturbations should have equal ESS for uniform p")
    if abs(aligned["exact_loglik_change"])<100*abs(orthogonal["exact_loglik_change"]):
        raise AssertionError("score-aligned perturbation should dominate orthogonal perturbation")
    out=a.output_dir.resolve();out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(scale_rows).to_csv(out/"first_order_remainder_scaling.csv",index=False,float_format="%.12g")
    (out/"equal_ess_direction_comparison.json").write_text(json.dumps({"aligned":aligned,"orthogonal":orthogonal},indent=2,sort_keys=True)+"\n")
    (out/"summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    manifest={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n")
    print(json.dumps(summary,indent=2))
if __name__=="__main__":main()
