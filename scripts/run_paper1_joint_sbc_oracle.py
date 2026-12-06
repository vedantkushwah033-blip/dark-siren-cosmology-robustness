#!/usr/bin/env python3
"""Paper 1: joint prior-predictive SBC for the finite-parent selected H0 likelihood."""
from __future__ import annotations
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.special import logsumexp,log_ndtr
from scipy.stats import kstest
from run_paper1_parent_oracle_reconciliation import C_KM_S,draw_detected_distances

def posterior_summary(distances,z,host,sigma,threshold,hgrid):
    means=C_KM_S*z[None,:]/hgrid[:,None]
    logw=np.log(host)-logsumexp(np.log(host))
    logdet=logsumexp(log_ndtr((means-threshold)/sigma)+logw[None,:],axis=1)
    lognum=np.zeros(hgrid.size)
    logconst=np.log(sigma*np.sqrt(2*np.pi))
    for d in distances:
        lp=-0.5*((d-means)/sigma)**2-logconst
        lognum += logsumexp(lp+logw[None,:],axis=1)
    loglike=lognum-len(distances)*logdet
    density=np.exp(loglike-np.max(loglike))
    density/=trapezoid(density,hgrid)
    cdf=np.r_[0.,np.cumsum(.5*(density[1:]+density[:-1])*np.diff(hgrid))]
    cdf/=cdf[-1]
    qs=np.interp([.025,.05,.16,.5,.84,.95,.975],cdf,hgrid)
    return qs,cdf

def wilson(k,n):
    z=1.959963984540054;p=k/n;d=1+z*z/n
    c=(p+z*z/(2*n))/d;h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return c-h,c+h

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("artifact_root",type=Path)
    ap.add_argument("--output-dir",type=Path,required=True)
    ap.add_argument("--parents",type=int,default=10)
    ap.add_argument("--replicates-per-parent",type=int,default=200)
    ap.add_argument("--seed",type=int,default=2026120600)
    ap.add_argument("--h0-points",type=int,default=561)
    ap.add_argument("--h0-min",type=float,default=20.)
    ap.add_argument("--h0-max",type=float,default=300.)
    a=ap.parse_args()
    root=a.artifact_root
    manifest=json.loads((root/"manifest.json").read_text())
    bad=[n for n,h in manifest.items() if not (root/n).is_file() or hashlib.sha256((root/n).read_bytes()).hexdigest()!=h]
    if bad: raise AssertionError(f"source artifact hash mismatch: {bad[:10]}")
    out=a.output_dir;out.mkdir(parents=True,exist_ok=True)
    hgrid=np.linspace(a.h0_min,a.h0_max,a.h0_points)
    rows=[]
    for rep in range(a.parents):
        cell=f"gp0_n100_r{rep:03d}";base=root/"replicates"/cell
        cfg=json.loads((base/"config.json").read_text())
        parent=pd.read_csv(base/"truth"/"analysis_parent_truth.csv")
        z=parent.redshift.to_numpy(float);gen=cfg["analysis_generator_config"]
        zmin,zmax=map(float,gen["redshift_domain"])
        sigma=float(gen["sigma_mpc"]);threshold=float(gen["detection_threshold_mpc"])
        nev=int(gen["n_detected_events"]);host=1.+1.5*(z-zmin)/(zmax-zmin)
        rng=np.random.default_rng(a.seed+rep)
        for sim in range(a.replicates_per_parent):
            h0=float(rng.uniform(a.h0_min,a.h0_max))
            d=draw_detected_distances(rng,z,host,h0,sigma,threshold,nev)
            q,cdf=posterior_summary(d,z,host,sigma,threshold,hgrid)
            pit=float(np.interp(h0,hgrid,cdf))
            rows.append({
                "parent_replicate":rep,"event_replicate":sim,"h0_true":h0,
                "posterior_median":float(q[3]),"posterior_cdf_at_truth":pit,
                "q025":float(q[0]),"q05":float(q[1]),"q16":float(q[2]),
                "q84":float(q[4]),"q95":float(q[5]),"q975":float(q[6]),
                "covered68":int(q[2]<=h0<=q[4]),"covered90":int(q[1]<=h0<=q[5]),
                "covered95":int(q[0]<=h0<=q[6]),"n_events":nev,"seed":a.seed+rep
            })
    df=pd.DataFrame(rows);df.to_csv(out/"sbc_replicates.csv",index=False)
    ps=df.groupby("parent_replicate").agg(
        n=("h0_true","size"),pit_mean=("posterior_cdf_at_truth","mean"),
        coverage68=("covered68","mean"),coverage90=("covered90","mean"),
        coverage95=("covered95","mean"),mean_bias=("posterior_median",lambda x:0.0)
    ).reset_index()
    # Replace the placeholder with the true per-parent posterior-median bias.
    bias=df.assign(median_bias=df.posterior_median-df.h0_true).groupby("parent_replicate").median_bias.mean()
    ps["mean_bias"]=ps.parent_replicate.map(bias)
    ps.to_csv(out/"sbc_parent_summary.csv",index=False)
    pit=df.posterior_cdf_at_truth.to_numpy();ks=kstest(pit,"uniform")
    n=len(df);coverage={}
    for level,col in [("68","covered68"),("90","covered90"),("95","covered95")]:
        k=int(df[col].sum());lo,hi=wilson(k,n)
        coverage[level]={"covered":k,"n":n,"rate":k/n,"wilson95":[lo,hi]}
    cluster=ps.coverage68.std(ddof=1)/np.sqrt(len(ps))
    summary={
      "status":"COMPLETED","design":"Joint prior-predictive simulation-based calibration; H0 drawn from the same uniform prior used in inference.",
      "parents":a.parents,"replicates_per_parent":a.replicates_per_parent,"total_replicates":n,
      "events_per_replicate":nev,"h0_prior":"Uniform(20,300) km s^-1 Mpc^-1",
      "h0_grid_points":a.h0_points,"h0_grid_spacing":float(np.diff(hgrid)[0]),
      "posterior_cdf_pit_mean":float(pit.mean()),"posterior_cdf_pit_variance":float(pit.var(ddof=1)),
      "posterior_cdf_pit_ks_statistic":float(ks.statistic),"posterior_cdf_pit_ks_pvalue":float(ks.pvalue),
      "coverage":coverage,"coverage68_parent_cluster_se":float(cluster),
      "mean_posterior_median_bias":float((df.posterior_median-df.h0_true).mean()),
      "rmse_posterior_median":float(np.sqrt(np.mean((df.posterior_median-df.h0_true)**2))),
      "interpretation":"SBC PIT is evaluated by the posterior CDF at each prior-drawn true H0. This is distinct from fixed-truth frequentist coverage."
    }
    (out/"sbc_summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True))
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file() and p.name!="manifest.json"}
    (out/"manifest.json").write_text(json.dumps(hashes,indent=2,sort_keys=True))
    print(json.dumps(summary,indent=2))
if __name__=="__main__":main()
