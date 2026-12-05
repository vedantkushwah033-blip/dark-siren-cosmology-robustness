#!/usr/bin/env python3
"""Exact shared-latent-PPP marginal likelihood pilot for Paper 3.

The missing galaxy population is one shared Poisson point-process realization
for all GW events. Its catalogue is analytically marginalized using the PPP
factorial moment identity and the random total-population denominator.
Synthetic redshift-only benchmark; not real GW data.
"""
from __future__ import annotations
import argparse, csv, gzip, hashlib, itertools, json, math, platform, time
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.special import expit, gammaln, logsumexp
from scipy.stats import norm, poisson

C_KM_S=299792.458
Z_MIN,Z_MAX=0.01,0.25
LAMBDA_TRUE=1200.0
ALPHA_TRUE,BETA_TRUE=0.8,-1.4
H0_TRUE=70.0
N_EVENTS=4

def redshift_pdf(z):
    return 3.0*np.asarray(z)**2/(Z_MAX**3-Z_MIN**3)

def distance_base(z,omega_m=0.3):
    zg=np.linspace(0.0,Z_MAX,3001)
    inv=1.0/np.sqrt(omega_m*(1+zg)**3+(1-omega_m))
    integ=np.concatenate([[0.0],np.cumsum(0.5*(inv[1:]+inv[:-1])*np.diff(zg))])
    return (1+np.asarray(z))*(C_KM_S/70.0)*np.interp(z,zg,integ)

def partitions(items):
    """Generate each set partition exactly once, with canonical block order."""
    items=tuple(items)
    if not items:
        yield ()
        return
    first=items[0]
    for rest in partitions(items[1:]):
        yield ((first,),)+rest
        for j in range(len(rest)):
            yield rest[:j]+((first,)+rest[j],)+rest[j+1:]

def simulate(seed,n_events=N_EVENTS):
    rng=np.random.default_rng(seed)
    n=int(rng.poisson(LAMBDA_TRUE))
    u=rng.uniform(size=n)
    z=(Z_MIN**3+u*(Z_MAX**3-Z_MIN**3))**(1/3)
    x=2*(z-Z_MIN)/(Z_MAX-Z_MIN)-1
    pin=expit(ALPHA_TRUE+BETA_TRUE*x)
    observed=rng.uniform(size=n)<pin
    hosts=rng.integers(0,n,size=n_events)
    zh=z[hosts]
    dtrue=distance_base(zh)*70/H0_TRUE
    sig=np.maximum(15.0,0.06*dtrue)
    dobs=rng.normal(dtrue,sig)
    return {"seed":seed,"z_parent":z,"observed":observed,"z_obs":z[observed],
            "z_miss":z[~observed],"host_idx":hosts,"z_host":zh,
            "d_true":dtrue,"d_obs":dobs,"sigma":sig,"n_parent":n}

def coefficient_C(mu,nobs,k,r,n_tail=100):
    """C_r=E[(nobs+r+N')^(-k)], N'~Poisson(mu).

    The PPP factorial-moment identity contributes one intensity integral J_B
    per distinct missing host. Those J_B already contain the factors mu, so
    no additional mu**r multiplier belongs in C_r.
    """
    m=np.arange(n_tail+1)
    lp=poisson.logpmf(m,mu)-k*np.log(nobs+r+m)
    return float(np.exp(logsumexp(lp)))

def exact_shared_ppp_likelihood(dobs,sigma,zobs,h0,alpha,beta,
                                zq,n_events=None,lam=LAMBDA_TRUE):
    """Exact p(d_1..d_K | observed catalogue, H0, eta) for shared missing PPP."""
    k=len(dobs) if n_events is None else n_events
    nobs=len(zobs)
    if nobs==0:
        return 0.0
    xq=2*(zq-Z_MIN)/(Z_MAX-Z_MIN)-1
    cq=expit(alpha+beta*xq)
    dq=distance_base(zq)*70/h0
    # L[k,z] is the distance likelihood for event k and a galaxy at z.
    L=norm.pdf(dobs[:,None],loc=dq[None,:],scale=sigma[:,None])
    Lobs=norm.pdf(dobs[:,None],loc=(distance_base(zobs)*70/h0)[None,:],
                  scale=sigma[:,None])
    A=Lobs.sum(axis=1)
    intensity=lam*redshift_pdf(zq)*(1-cq)*(Z_MAX-Z_MIN)/len(zq)
    mu=float(intensity.sum())
    # All nonempty event-subset/block integrals J_B.
    j={}
    for mask in range(1,1<<k):
        idx=tuple(i for i in range(k) if mask&(1<<i))
        prod=np.prod(L[list(idx),:],axis=0)
        j[idx]=float(np.sum(intensity*prod))
    terms=[]
    for mask in range(0,1<<k):
        missing_events=tuple(i for i in range(k) if mask&(1<<i))
        observed_events=tuple(i for i in range(k) if not mask&(1<<i))
        obs_factor=float(np.prod(A[list(observed_events)])) if observed_events else 1.0
        for part in partitions(missing_events):
            r=len(part)
            c=coefficient_C(mu,nobs,k,r)
            if c<=0 or obs_factor<=0: 
                continue
            vals=[j[tuple(sorted(block))] for block in part]
            if any(v<=0 for v in vals):
                continue
            terms.append(math.log(c)+math.log(obs_factor)+sum(math.log(v) for v in vals))
    return float(np.exp(logsumexp(terms)))

def approximate_independent_missing(dobs,sigma,zobs,h0,alpha,beta,zq,lam=LAMBDA_TRUE):
    """Previous product-of-expected-intensities approximation; comparator only."""
    xq=2*(zq-Z_MIN)/(Z_MAX-Z_MIN)-1
    cq=expit(alpha+beta*xq)
    dq=distance_base(zq)*70/h0
    L=norm.pdf(dobs[:,None],loc=dq[None,:],scale=sigma[:,None])
    Lo=norm.pdf(dobs[:,None],loc=(distance_base(zobs)*70/h0)[None,:],
                scale=sigma[:,None])
    miss_int=lam*redshift_pdf(zq)*(1-cq)*(Z_MAX-Z_MIN)/len(zq)
    miss=L@miss_int
    mu=miss_int.sum()
    den=len(zobs)+mu
    return float(np.prod((Lo.sum(axis=1)+miss)/den))

def catalogue_loglik(zobs,alpha,beta,lam=LAMBDA_TRUE,bins=8):
    edges=np.linspace(Z_MIN,Z_MAX,bins+1)
    counts,_=np.histogram(zobs,bins=edges)
    q=np.linspace(Z_MIN,Z_MAX,3000,endpoint=False)+(Z_MAX-Z_MIN)/6000
    x=2*(q-Z_MIN)/(Z_MAX-Z_MIN)-1
    c=expit(alpha+beta*x)
    intensity=lam*redshift_pdf(q)*c*(Z_MAX-Z_MIN)/len(q)
    ids=np.minimum(np.digitize(q,edges[1:-1]),bins-1)
    means=np.bincount(ids,weights=intensity,minlength=bins)
    means=np.maximum(means,1e-12)
    return float(np.sum(counts*np.log(means)-means-gammaln(counts+1)))

def posterior_for_dataset(data,n_h=13,n_a=7,n_b=7,n_z=180):
    hgrid=np.linspace(55,85,n_h)
    agrid=np.linspace(-0.2,1.8,n_a)
    bgrid=np.linspace(-2.8,0.2,n_b)
    zq=np.linspace(Z_MIN,Z_MAX,n_z,endpoint=False)+(Z_MAX-Z_MIN)/(2*n_z)
    logpost=np.empty((n_a,n_b,n_h))
    logapprox=np.empty_like(logpost)
    for ia,a in enumerate(agrid):
        for ib,b in enumerate(bgrid):
            lc=catalogue_loglik(data["z_obs"],a,b)
            for ih,h in enumerate(hgrid):
                le=exact_shared_ppp_likelihood(data["d_obs"],data["sigma"],data["z_obs"],
                                               h,a,b,zq)
                la=approximate_independent_missing(data["d_obs"],data["sigma"],
                                                   data["z_obs"],h,a,b,zq)
                logpost[ia,ib,ih]=lc+math.log(max(le,1e-300))
                logapprox[ia,ib,ih]=lc+math.log(max(la,1e-300))
    def marginal(logp):
        p=np.exp(logp-logsumexp(logp))
        ph=p.sum(axis=(0,1))
        cdf=np.cumsum(ph)
        q=lambda v:float(np.interp(v,cdf,hgrid))
        return {"median":q(.5),"lo68":q(.16),"hi68":q(.84),
                "lo95":q(.025),"hi95":q(.975),"normalization":float(ph.sum()),
                "posterior":ph.tolist()}
    return {"exact_shared_latent":marginal(logpost),
            "independent_intensity_approx":marginal(logapprox),
            "n_parent":data["n_parent"],"n_observed":len(data["z_obs"]),
            "n_missing_true":len(data["z_miss"])}

def mc_check(data,seed=99117,draws=50000,h0=70,alpha=ALPHA_TRUE,beta=BETA_TRUE):
    """Direct Monte Carlo integration over shared missing PPP catalogues."""
    rng=np.random.default_rng(seed)
    zobs=data["z_obs"]; k=len(data["d_obs"])
    xgrid=np.linspace(Z_MIN,Z_MAX,2000,endpoint=False)+(Z_MAX-Z_MIN)/4000
    x=2*(xgrid-Z_MIN)/(Z_MAX-Z_MIN)-1
    c=expit(alpha+beta*x)
    intensity=LAMBDA_TRUE*redshift_pdf(xgrid)*(1-c)*(Z_MAX-Z_MIN)/len(xgrid)
    mu=float(intensity.sum())
    f=intensity/mu
    Lobs=norm.pdf(data["d_obs"][:,None],
                  loc=(distance_base(zobs)*70/h0)[None,:],
                  scale=data["sigma"][:,None]).sum(axis=1)
    values=np.empty(draws)
    for r in range(draws):
        nm=rng.poisson(mu)
        if nm:
            zm=rng.choice(xgrid,size=nm,p=f)
            Lm=norm.pdf(data["d_obs"][:,None],
                        loc=(distance_base(zm)*70/h0)[None,:],
                        scale=data["sigma"][:,None]).sum(axis=1)
        else:
            Lm=np.zeros(k)
        values[r]=np.prod(Lobs+Lm)/(len(zobs)+nm)**k
    exact=exact_shared_ppp_likelihood(data["d_obs"],data["sigma"],zobs,
                                      h0,alpha,beta,xgrid)
    mc=float(values.mean())
    se=float(values.std(ddof=1)/np.sqrt(draws))
    return {"draws":draws,"exact":exact,"mc_mean":mc,"mc_standard_error":se,
            "z_score":(mc-exact)/se if se>0 else None,"relative_difference":(mc-exact)/exact}

def run(replicates,seed,output,mc_draws=50000):
    output.mkdir(parents=True,exist_ok=True)
    t0=time.time(); rows=[]; first=None; check=None
    galaxy_path=output/"paper3_exact_latent_galaxies.csv.gz"
    event_path=output/"paper3_exact_latent_events.csv.gz"
    with gzip.open(galaxy_path,"wt",newline="",encoding="utf-8") as gf, \
         gzip.open(event_path,"wt",newline="",encoding="utf-8") as ef:
        gw=csv.writer(gf); ew=csv.writer(ef)
        gw.writerow(["replicate","seed","galaxy_id","redshift","catalogued","host_event_count"])
        ew.writerow(["replicate","seed","event_id","host_galaxy_id","host_catalogued",
                     "host_redshift","true_distance_mpc","observed_distance_mpc",
                     "distance_sigma_mpc","true_H0"])
        for r in range(replicates):
            d=simulate(seed+10007*r)
            host_counts=np.bincount(d["host_idx"],minlength=d["n_parent"])
            for gid,z in enumerate(d["z_parent"]):
                gw.writerow([r,d["seed"],gid,f"{z:.9f}",int(d["observed"][gid]),
                             int(host_counts[gid])])
            for eid,gid in enumerate(d["host_idx"]):
                ew.writerow([r,d["seed"],eid,int(gid),int(d["observed"][gid]),
                    f"{d['z_host'][eid]:.9f}",f"{d['d_true'][eid]:.8f}",
                    f"{d['d_obs'][eid]:.8f}",f"{d['sigma'][eid]:.8f}",H0_TRUE])
            fit=posterior_for_dataset(d)
            if r==0:
                first={"seed":d["seed"],"fit":fit,
                       "host_indices":d["host_idx"].tolist(),
                       "observed_redshifts":d["z_obs"].tolist(),
                       "event_distances":d["d_obs"].tolist(),
                       "event_sigmas":d["sigma"].tolist()}
                check=mc_check(d,draws=mc_draws)
            row={"replicate":r,"seed":d["seed"],"n_parent":d["n_parent"],
                 "n_observed":len(d["z_obs"]),"n_missing":len(d["z_miss"])}
            for arm in ("exact_shared_latent","independent_intensity_approx"):
                s=fit[arm]
                for key in ("median","lo68","hi68","lo95","hi95"):
                    row[f"{arm}_{key}"]=s[key]
            rows.append(row)
            if (r+1)%10==0 or r+1==replicates:
                print(f"completed {r+1}/{replicates}",flush=True)
        row={"replicate":r,"seed":d["seed"],"n_parent":d["n_parent"],
             "n_observed":len(d["z_obs"]),"n_missing":len(d["z_miss"])}
        for arm in ("exact_shared_latent","independent_intensity_approx"):
            s=fit[arm]
            for key in ("median","lo68","hi68","lo95","hi95"):
                row[f"{arm}_{key}"]=s[key]
        rows.append(row)
        if (r+1)%10==0 or r+1==replicates:
            print(f"completed {r+1}/{replicates}",flush=True)
    df=pd.DataFrame(rows)
    df.to_csv(output/"paper3_exact_latent_replicates.csv",index=False)
    metrics={}
    for arm in ("exact_shared_latent","independent_intensity_approx"):
        med=df[f"{arm}_median"].to_numpy()
        lo68,hi68=df[f"{arm}_lo68"].to_numpy(),df[f"{arm}_hi68"].to_numpy()
        lo95,hi95=df[f"{arm}_lo95"].to_numpy(),df[f"{arm}_hi95"].to_numpy()
        e=med-H0_TRUE
        metrics[arm]={"bias":float(e.mean()),"rmse":float(np.sqrt(np.mean(e**2))),
          "coverage68":float(np.mean((lo68<=H0_TRUE)&(H0_TRUE<=hi68))),
          "coverage95":float(np.mean((lo95<=H0_TRUE)&(H0_TRUE<=hi95))),
          "mean_width68":float(np.mean(hi68-lo68)),
          "mean_width95":float(np.mean(hi95-lo95))}
    summary={"status":"exploratory_exact_shared_latent_ppp_pilot",
      "replicates":replicates,"seed":seed,"true_H0":H0_TRUE,
      "n_events":N_EVENTS,"parent_ppp_rate":LAMBDA_TRUE,
      "completeness_truth":{"intercept":ALPHA_TRUE,"slope":BETA_TRUE},
      "metrics":metrics,"shared_catalogue_monte_carlo_check":check,
      "runtime_seconds":time.time()-t0,
      "limitations":["Synthetic redshift-only model, not real GW data.",
       "Uniform host probability over the parent galaxy population.",
       "Fixed parent PPP rate and known parent redshift shape.",
       "No sky positions, galaxy marks, peculiar velocities or detector selection.",
       "Finite posterior grids; coverage is pilot-scale.",
       "The exact likelihood is exact for the stated shared-PPP/uniform-host model only."]}
    (output/"paper3_exact_latent_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    (output/"paper3_exact_latent_first_posterior.json").write_text(json.dumps(first,indent=2)+"\n")
    (output/"paper3_exact_latent_mc_check.json").write_text(json.dumps(check,indent=2)+"\n")
    manifest={"python":platform.python_version(),"numpy":np.__version__,
      "pandas":pd.__version__,"scipy":scipy.__version__,
      "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
      "replicate_csv_sha256":hashlib.sha256((output/"paper3_exact_latent_replicates.csv").read_bytes()).hexdigest(),
      "summary_sha256":hashlib.sha256((output/"paper3_exact_latent_summary.json").read_bytes()).hexdigest(),
      "runtime_seconds":time.time()-t0}
    (output/"paper3_exact_latent_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--replicates",type=int,default=100)
    p.add_argument("--seed",type=int,default=20261206)
    p.add_argument("--mc-draws",type=int,default=50000)
    p.add_argument("--output",type=Path,default=Path("artifacts/paper3_exact_latent_20261206"))
    a=p.parse_args()
    print(json.dumps(run(a.replicates,a.seed,a.output,a.mc_draws),indent=2))
