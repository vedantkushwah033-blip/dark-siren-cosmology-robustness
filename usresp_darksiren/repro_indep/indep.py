"""INDEPENDENT re-implementation (2026-12-17) of the inference stack used by exp2/ (Experiments A-D).
Written without importing exp2/, hh_model.py or any repo function.  What is shared with the original BY NECESSITY: the mathematical definitions
(model, priors, grids, statistics) and the random-number protocol (numpy default_rng(seed) and the order of draws), because "shared seeds"
means the same random stream.  What is independent: likelihood evaluation (explicit truncated-normal mixture written from the density),
posterior CDF/quantiles (scipy cumulative_trapezoid), PIT (erfc-based Phi, truncated-normal CDF), KS/CvM, bootstrap refit, coverage bookkeeping.
Unit checks against scipy.stats are in repro_check_units.py."""
import numpy as np
from scipy.special import erfc, logsumexp
from scipy.stats import norm
from scipy.integrate import cumulative_trapezoid
CLIGHT=299792.458
HOSTZ=(0.02,0.04); HOSTW=(0.7,0.3)
def Phi(x): return 0.5*erfc(-np.asarray(x)/np.sqrt(2.0))
def sigma_for(truth,noise): return noise*CLIGHT*0.03/truth
def post_grid(lo,hi): return np.arange(int(round(lo*40)),int(round(hi*40))+1)/40.0      # step 0.025
def coarse_grid(lo,hi): return np.arange(int(round(lo*10)),int(round(hi*10))+1)/10.0    # step 0.1
def draw_events(rng,shape,truth,s,f,zh):
    """Mixture draw: host index via rng.choice (protocol), then truncated normal by rejection (protocol)."""
    z=np.array([HOSTZ[0],HOSTZ[1],zh]); w=np.array([HOSTW[0]*(1-f),HOSTW[1]*(1-f),f]); w=w/w.sum()
    k=rng.choice(3,size=shape,p=w); mu=CLIGHT*z[k]/truth; d=rng.normal(mu,s)
    while True:
        bad=d<=0
        if not bad.any(): return d
        d[bad]=rng.normal(mu[bad],s)
def draw_null(rng,B,n,theta,s):
    k=rng.choice(2,size=(B,n),p=np.array(HOSTW)); mu=CLIGHT*np.array(HOSTZ)[k]/theta; d=rng.normal(mu,s)
    while True:
        bad=d<=0
        if not bad.any(): return d
        d[bad]=rng.normal(mu[bad],s)
def comp_logdens(d,z,H,s):
    """log density of a truncated-normal host component: N(d;mu,s)/P(N(mu,s)>0), mu=c z/H.  d (...,) , H (nH,) -> (...,nH)"""
    mu=CLIGHT*z/H; norm_const=np.log(Phi(mu/s))
    return -0.5*np.log(2*np.pi*s*s)-0.5*((d[...,None]-mu)/s)**2-norm_const
def loglik(d,H,s,weights,zs):
    """sum over events (axis -2 handled by caller): per-event log mixture density, weights/zs sequences"""
    parts=np.stack([np.log(w)+comp_logdens(d,z,H,s) for w,z in zip(weights,zs) if w>0],axis=0)
    return logsumexp(parts,axis=0)
def loglik_omitted(d,H,s): return loglik(d,H,s,HOSTW,HOSTZ)
def loglik_oracle(d,H,s,f,zh): return loglik(d,H,s,(HOSTW[0]*(1-f),HOSTW[1]*(1-f),f),(HOSTZ[0],HOSTZ[1],zh))
def quantiles_from_loglik(LL,G,probs):
    P=np.exp(LL-LL.max()); cdf=cumulative_trapezoid(P,G,initial=0.0); cdf=cdf/cdf[-1]
    return np.interp(probs,cdf,G)
def pit_values(d,theta,s):
    u=0.0
    for w,z in zip(HOSTW,HOSTZ):
        mu=CLIGHT*z/theta; u=u+w*(Phi((d-mu)/s)-Phi(-mu/s))/Phi(mu/s)
    return u
def ks_stat(u):
    u=np.sort(u,axis=-1); n=u.shape[-1]; i=np.arange(1,n+1)
    return np.maximum(np.max(i/n-u,axis=-1),np.max(u-(i-1)/n,axis=-1))
def cvm_stat(u):
    u=np.sort(u,axis=-1); n=u.shape[-1]; i=np.arange(1,n+1)
    return 1.0/(12*n)+np.sum((u-(2*i-1)/(2.0*n))**2,axis=-1)
def refit_batch(Db,s,Gc,chunk=40):
    th=np.empty(Db.shape[0])
    for a in range(0,Db.shape[0],chunk):
        L=loglik_omitted(Db[a:a+chunk],Gc,s).sum(axis=1); th[a:a+chunk]=Gc[np.argmax(L,axis=1)]
    return th
