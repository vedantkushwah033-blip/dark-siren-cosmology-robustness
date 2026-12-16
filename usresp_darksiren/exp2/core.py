"""Shared core for the 2026-12-16 extensions (new file; imports nothing that is modified). Same generator/likelihood as hh_model.py
and mc_multi.py, with parameters (truth, zh, prior range) made explicit.  Analyst convention unchanged: sigma = nf*c*0.03/truth is treated as KNOWN."""
import numpy as np
from scipy.special import log_ndtr, ndtr
C=299792.458
ZL=np.array([0.02,0.04]); VL=np.array([0.7,0.3])
def sigma_of(truth,nf): return nf*C*0.03/truth
def fine_grid(lo,hi):
    g=np.linspace(25,125,4001) if (lo>=25 and hi<=125) else np.arange(np.floor(lo)-0.0,hi+1e-9,0.025)
    return g[(g>=lo-1e-12)&(g<=hi+1e-12)]
def gen(rng,R,N,truth,s,f,zh):
    z=np.array([.02,.04,zh]); p=np.array([.7*(1-f),.3*(1-f),f]); p=p/p.sum()
    k=rng.choice(3,size=(R,N),p=p); mu=C*z[k]/truth; d=rng.normal(mu,s); bad=d<=0
    while bad.any(): d[bad]=rng.normal(mu[bad],s); bad=d<=0
    return d
def log_comp(d,z,H,s):
    mu=C*z/H; return -0.5*((d[...,None]-mu)/s)**2-np.log(s*np.sqrt(2*np.pi))-log_ndtr(mu/s)
def loglik_omit(d,H,s):
    return np.logaddexp(np.log(.7)+log_comp(d,.02,H,s),np.log(.3)+log_comp(d,.04,H,s))
def loglik_oracle(d,H,s,f,zh):
    a=np.logaddexp(np.log(.7*(1-f))+log_comp(d,.02,H,s),np.log(.3*(1-f))+log_comp(d,.04,H,s))
    return np.logaddexp(a,np.log(f)+log_comp(d,zh,H,s)) if f>0 else a
def interval(LL,G,probs=(.16,.84,.025,.975)):
    """LL (nH,) -> equal-tailed quantiles via trapezoid CDF (as repo/mc_multi)."""
    P=np.exp(LL-LL.max()); dG=np.diff(G)
    cdf=np.concatenate([[0],np.cumsum((P[1:]+P[:-1])*dG/2)]); cdf/=cdf[-1]
    return np.interp(probs,cdf,G)
def pit(d,theta,s):
    out=np.zeros_like(d)
    for z,v in zip(ZL,VL):
        mu=C*z/theta; out=out+v*(ndtr((d-mu)/s)-ndtr(-mu/s))/ndtr(mu/s)
    return out
def ks_cvm(u):
    """u (...,n) -> (KS, CvM) over last axis"""
    u=np.sort(u,axis=-1); n=u.shape[-1]; i=np.arange(1,n+1)
    ks=np.maximum((i/n-u).max(-1),(u-(i-1)/n).max(-1))
    cvm=1/(12*n)+((u-(2*i-1)/(2*n))**2).sum(-1)
    return ks,cvm
