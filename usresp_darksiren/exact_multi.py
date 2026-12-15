import sys,time,json; sys.path.insert(0,'.')
import numpy as np
from hh_model import *
Gc=np.arange(50,90.0001,0.05); dGc=np.diff(Gc)
def ivals(LL):
    P=np.exp(LL-LL.max(axis=1,keepdims=True))
    cdf=np.concatenate([np.zeros((P.shape[0],1)),np.cumsum((P[:,1:]+P[:,:-1])*dGc/2,axis=1)],axis=1); cdf/=cdf[:,-1:]
    return np.array([np.interp([.16,.84,.025,.975],c,Gc) for c in cdf])
def cov(LL,W,truth):
    keep=W>1e-13
    if not keep.any(): return 0.0,0.0,0.0
    LL=LL[keep]; W=W[keep]; I=ivals(LL)
    return (W*((I[:,0]<=truth)&(truth<=I[:,1]))).sum(),(W*((I[:,2]<=truth)&(truth<=I[:,3]))).sum(),W.sum()
def cell(truth,nf,f,zh,nd,arm,n):
    s=sigma_of(truth,nf); mus=[C*z/truth for z in (0.02,0.04,zh)]
    d=np.linspace(max(1e-6,min(mus)-7*s),max(mus)+7*s,nd); h=d[1]-d[0]
    w=true_density(d,truth,s,f,zh)*h; w/=w.sum(); L=loglik(d,Gc,s,arm,f,zh)
    a68=a95=tot=0.0
    if n==1: r=cov(L,w,truth); return r[0]/r[2],r[1]/r[2]
    if n==2: r=cov((L[:,None,:]+L[None,:,:]).reshape(-1,len(Gc)),(w[:,None]*w[None,:]).ravel(),truth); return r[0]/r[2],r[1]/r[2]
    for i in range(nd):
        LL=(L[i][None,None,:]+L[:,None,:]+L[None,:,:]).reshape(-1,len(Gc)); W=(w[i]*w[:,None]*w[None,:]).ravel()
        r=cov(LL,W,truth); a68+=r[0]; a95+=r[1]; tot+=r[2]
    return a68/tot,a95/tot
if __name__=='__main__':
    out=[]; t0=time.time()
    for nf in (.05,.1):
      for f in (0.0,0.3):
        for arm in ('base','oracle'):
          if f==0 and arm=='oracle': continue
          for n,nds in ((1,[800]),(2,[160,240]),(3,[80,100])):
            for nd in nds:
                t=time.time(); c=cell(70,nf,f,0.035,nd,arm,n)
                out.append(dict(nf=nf,f=f,arm=arm,n=n,nd=nd,c68=float(c[0]),c95=float(c[1]),sec=time.time()-t)); print(out[-1],flush=True)
    json.dump(out,open('results/exact_multi.json','w'),indent=1); print('total sec',time.time()-t0)
