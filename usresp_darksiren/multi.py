import sys,time,json,itertools; sys.path.insert(0,'.')
import numpy as np
from hh_model import *
Gc=np.arange(50,90.0001,0.1); dGc=np.diff(Gc)
def ivals(LL):
    P=np.exp(LL-LL.max(axis=1,keepdims=True))
    cdf=np.concatenate([np.zeros((P.shape[0],1)),np.cumsum((P[:,1:]+P[:,:-1])*dGc/2,axis=1)],axis=1); cdf/=cdf[:,-1:]
    return np.array([np.interp([.16,.84,.025,.975],c,Gc) for c in cdf])
def cell(truth,nf,f,zh,nd,arm,n):
    s=sigma_of(truth,nf); mus=[C*z/truth for z in (0.02,0.04,zh)]
    d=np.linspace(max(1e-6,min(mus)-7*s),max(mus)+7*s,nd); h=d[1]-d[0]
    w=true_density(d,truth,s,f,zh)*h; w/=w.sum()
    L=loglik(d,Gc,s,arm,f,zh)          # (nd,nH)
    if n==1: LL=L; W=w
    elif n==2:
        LL=(L[:,None,:]+L[None,:,:]).reshape(-1,len(Gc)); W=(w[:,None]*w[None,:]).ravel()
    else:
        LL=(L[:,None,None,:]+L[None,:,None,:]+L[None,None,:,:]).reshape(-1,len(Gc)); W=(w[:,None,None]*w[None,:,None]*w[None,None,:]).ravel()
    keep=W>1e-14
    c68=c95=0.0
    for a in range(0,keep.sum(),20000):
        idx=np.flatnonzero(keep)[a:a+20000]
        I=ivals(LL[idx]); c68+=(W[idx]*((I[:,0]<=truth)&(truth<=I[:,1]))).sum(); c95+=(W[idx]*((I[:,2]<=truth)&(truth<=I[:,3]))).sum()
    tot=W[keep].sum(); return c68/tot,c95/tot
res=[]
for (truth,nf,f,zh) in [(70,.1,.3,.035),(70,.05,.3,.035)]:
  for arm in ('base','oracle'):
    for n,nds in ((1,[400,1600]),(2,[60,100,160]),(3,[40,60,80])):
        for nd in nds:
            t=time.time(); c=cell(truth,nf,f,zh,nd,arm,n)
            r=dict(truth=truth,nf=nf,f=f,zh=zh,arm=arm,n=n,nd=nd,c68=c[0],c95=c[1],sec=time.time()-t); res.append(r); print(r,flush=True)
json.dump(res,open('multi.json','w'))
