import sys, time, itertools, json
sys.path.insert(0,'.')
import numpy as np
from hh_model import *
GRID=np.linspace(25,125,4001); M=(GRID>=50)&(GRID<=90); G=GRID[M]
dG=np.diff(G)
def intervals(LL):
    """LL (nd,nH) on prior grid -> lower/upper for 68 and 95 (repo method)."""
    P=np.exp(LL-LL.max(axis=1,keepdims=True))
    cdf=np.concatenate([np.zeros((P.shape[0],1)),np.cumsum((P[:,1:]+P[:,:-1])*dG/2,axis=1)],axis=1)
    cdf/=cdf[:,-1:]
    out=np.empty((P.shape[0],4))
    for i in range(P.shape[0]):
        out[i]=np.interp([0.16,0.84,0.025,0.975],cdf[i],G)
    return out
ARMS=['base','reversed','equal','oracle']
def exact_cell(truth,nf,f,zh,steps_per_sigma=200):
    s=sigma_of(truth,nf)
    mus=[C*z/truth for z in (0.02,0.04,zh)]
    lo=max(1e-6,min(mus)-8*s); hi=max(mus)+8*s
    d=np.arange(lo,hi,s/steps_per_sigma)
    g=true_density(d,truth,s,f,zh)
    mass=np.trapezoid(g,d)
    res={}
    for arm in ARMS:
        LL=loglik(d,G,s,arm,f,zh)
        I=intervals(LL)
        c68=((I[:,0]<=truth)&(truth<=I[:,1])).astype(float)
        c95=((I[:,2]<=truth)&(truth<=I[:,3])).astype(float)
        res[arm]=(np.trapezoid(c68*g,d)/mass,np.trapezoid(c95*g,d)/mass)
    return res,mass
if __name__=='__main__':
    TR=[60,70,80]; NF=[.05,.1,.2]; FR=[0,.15,.3,.45]; ZH=[.025,.03,.035]
    out=[]; t0=time.time()
    for truth,nf,f,zh in itertools.product(TR,NF,FR,ZH):
        r,mass=exact_cell(truth,nf,f,zh,int(sys.argv[1]) if len(sys.argv)>1 else 100)
        for arm in ARMS: out.append(dict(truth=truth,nf=nf,f=f,zh=zh,arm=arm,c68=r[arm][0],c95=r[arm][1],mass=mass))
    print('time',time.time()-t0)
    json.dump(out,open(f'exact_n1_{sys.argv[1] if len(sys.argv)>1 else 100}.json','w'))
