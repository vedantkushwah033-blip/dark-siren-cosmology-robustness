"""Multi-event Monte Carlo for the hidden-host model (independent code path; repo grid linspace(25,125,4001) restricted to prior [50,90]).
Nested design: a pool of NPOOL events per replicate; the n-event data set is the first n events. Same data for base and oracle arms.
usage: mc_multi.py TRUTH NF F REPS NPOOL NLIST SEED OUT"""
import sys,time,json; sys.path.insert(0,'.')
import numpy as np
from scipy.special import log_ndtr
from hh_model import C,sigma_of
GRID=np.linspace(25,125,4001); G=GRID[(GRID>=50)&(GRID<=90)]; dG=np.diff(G)
def gen(rng,R,N,truth,s,f,zh):
    z=np.array([.02,.04,zh]); p=np.array([.7*(1-f),.3*(1-f),f])
    k=rng.choice(3,size=(R,N),p=p); mu=C*z[k]/truth; d=rng.normal(mu,s)
    bad=d<=0
    while bad.any(): d[bad]=rng.normal(mu[bad],s); bad=d<=0
    return d
def comps(d,s):
    """d (N,) -> three (N,nH) log component densities"""
    out=[]
    return [(-0.5*((d[:,None]-C*z/G[None,:])/s)**2-np.log(s*np.sqrt(2*np.pi))-log_ndtr(C*z/G[None,:]/s)) for z in ZS]
def summ(LL,truth):
    P=np.exp(LL-LL.max(axis=1,keepdims=True))
    cdf=np.concatenate([np.zeros((P.shape[0],1)),np.cumsum((P[:,1:]+P[:,:-1])*dG/2,axis=1)],axis=1); cdf/=cdf[:,-1:]
    q=np.array([np.interp([.16,.5,.84,.025,.975],c,G) for c in cdf])
    return dict(c68=(q[:,0]<=truth)&(truth<=q[:,2]),c95=(q[:,3]<=truth)&(truth<=q[:,4]),w68=q[:,2]-q[:,0],w95=q[:,4]-q[:,3],err=q[:,1]-truth)
def run(truth,nf,f,reps,npool,nlist,seed,chunk=50):
    global ZS
    s=sigma_of(truth,nf); rng=np.random.default_rng(seed); zh=0.035; ZS=[.02,.04,zh]
    res={(arm,n):[] for arm in ('base','oracle') for n in nlist}
    for a in range(0,reps,chunk):
        R=min(chunk,reps-a); D=gen(rng,R,npool,truth,s,f,zh)
        Lb=np.empty((R,npool,len(G))); Lo=np.empty_like(Lb)
        for r in range(R):
            c1,c2,c3=comps(D[r],s)
            Lb[r]=np.logaddexp(np.log(.7)+c1,np.log(.3)+c2)
            Lo[r]=np.logaddexp(np.logaddexp(np.log(.7*(1-f))+c1,np.log(.3*(1-f))+c2),(np.log(f)+c3) if f>0 else -np.inf)
        for n in nlist:
            for arm,L in (('base',Lb),('oracle',Lo)):
                res[(arm,n)].append(summ(L[:,:n,:].sum(axis=1),truth))
    out={}
    for (arm,n),lst in res.items():
        m={k:np.concatenate([x[k] for x in lst]) for k in lst[0]}
        out[f'{arm}|{n}']=dict(cov68=float(m['c68'].mean()),cov95=float(m['c95'].mean()),se68=float(np.sqrt(m['c68'].mean()*(1-m['c68'].mean())/reps)),
            se95=float(np.sqrt(m['c95'].mean()*(1-m['c95'].mean())/reps)),w68=float(m['w68'].mean()),w95=float(m['w95'].mean()),bias=float(m['err'].mean()),rmse=float(np.sqrt((m['err']**2).mean())),reps=reps)
    return out
if __name__=='__main__':
    truth,nf,f,reps,npool=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5])
    nlist=[int(x) for x in sys.argv[6].split(',')]; seed=int(sys.argv[7]); t=time.time()
    out=run(truth,nf,f,reps,npool,nlist,seed); out['_meta']=dict(truth=truth,nf=nf,f=f,reps=reps,npool=npool,nlist=nlist,seed=seed,seconds=time.time()-t,zh=0.035)
    json.dump(out,open(sys.argv[8],'w'),indent=1); print(sys.argv[8],'seconds',round(out['_meta']['seconds'],1))
