"""Experiment A: fitted-null parametric bootstrap detection of host omission (plug-in KS and Cramer-von Mises of PIT values).
For each replicate data set (first n events of a pool) the analyst (i) fits theta_hat = mode of the OMITTED-host likelihood (coarse grid step 0.1,
prior [lo,hi]); (ii) draws B bootstrap data sets of n events from the omitted-host model at theta_hat (sigma known = same convention as before);
(iii) refits each, computes the statistic; p = (1+#{T*>=T})/(B+1).  Also records, on the SAME data, whether the standard 95% credible interval
(fine grid step 0.025) covers the truth, so detection and coverage are paired.
usage: detect_boot.py TRUTH NF F ZH REPS B SEED OUT [LO HI]"""
import sys,json,time; sys.path.insert(0,'.'); sys.path.insert(0,'exp2')
import numpy as np
from core import *
NL=[5,10,30,100]
def fit_boot(D,s,Gc,chunk=40):
    """D (B,n) -> theta_hat (B,) on coarse grid"""
    th=np.empty(D.shape[0])
    for a in range(0,D.shape[0],chunk):
        L=loglik_omit(D[a:a+chunk],Gc,s).sum(axis=1); th[a:a+chunk]=Gc[np.argmax(L,axis=1)]
    return th
def run(truth,nf,f,zh,reps,B,seed,lo=50.,hi=90.):
    s=sigma_of(truth,nf); rng=np.random.default_rng(seed); Gc=np.arange(lo,hi+1e-9,0.1); Gf=fine_grid(lo,hi)
    rec={n:dict(cov=[],ks_p=[],cvm_p=[],ks=[],cvm=[],th=[]) for n in NL}; tcost={n:0. for n in NL}
    D=gen(rng,reps,100,truth,s,f,zh)
    for r in range(reps):
        for n in NL:
            d=D[r,:n]; t0=time.time()
            LLf=loglik_omit(d,Gf,s).sum(axis=0); q=interval(LLf,Gf); cov=bool(q[2]<=truth<=q[3])
            Lc=loglik_omit(d,Gc,s).sum(axis=0); th=Gc[np.argmax(Lc)]
            u=pit(d,th,s); ks,cvm=ks_cvm(u)
            # bootstrap from fitted null
            k=rng.choice(2,size=(B,n),p=VL); mu=C*ZL[k]/th; Db=rng.normal(mu,s); bad=Db<=0
            while bad.any(): Db[bad]=rng.normal(mu[bad],s); bad=Db<=0
            thb=fit_boot(Db,s,Gc); ub=np.empty_like(Db)
            for z,v in zip(ZL,VL): pass
            ub=np.zeros_like(Db)
            for z,v in zip(ZL,VL):
                m=C*z/thb[:,None]; ub+=v*(ndtr((Db-m)/s)-ndtr(-m/s))/ndtr(m/s)
            ksb,cvmb=ks_cvm(ub)
            rec[n]['cov'].append(cov); rec[n]['ks'].append(ks); rec[n]['cvm'].append(cvm); rec[n]['th'].append(th)
            rec[n]['ks_p'].append((1+(ksb>=ks).sum())/(B+1)); rec[n]['cvm_p'].append((1+(cvmb>=cvm).sum())/(B+1))
            tcost[n]+=time.time()-t0
    out={}
    for n in NL:
        R={k:np.array(v) for k,v in rec[n].items()}; cov=R['cov']
        o=dict(cov95=float(cov.mean()),mean_th=float(R['th'].mean()),sec_per_rep=tcost[n]/reps)
        for nm in ('ks','cvm'):
            rej=R[nm+'_p']<0.05; o[nm+'_reject']=float(rej.mean()); o[nm+'_mean_p']=float(R[nm+'_p'].mean())
            o[nm+'_notcov_notdet']=float(((~cov)&(~rej)).mean()); o[nm+'_notcov_det']=float(((~cov)&rej).mean())
            o[nm+'_cov_det']=float((cov&rej).mean()); o[nm+'_cov_notdet']=float((cov&~rej).mean())
        out[str(n)]=o
    return out,rec
if __name__=='__main__':
    a=sys.argv; truth,nf,f,zh,reps,B,seed=float(a[1]),float(a[2]),float(a[3]),float(a[4]),int(a[5]),int(a[6]),int(a[7])
    lo,hi=(float(a[9]),float(a[10])) if len(a)>10 else (50.,90.)
    t=time.time(); out,rec=run(truth,nf,f,zh,reps,B,seed,lo,hi)
    out['_meta']=dict(truth=truth,nf=nf,f=f,zh=zh,reps=reps,B=B,seed=seed,prior=[lo,hi],seconds=time.time()-t,grid_boot=0.1,grid_post=0.025,alpha=0.05,sigma_known=True)
    json.dump(out,open(a[8],'w'),indent=1); print(a[8],'seconds',round(out['_meta']['seconds'],1))
