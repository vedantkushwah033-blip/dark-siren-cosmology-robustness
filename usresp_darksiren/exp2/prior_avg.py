"""Experiments C and D: prior-averaged and binned fixed-truth coverage with truth drawn (stratified) uniformly from the PRIOR range [lo,hi].
Arms: omitted-host and oracle on the same data; nested pool of 100 events (first n used). sigma mode: 'fixed' (sigma at truth 70, the same for every replicate;
matched prior-predictive model => identity holds for the oracle) or 'tied' (sigma = nf c 0.03 / truth_r, analyst uses it; generator convention of the repo, identity does not strictly apply).
usage: prior_avg.py NF F LO HI REPS SEED SIGMODE OUT   (zh=0.035)"""
import sys,json,time; sys.path.insert(0,'exp2')
import numpy as np
from core import *
NL=[1,5,10,30,100]
def run(nf,f,lo,hi,reps,seed,sigmode,zh=0.035,nbin_w=5.0):
    rng=np.random.default_rng(seed); G=fine_grid(lo,hi)
    truths=lo+(hi-lo)*(np.arange(reps)+rng.random(reps))/reps; rng.shuffle(truths)
    s70=sigma_of(70.0,nf); nb=int(round((hi-lo)/nbin_w)); bins=np.minimum(((truths-lo)/nbin_w).astype(int),nb-1)
    res={(a,n):dict(c68=np.zeros(reps,bool),c95=np.zeros(reps,bool),w95=np.zeros(reps),edge=np.zeros(reps,bool)) for a in ('omit','oracle') for n in NL}
    z=np.array([.02,.04,zh]); p=np.array([.7*(1-f),.3*(1-f),f]); p/=p.sum()
    for r in range(reps):
        s=s70 if sigmode=='fixed' else sigma_of(truths[r],nf)
        k=rng.choice(3,size=100,p=p); mu=C*z[k]/truths[r]; d=rng.normal(mu,s); bad=d<=0
        while bad.any(): d[bad]=rng.normal(mu[bad],s); bad=d<=0
        Lo=np.cumsum(loglik_omit(d,G,s),axis=0); Lr=np.cumsum(loglik_oracle(d,G,s,f,zh),axis=0)
        for n in NL:
            for a,L in (('omit',Lo),('oracle',Lr)):
                q=interval(L[n-1],G); R=res[(a,n)]
                R['c68'][r]=q[0]<=truths[r]<=q[1]; R['c95'][r]=q[2]<=truths[r]<=q[3]; R['w95'][r]=q[3]-q[2]
                R['edge'][r]=(q[2]<=lo+0.05) or (q[3]>=hi-0.05)
    out={}
    for (a,n),R in res.items():
        out[f'{a}|{n}']=dict(avg68=float(R['c68'].mean()),avg95=float(R['c95'].mean()),se95=float(np.sqrt(R['c95'].mean()*(1-R['c95'].mean())/reps)),
            w95=float(R['w95'].mean()),edge_frac=float(R['edge'].mean()),
            bin_centers=[lo+nbin_w*(i+.5) for i in range(nb)],bin_c95=[float(R['c95'][bins==i].mean()) for i in range(nb)],bin_c68=[float(R['c68'][bins==i].mean()) for i in range(nb)],bin_n=[int((bins==i).sum()) for i in range(nb)])
    return out
if __name__=='__main__':
    a=sys.argv; nf,f,lo,hi,reps,seed=float(a[1]),float(a[2]),float(a[3]),float(a[4]),int(a[5]),int(a[6]); t=time.time()
    out=run(nf,f,lo,hi,reps,seed,a[7]); out['_meta']=dict(nf=nf,f=f,prior=[lo,hi],reps=reps,seed=seed,sigmode=a[7],zh=0.035,seconds=time.time()-t,stratified=True)
    json.dump(out,open(a[8],'w'),indent=1); print(a[8],round(out['_meta']['seconds'],1),'s')
