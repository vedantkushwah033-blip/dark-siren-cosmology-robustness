"""Free-f missing-host analyses. Truth H0=70; data: hosts z=.02,.04 (0.7,0.3 of catalogue) + hidden host z=.035 with fraction f.
Variant 'pt': hidden component is a point host at the TRUE z_h=0.035 (location known), fraction f unknown ~ U[0,0.6].
Variant 'vol': hidden component = missing hosts spread over z in [0.005,0.060] with weight ~ z^2 (volume-uniform), f unknown ~ U[0,0.6] (mis-shaped missing component).
usage: free_f.py NF F REPS SEED"""
import sys,json,time; sys.path.insert(0,'.')
import numpy as np
from scipy.special import log_ndtr, logsumexp
from hh_model import C,sigma_of
from mc_multi import gen
H=np.arange(50,90.0001,0.1); dH=0.1; FG=np.linspace(0.0,0.6,31); logf=np.log(np.maximum(FG,1e-300)); log1f=np.log(1-FG)
ZV=np.arange(0.005,0.0601,0.005); WV=ZV**2/np.sum(ZV**2)
NL=[5,10,30,100]
def lc(d,z,s): return -0.5*((d[:,None]-C*z/H[None,:])/s)**2-np.log(s*np.sqrt(2*np.pi))-log_ndtr(C*z/H[None,:]/s)
def quant(lp):  # lp (nH,) log posterior of H
    p=np.exp(lp-lp.max()); cdf=np.concatenate([[0],np.cumsum((p[1:]+p[:-1])*dH/2)]); cdf/=cdf[-1]
    return np.interp([.16,.84,.025,.975],cdf,H)
def run(nf,f,reps,seed,truth=70.0,zh=0.035):
    s=sigma_of(truth,nf); rng=np.random.default_rng(seed); res={(v,n):dict(c68=[],c95=[],w95=[],fhat=[]) for v in ('pt','vol') for n in NL}
    D=gen(rng,reps,100,truth,s,f,zh)
    for r in range(reps):
        d=D[r]; Lc=np.logaddexp(np.log(.7)+lc(d,.02,s),np.log(.3)+lc(d,.04,s))
        for v in ('pt','vol'):
            Lh=lc(d,zh,s) if v=='pt' else logsumexp(np.stack([np.log(w)+lc(d,z,s) for z,w in zip(ZV,WV)]),axis=0)
            per=np.logaddexp(log1f[None,None,:]+Lc[:,:,None],logf[None,None,:]+Lh[:,:,None])   # (100,nH,nF)
            cum=np.cumsum(per,axis=0)
            for n in NL:
                lj=cum[n-1]; lm=logsumexp(lj,axis=1); q=quant(lm)
                A=res[(v,n)]; A['c68'].append(q[0]<=truth<=q[1]); A['c95'].append(q[2]<=truth<=q[3]); A['w95'].append(q[3]-q[2])
                pf=np.exp(logsumexp(lj,axis=0)-logsumexp(lj)); A['fhat'].append(float((pf*FG).sum()))
    out={}
    for (v,n),A in res.items(): out[f'{v}|{n}']={k:float(np.mean(x)) for k,x in A.items()}|dict(se95=float(np.sqrt(np.mean(A['c95'])*(1-np.mean(A['c95']))/reps)))
    return out
if __name__=='__main__':
    nf,f,reps,seed=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); t=time.time(); out=run(nf,f,reps,seed)
    out['_meta']=dict(nf=nf,f=f,reps=reps,seed=seed,seconds=time.time()-t,hgrid=0.1,fgrid='0..0.6 step 0.02')
    json.dump(out,open(f'results/freef_nf{nf}_f{f}.json','w'),indent=1); print(nf,f,'seconds',round(out['_meta']['seconds'],1))
