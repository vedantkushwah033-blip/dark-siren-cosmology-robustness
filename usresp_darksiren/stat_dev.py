"""Remedies (sandwich, tempering), pseudo-true coverage and plug-in KS-PIT detectability for the omitted-host analysis.
usage: stat_dev.py NF F REPS SEED   (truth 70, hidden host z=0.035, nested pool of 100 events, n in 5,10,30,100)"""
import sys,json,time; sys.path.insert(0,'.')
import numpy as np
from scipy.special import log_ndtr, ndtr
from hh_model import C,sigma_of
from mc_multi import gen, G, dG
ZS=[.02,.04]; NL=[5,10,30,100]; K=8  # finite-difference half-step = 8 grid steps = 0.2
def comps(d,s):
    return [(-0.5*((d[:,None]-C*z/G[None,:])/s)**2-np.log(s*np.sqrt(2*np.pi))-log_ndtr(C*z/G[None,:]/s)) for z in ZS]
def quant(LL):
    P=np.exp(LL-LL.max(axis=1,keepdims=True)); cdf=np.concatenate([np.zeros((P.shape[0],1)),np.cumsum((P[:,1:]+P[:,:-1])*dG/2,axis=1)],axis=1); cdf/=cdf[:,-1:]
    return np.array([np.interp([.16,.84,.025,.975],c,G) for c in cdf])
def pit(d,theta,s):
    out=np.zeros_like(d)
    for z,v in zip(ZS,(.7,.3)):
        mu=C*z/theta; out+=v*(ndtr((d-mu)/s)-ndtr(-mu/s))/ndtr(mu/s)
    return out
def ks(u):
    u=np.sort(u); n=len(u); i=np.arange(1,n+1); return max((i/n-u).max(),(u-(i-1)/n).max())
Z={68:(0.9944578832,),95:(1.959963985,)}
def run(nf,f,reps,seed,truth=70.0,zh=0.035,pseudo=None):
    s=sigma_of(truth,nf); rng=np.random.default_rng(seed); pseudo=truth if pseudo is None else pseudo
    keys=['post','sand','temp']; acc={(k,n):dict(c68=[],c95=[],p68=[],p95=[],w95=[]) for k in keys for n in NL}
    eta={n:[] for n in NL}; KS={n:[] for n in NL}; mle={n:[] for n in NL}
    for a in range(0,reps,50):
        R=min(50,reps-a); D=gen(rng,R,100,truth,s,f,zh)
        for r in range(R):
            c1,c2,=comps(D[r],s); L=np.logaddexp(np.log(.7)+c1,np.log(.3)+c2)   # (100,nH)
            cum=np.cumsum(L,axis=0)
            for n in NL:
                LL=cum[n-1]; k=int(np.argmax(LL)); th=G[k]; kk=min(max(k,K),len(G)-1-K)
                hess=-(LL[kk+K]-2*LL[kk]+LL[kk-K])/(K*dG[0])**2   # positive if concave
                sc=(L[:n,kk+K]-L[:n,kk-K])/(2*K*dG[0]); S2=(sc**2).sum()
                Vs=S2/hess**2 if hess>0 else np.nan; Vp=1/hess if hess>0 else np.nan
                e=min(1.0,hess/S2) if hess>0 else 1.0; eta[n].append(e); mle[n].append(th)
                q=quant(np.vstack([LL,e*LL]))
                for name,(lo68,hi68,lo95,hi95) in (('post',q[0]),('temp',q[1]),('sand',(th-Z[68][0]*np.sqrt(Vs),th+Z[68][0]*np.sqrt(Vs),th-Z[95][0]*np.sqrt(Vs),th+Z[95][0]*np.sqrt(Vs)))):
                    A=acc[(name,n)]; A['c68'].append(lo68<=truth<=hi68); A['c95'].append(lo95<=truth<=hi95)
                    A['p68'].append(lo68<=pseudo<=hi68); A['p95'].append(lo95<=pseudo<=hi95); A['w95'].append(hi95-lo95)
                KS[n].append(ks(pit(D[r,:n],th,s)))
    out={}
    for (k,n),A in acc.items():
        out[f'{k}|{n}']={m:float(np.nanmean(np.array(v,float))) for m,v in A.items()}|dict(se95=float(np.sqrt(np.mean(A['c95'])*(1-np.mean(A['c95']))/reps)))
    for n in NL: out[f'eta|{n}']=float(np.mean(eta[n])); out[f'mle_mean|{n}']=float(np.mean(mle[n]))
    return out,{n:np.array(v) for n,v in KS.items()}
if __name__=='__main__':
    nf,f,reps,seed=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); t=time.time()
    ps=json.load(open('pseudotrue.json')); pr=[x['numeric'] for x in ps if x['truth']==70 and x['nf']==nf and x['f']==f and x['zh']==0.035]
    pseudo=pr[0] if pr else 70.0
    out,KS=run(nf,f,reps,seed,pseudo=pseudo); out['_meta']=dict(nf=nf,f=f,reps=reps,seed=seed,pseudo=pseudo,seconds=time.time()-t)
    tag=f'nf{nf}_f{f}'; json.dump(out,open(f'results/statdev_{tag}.json','w'),indent=1); np.savez(f'results/statdev_ks_{tag}.npz',**{str(n):v for n,v in KS.items()})
    print(tag,'seconds',round(time.time()-t,1))
