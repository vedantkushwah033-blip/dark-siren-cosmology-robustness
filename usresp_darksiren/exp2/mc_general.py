"""Experiment B: generality of the multi-event coverage decay. Same design as mc_multi.py (nested pool of 100 events, first n used, same data for both arms,
grid step 0.025, prior [50,90], sigma = nf*c*0.03/truth known) but with truth and hidden-host redshift as parameters. Original experiments untouched.
usage: mc_general.py TRUTH NF F ZH REPS SEED OUT"""
import sys,json,time; sys.path.insert(0,'exp2')
import numpy as np
from core import *
NL=[1,2,3,5,10,30,100]
def run(truth,nf,f,zh,reps,seed):
    s=sigma_of(truth,nf); rng=np.random.default_rng(seed); G=fine_grid(50.,90.)
    D=gen(rng,reps,100,truth,s,f,zh); R={(a,n):dict(c68=[],c95=[],w95=[],err=[]) for a in('omit','oracle') for n in NL}
    for r in range(reps):
        Lo=np.cumsum(loglik_omit(D[r],G,s),axis=0); Lr=np.cumsum(loglik_oracle(D[r],G,s,f,zh),axis=0)
        for n in NL:
            for a,L in (('omit',Lo),('oracle',Lr)):
                q=interval(L[n-1],G,(.16,.5,.84,.025,.975)); x=R[(a,n)]
                x['c68'].append(q[0]<=truth<=q[2]); x['c95'].append(q[3]<=truth<=q[4]); x['w95'].append(q[4]-q[3]); x['err'].append(q[1]-truth)
    out={}
    for (a,n),x in R.items():
        c=np.mean(x['c95']); out[f'{a}|{n}']=dict(cov68=float(np.mean(x['c68'])),cov95=float(c),se95=float(np.sqrt(c*(1-c)/reps)),w95=float(np.mean(x['w95'])),bias=float(np.mean(x['err'])),reps=reps)
    return out
if __name__=='__main__':
    a=sys.argv; truth,nf,f,zh,reps,seed=float(a[1]),float(a[2]),float(a[3]),float(a[4]),int(a[5]),int(a[6]); t=time.time()
    out=run(truth,nf,f,zh,reps,seed); out['_meta']=dict(truth=truth,nf=nf,f=f,zh=zh,reps=reps,seed=seed,prior=[50,90],seconds=time.time()-t)
    json.dump(out,open(a[7],'w'),indent=1); print(a[7],round(out['_meta']['seconds'],1),'s')
