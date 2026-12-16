"""Experiment A (full): wrapper around detect_boot.run that also saves per-replicate arrays (coverage indicators, KS/CvM statistics, bootstrap p-values, theta_hat).
usage: detect_full.py NF F REPS B SEED OUTPREFIX  (truth 70, zh 0.035, prior [50,90])"""
import sys,json,time; sys.path.insert(0,'exp2')
import numpy as np
from detect_boot import run
if __name__=='__main__':
    a=sys.argv; nf,f,reps,B,seed=float(a[1]),float(a[2]),int(a[3]),int(a[4]),int(a[5]); t=time.time()
    out,rec=run(70.0,nf,f,0.035,reps,B,seed)
    out['_meta']=dict(truth=70.0,nf=nf,f=f,zh=0.035,reps=reps,B=B,seed=seed,prior=[50,90],seconds=time.time()-t,alpha=0.05,grid_boot=0.1,grid_post=0.025,sigma_known=True)
    json.dump(out,open(a[6]+'.json','w'),indent=1)
    np.savez(a[6]+'.npz',**{f'{k}_{n}':np.array(v) for n,d in rec.items() for k,v in d.items()})
    print(a[6],round(time.time()-t,1),'s')
