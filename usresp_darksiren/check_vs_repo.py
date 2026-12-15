import sys; sys.path.insert(0,'../src'); sys.path.insert(0,'.')
import numpy as np
from hh_model import *
from dark_siren_robustness.hardened_inference import posterior_h0, posterior_summary
rng=np.random.default_rng(1)
GRID=np.linspace(25,125,4001); maxd=0; maxq=0
for _ in range(300):
    truth=rng.choice([60,70,80]); nf=rng.choice([.05,.1,.2]); f=rng.choice([0,.15,.3,.45]); zh=rng.choice([.025,.03,.035])
    s=sigma_of(truth,nf); d=rng.normal(C*rng.choice([.02,.04,zh])/truth,s)
    if d<=0: continue
    for arm,kw in (('base',dict(weights=[.7,.3])),('reversed',dict(weights=[.3,.7])),('equal',dict(weights=[.5,.5])),('oracle',dict(weights=[.7,.3],missing_weight=f,missing_redshifts=[zh]))):
        rep=posterior_h0(GRID,Z_LISTED,d,s,prior_min=50,prior_max=90,positive_truncated=True,**kw)
        ll=loglik([d],GRID,s,arm,f,zh)[0]
        m=(GRID>=50)&(GRID<=90); p=np.zeros_like(GRID); p[m]=np.exp(ll[m]-ll[m].max())
        from scipy.integrate import trapezoid
        p/=trapezoid(p[m],GRID[m])
        maxd=max(maxd,np.max(np.abs(p-rep)))
        a=posterior_summary(GRID,rep); b=posterior_summary(GRID,p)
        maxq=max(maxq,abs(a['lower_68']-b['lower_68']),abs(a['upper_95']-b['upper_95']))
print('max abs density diff',maxd,'max quantile diff',maxq)
