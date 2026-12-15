import sys,json; sys.path.insert(0,'.')
import numpy as np
from hh_model import *
from exact_n1 import intervals, G
def cover_fixed_sigma(truth,s,f,zh,arm,sps=100):
    mus=[C*z/truth for z in (0.02,0.04,zh)]
    d=np.arange(max(1e-6,min(mus)-8*s),max(mus)+8*s,s/sps); g=true_density(d,truth,s,f,zh); mass=np.trapezoid(g,d)
    I=intervals(loglik(d,G,s,arm,f,zh))
    c68=((I[:,0]<=truth)&(truth<=I[:,1]))*1.0; c95=((I[:,2]<=truth)&(truth<=I[:,3]))*1.0
    return np.trapezoid(c68*g,d)/mass,np.trapezoid(c95*g,d)/mass
T=50+(np.arange(80)+.5)*0.5  # midpoints of 80 bins on [50,90]
out={}
for nf in (.05,.1,.2):
    s=nf*C*0.03/70
    for f,zh,arm in ((0.3,0.035,'oracle'),(0.3,0.035,'base'),(0.0,0.035,'base')):
        c=np.array([cover_fixed_sigma(t,s,f,zh,arm) for t in T])
        out[f'{nf}_{f}_{arm}']=dict(marg68=float(c[:,0].mean()),marg95=float(c[:,1].mean()),min95=float(c[:,1].min()),max95=float(c[:,1].max()),min68=float(c[:,0].min()),
          frac95_below_70=float((c[:,1]<.70).mean()),
          bound_check={a_:[float((c[:,1]<.95-dl).mean()),float(min(1,0.05/dl))] for a_,dl in (('d.25',.25),('d.1',.1),('d.05',.05))})
        print(nf,f,arm,{k:(round(v,4) if not isinstance(v,dict) else v) for k,v in out[f'{nf}_{f}_{arm}'].items()},flush=True)
json.dump(out,open('identity.json','w'))
