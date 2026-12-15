import sys,itertools,json; sys.path.insert(0,'.')
import numpy as np
from hh_model import *
from scipy.optimize import minimize_scalar
Z=0.7*0.02**2+0.3*0.04**2
def closed(truth,f,zh):
    j=0.02 if zh<0.03 else 0.04 if zh>0.03 else None
    if j is None: return np.nan
    return truth*((1-f)*Z+f*j*j)/((1-f)*Z+f*j*zh)
def expected_ll(truth,nf,f,zh,H):
    s=sigma_of(truth,nf); mus=[C*z/truth for z in (0.02,0.04,zh)]
    d=np.arange(max(1e-6,min(mus)-8*s),max(mus)+8*s,s/60); g=true_density(d,truth,s,f,zh)
    out=np.empty(len(H))
    for i in range(0,len(H),20):
        LL=loglik(d,H[i:i+20],s,'base')
        out[i:i+20]=np.trapezoid(g[:,None]*LL,d,axis=0)
    return out
H=np.arange(40,110.001,0.05)
rows=[]
for truth,nf,f,zh in itertools.product([60,70,80],[.05,.1,.2],[.15,.3,.45],[.025,.03,.035]):
    E=expected_ll(truth,nf,f,zh,H); i=np.argmax(E)
    # constrained to prior
    m=(H>=50)&(H<=90); ic=np.argmax(np.where(m,E,-np.inf))
    rows.append(dict(truth=truth,nf=nf,f=f,zh=zh,numeric=float(H[i]),numeric_prior=float(H[ic]),closed=float(closed(truth,f,zh)),
        ngrid_edge=bool(i in (0,len(H)-1))))
json.dump(rows,open('pseudotrue.json','w'))
import collections
for nf in (.05,.1,.2):
    sel=[r for r in rows if r['nf']==nf and not np.isnan(r['closed'])]
    err=np.array([r['numeric']-r['closed'] for r in sel])
    print('nf',nf,'n',len(sel),'median |num-closed|',np.median(abs(err)),'max',abs(err).max())
for r in rows:
    if r['nf']==.05 and r['truth']==70 and r['f']==.3: print(r)
print('tie cases (zh=.03) numeric shift ratio',[ (r['nf'],r['f'],round(r['numeric']/r['truth'],3)) for r in rows if r['zh']==.03 and r['truth']==70])
