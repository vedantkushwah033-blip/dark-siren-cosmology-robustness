import sys,importlib,numpy as np
def load(path):
    for m in [m for m in sys.modules if m.startswith('dark_siren_robustness')]: del sys.modules[m]
    sys.path.insert(0,path); mod=importlib.import_module('dark_siren_robustness.hardened_inference'); sys.path.pop(0); return mod
new=load('src'); old=load('../oldsrc/cbcca369/src'); bug=load('../oldsrc/f492784f/src')
print(old.__file__); print(new.__file__); print(bug.__file__)
G=np.linspace(25,125,4001); rng=np.random.default_rng(0); md={'old':0,'bug':0}
for _ in range(400):
    truth=rng.choice([60,70,80]); nf=rng.choice([.05,.1,.2]); f=rng.choice([.15,.3,.45]); zh=rng.choice([.025,.03,.035]); s=nf*299792.458*.03/truth
    d=rng.normal(299792.458*rng.choice([.02,.04,zh])/truth,s)
    if d<=0: continue
    kw=dict(prior_min=50,prior_max=90,positive_truncated=True,weights=[.7,.3],missing_weight=f,missing_redshifts=[zh])
    a=new.posterior_h0(G,np.array([.02,.04]),d,s,**kw)
    md['old']=max(md['old'],np.abs(a-old.posterior_h0(G,np.array([.02,.04]),d,s,**kw)).max())
    md['bug']=max(md['bug'],np.abs(a-bug.posterior_h0(G,np.array([.02,.04]),d,s,**kw)).max())
print('max abs posterior-density difference vs current: pre-log-space (cbcca369):',md['old'],' transient commit f492784f:',md['bug'])
