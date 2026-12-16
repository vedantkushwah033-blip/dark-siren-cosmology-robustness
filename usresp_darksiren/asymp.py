"""Asymptotic coverage of the nominal posterior interval for the TRUE H0 under omission (one-parameter misspecified model).
theta_hat ~ N(H0dag, J/(n I^2)),  posterior ~ N(theta_hat, 1/(n I)),  I=-E_g l''(H0dag),  J=E_g l'(H0dag)^2.
=> cov_z(n) = Phi(z r - tau) - Phi(-z r - tau),  r = sqrt(Vp/Vs) = I/sqrt(J)... (Vp=1/(nI), Vs=J/(nI^2) -> r=sqrt(I^2/(J I))... see code), tau = sqrt(n) (H0dag-H0*)/sqrt(Vs1)."""
import sys,json; sys.path.insert(0,'.')
import numpy as np
from scipy.stats import norm
from hh_model import *
def moments(truth,nf,f,zh,H0d,h=0.05):
    s=sigma_of(truth,nf); mus=[C*z/truth for z in (0.02,0.04,zh)]
    d=np.arange(max(1e-6,min(mus)-8*s),max(mus)+8*s,s/80); g=true_density(d,truth,s,f,zh)
    Hs=np.array([H0d-h,H0d,H0d+h]); L=loglik(d,Hs,s,'base')
    l1=(L[:,2]-L[:,0])/(2*h); l2=(L[:,2]-2*L[:,1]+L[:,0])/h**2
    I=-np.trapezoid(g*l2,d); J=np.trapezoid(g*l1**2,d); m1=np.trapezoid(g*l1,d)
    return I,J,m1
def cov_asym(n,I,J,delta,z):
    Vs=J/(n*I**2); Vp=1/(n*I); sd=np.sqrt(Vs); r=np.sqrt(Vp/Vs)
    return norm.cdf(z*r-delta/sd)-norm.cdf(-z*r-delta/sd)
if __name__=='__main__':
    ps=json.load(open('pseudotrue.json')); out={}
    for nf in (.05,.1):
        for f in (0.3,):
            H0d=[x['numeric'] for x in ps if x['truth']==70 and x['nf']==nf and x['f']==f and x['zh']==.035][0]
            I,J,m1=moments(70,nf,f,.035,H0d); delta=H0d-70
            out[f'{nf}_{f}']=dict(H0dag=H0d,I=I,J=J,score_mean_at_H0dag=m1,r=float(np.sqrt(I**2/(J*I))*1.0), delta=delta,
              cov95={n:float(cov_asym(n,I,J,delta,1.959963985)) for n in (5,10,30,100)},cov68={n:float(cov_asym(n,I,J,delta,0.9944578832)) for n in (5,10,30,100)},
              tau={n:float(np.sqrt(n)*delta/np.sqrt(J/I**2)) for n in (5,10,30,100)})
            print(nf,f,{k:(v if not isinstance(v,dict) else {a:round(b,3) for a,b in v.items()}) for k,v in out[f'{nf}_{f}'].items()})
    json.dump(out,open('results/asymptotic_coverage.json','w'),indent=1)
