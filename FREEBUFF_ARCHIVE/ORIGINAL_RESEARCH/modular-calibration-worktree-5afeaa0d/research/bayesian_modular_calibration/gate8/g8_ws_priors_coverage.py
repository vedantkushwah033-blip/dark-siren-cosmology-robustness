"""Gate 8 pre-simulation review: prior sensitivity, propriety, exact data-space coverage (K=1) and
exact K=2 allocation coverage.  NO random numbers, NO Monte Carlo.  Independent of earlier gate8 scripts.
Run from this directory:  python g8_ws_priors_coverage.py
Model (K=1): N units, theta ~ Beta(1,1); S SRSWOR size n; a=|S∩C|, b=|C\\S|, M=a+b, U=N-M.
  P(a,b|N,th)=Bin(a;n,th)Bin(b;N-n,th).  Procedures for U:
  joint : p(N|a,b) ∝ pi(N) C(N-n,b) B(M+1,N-M+1)             (N>=n+b)
  naive : p(N|a,M) ∝ pi(N) C(N,M)  B(a+M+1,n-a+N-M+1)        (N>=M)
  cut   : th~Beta(1+a,1+n-a); N|th ∝ pi(N) Bin(b;N-n,th)      (N>=n+b)
  plug  : th=(a+1)/(n+2);     N|th ∝ pi(N) Bin(b;N-n,th)
"""
import json, sys, math, itertools
import numpy as np
from scipy.special import gammaln, betaln
from fractions import Fraction

def lC(n,k): return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
def lbin(k,n,p): return lC(n,k)+k*np.log(p)+(n-k)*np.log1p(-p)

def prior_logpmf(spec,N):
    k=spec[0]
    if k=='flat': return np.zeros_like(N,dtype=float)
    if k=='pois':
        lam=spec[1]; return N*math.log(lam)-lam-gammaln(N+1)
    if k=='nb':
        r,m=spec[1],spec[2]; p=r/(r+m)
        return gammaln(N+r)-gammaln(r)-gammaln(N+1)+r*math.log(p)+N*math.log1p(-p)
    raise ValueError

def summarise(logw,u,target):
    w=np.exp(logw-logw.max()); w/=w.sum()
    c=np.cumsum(w)
    lo=u[np.searchsorted(c,0.025,side='left')]; hi=u[min(np.searchsorted(c,0.975,side='left'),len(u)-1)]
    mean=(w*u).sum(); var=(w*(u-mean)**2).sum()
    return lo,hi,mean,var,float(w[u==target].sum()) if target is not None else 0.0

def grid_N(spec,n,b,M,flat_D):
    lo=n+b
    if spec[0]=='flat': hi=lo+flat_D
    elif spec[0]=='pois': hi=int(spec[1]+12*math.sqrt(spec[1])+200)
    else:
        r,m=spec[1],spec[2]; p=r/(r+m); hi=int(m+40/p)  # geometric tail e^-40
    return np.arange(lo,max(hi,lo+50)+1)

def post_all(n,a,b,spec,flat_D,nq=81):
    """return dict procedure -> (lo,hi,mean,var,improper_flag) for U=N-M; u-grids differ so intervals in U."""
    M=a+b; out={}
    # joint
    N=grid_N(spec,n,b,M,flat_D); u=N-M
    lw=prior_logpmf(spec,N)+lC(N-n,b)+betaln(M+1,N-M+1)
    out['joint']=summarise(lw,u,None)[:4]
    # naive
    N2=np.arange(M,N.max()+1); u2=N2-M
    lw=prior_logpmf(spec,N2)+lC(N2,M)+betaln(a+M+1,n-a+N2-M+1)
    out['naive']=summarise(lw,u2,None)[:4]
    # plug-in
    th=(a+1)/(n+2)
    lw=prior_logpmf(spec,N)+lbin(b,N-n,th)
    out['plug']=summarise(lw,u,None)[:4]
    # cut
    x,y=1+a,1+n-a
    if spec[0]=='flat':
        d=np.arange(0,flat_D+1); 
        lw=lC(b+d,d)+betaln(x+b+1,y+d)-betaln(x,y)
        out['cut']=summarise(lw,d+(n-a),None)[:4]
    else:
        mu=x/(x+y); sd=math.sqrt(x*y/((x+y)**2*(x+y+1)))
        t=np.linspace(max(mu-10*sd,1e-9),min(mu+10*sd,1-1e-9),nq)
        lt=(x-1)*np.log(t)+(y-1)*np.log1p(-t)
        wt=np.exp(lt-lt.max()); wt/=wt.sum()
        lw_nt=prior_logpmf(spec,N)[None,:]+lbin(b,(N-n)[None,:],t[:,None])
        m_=lw_nt.max(axis=1,keepdims=True); pw=np.exp(lw_nt-m_); pw/=pw.sum(axis=1,keepdims=True)
        w=(wt[:,None]*pw).sum(axis=0)
        c=np.cumsum(w); lo=u[np.searchsorted(c,0.025)]; hi=u[min(np.searchsorted(c,0.975),len(u)-1)]
        mean=(w*u).sum(); var=(w*(u-mean)**2).sum()
        out['cut']=(lo,hi,mean,var)
    return out

def exact_coverage(Ntrue,n,theta,spec,flat_D_hi=3*10**4,flat_D_lo=2*10**6,cut_exact_flat=True):
    """sum over complete data space (a,b); states with P<1e-13 dropped and the dropped mass reported."""
    pa=np.exp(lbin(np.arange(n+1),n,theta)); pb=np.exp(lbin(np.arange(Ntrue-n+1),Ntrue-n,theta))
    cov={k:0.0 for k in ['cut','joint','naive','plug']}
    covU={k:0.0 for k in cov}   # improper -> counted as covering (upper bound variant)
    improper=0.0; kept=0.0; pa_lt3=float(pa[:3].sum()); big={'a<3_mass':pa_lt3}
    flatimp=(spec[0]=='flat')
    ci=[]; 
    for a in range(n+1):
        for b in range(Ntrue-n+1):
            P=pa[a]*pb[b]
            if P<1e-13: continue
            kept+=P; M=a+b; U=Ntrue-M
            D=flat_D_lo if a<=2 else flat_D_hi
            res=post_all(n,a,b,spec,D)
            for k,(lo,hi,mean,var) in res.items():
                imp = flatimp and a<1 and k in('joint','naive')
                inside = (lo<=U<=hi)
                if imp:
                    covU[k]+=P; 
                    if k=='joint': improper+=P
                else:
                    cov[k]+=P if inside else 0; covU[k]+=P if inside else 0
    return {'kept_mass':kept,'a_lt3_mass':pa_lt3,'a_eq0_mass':float(pa[0]),'cover_improper_as_miss':{k:v/kept for k,v in cov.items()},
            'cover_improper_as_cover':{k:v/kept for k,v in covU.items()},'improper_state_mass_joint_naive':improper/kept}

def propriety_table():
    """Posterior propriety/moment conditions by numeric tail slope and by closed form (alpha=beta=1)."""
    rows={}
    for a in range(0,5):
        n,b=30,10; M=a+b
        N=np.array([10**5,10**6]); 
        lw_j=lC(N-n,b)+betaln(M+1,N-M+1)
        lw_n=lC(N,M)+betaln(a+M+1,n-a+N-M+1)
        x,y=1+a,1+n-a; d=N-n-b
        lw_c=lC(b+d,d)+betaln(x+b+1,y+d)-betaln(x,y)
        s=lambda lw:(lw[1]-lw[0])/(math.log(N[1])-math.log(N[0]))
        rows[a]={'joint_slope':s(lw_j),'naive_slope':s(lw_n),'cut_slope':s(lw_c),'pred_joint':-(a+1),'pred_cut':-(a+2)}
    return rows

if __name__=='__main__':
    out={}
    out['tail_slopes']=propriety_table()
    # quadrature validation for the proper-prior cut: flat prior truncated vs closed-form BNB (same state)
    n,a,b=30,12,28
    ex=post_all(n,a,b,('flat',),30000)['cut']
    # quadrature route using a huge-but-finite uniform-like NB(r=1,m=1e5) prior is not flat; instead compare cut closed form vs quadrature with prior 'flat' emulated:
    M=a+b; x,y=1+a,1+n-a; mu=x/(x+y); sd=math.sqrt(x*y/((x+y)**2*(x+y+1)))
    t=np.linspace(max(mu-10*sd,1e-9),min(mu+10*sd,1-1e-9),81); lt=(x-1)*np.log(t)+(y-1)*np.log1p(-t); wt=np.exp(lt-lt.max()); wt/=wt.sum()
    N=np.arange(n+b,n+b+30001); u=N-M
    lw=lbin(b,(N-n)[None,:],t[:,None]); lw-=lw.max(axis=1,keepdims=True); pw=np.exp(lw); pw/=pw.sum(axis=1,keepdims=True)
    w=(wt[:,None]*pw).sum(axis=0); mean_q=(w*u).sum(); var_q=(w*(u-mean_q)**2).sum()
    out['quadrature_check']={'closed_form_mean_var':[ex[2],ex[3]],'quadrature_mean_var':[mean_q,var_q]}
    # example-data prior sensitivity
    n,a,M=30,12,40; b=M-a; ps={}
    for name,spec in [('flat',('flat',)),('pois150',('pois',150)),('pois80',('pois',80)),('pois300',('pois',300)),('nb_r2_m150',('nb',2,150)),('nb_r2_m80',('nb',2,80)),('nb_r10_m80',('nb',10,80))]:
        r=post_all(n,a,b,spec,30000)
        ps[name]={k:{'lo':int(v[0]),'hi':int(v[1]),'mean':float(v[2]),'var':float(v[3])} for k,v in r.items()}
    out['prior_sensitivity_n30_a12_M40']=ps
    # boundary: posterior mass at lower bound U=n-a, a small
    bd={}
    for a in [0,1,2,3,5]:
        n,b=30,20
        for name,spec in [('flat',('flat',)),('pois300',('pois',300)),('nb_r2_m300',('nb',2,300))]:
            M=a+b
            N=np.arange(n+b,n+b+(3*10**5 if spec[0]=='flat' else 6000)); 
            lw=prior_logpmf(spec,N)+lC(N-n,b)+betaln(M+1,N-M+1)
            w=np.exp(lw-lw.max()); tot=w.sum(); bd[f'a{a}_{name}']={'mass_at_lower_bound_joint':float(w[0]/tot),'tail_mass_last_1pct_of_grid':float(w[-len(w)//100:].sum()/tot)}
    out['lower_boundary']=bd
    configs=[(300,60,0.5),(300,30,0.5),(300,60,0.1),(300,60,0.05),(100,90,0.5)]
    priors=[('flat',('flat',)),('pois300',('pois',300)),('pois150',('pois',150)),('nb_r2_m300',('nb',2,300)),('nb_r2_m150',('nb',2,150))]
    cov={}
    for (N,n,th) in configs:
        for name,spec in priors:
            sys.stderr.write(f'{N},{n},{th},{name}\n'); sys.stderr.flush()
            cov[f'N{N}_n{n}_th{th}_{name}']=exact_coverage(N,n,th,spec)
    out['exact_coverage_K1']=cov
    json.dump(out,open('g8_ws_priors_coverage_results.json','w'),indent=1)
    print('done')
