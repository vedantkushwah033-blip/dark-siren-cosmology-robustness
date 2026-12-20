"""Stage 3 (Claude, 2026-12-20): exact (enumeration, float64) test of the Theorem 7 decomposition in a toy saturated model.
Model: two cells x in {0,1}, true inclusion pi_x. Validation: r_x ~ Bin(n,pi_x) independent of the catalogue.
Estimator (always exists, a toy 'Jeffreys-type' shrinkage fit, NOT the MLE): pihat_x=(r_x+1/2)/(n+1).
Catalogue: each unit i has cell x_i, bounded h_i in {0,1}, weight w_i=1; R_i~Bern(pi_{x_i}) independent.
Hajek functional H(pihat,R)=sum R_i h_i/pihat_{x_i} / sum R_i/pihat_{x_i}; H0=H(pi,R).
Exact quantities: V=Var H; V_cat=Var_R H0; Ecov=E_R Var(H|R); b(R)=E[H|R]-H0 (conditional bias); 
T=2Cov_R(H0,b)  [the full O(1/n) 'cross' block];
Cross_pi = 2Cov_R(H0, g_pi'm_pi)   (first-order term in the pi-parametrisation, m_pi=E pihat-pi),
Cross_logit = 2Cov_R(H0, g_beta'm_beta) (same in the logit parametrisation, m_beta=E logit(pihat)-logit(pi));
Both parametrisations are legitimate expansions; they give DIFFERENT 'cross terms'. Only T is parametrisation-free.
Usage: python3 s3_theorem7_exact_decomposition.py"""
import numpy as np
from scipy.stats import binom
pi=np.array([0.3,0.7]); 
# catalogue structure: per cell, counts of units with h=1 and h=0
units={0:(2,6),1:(6,2)}    # (n_h1, n_h0) per cell
def R_states():
    st=[];pr=[]
    for a0 in range(units[0][0]+1):
     for b0 in range(units[0][1]+1):
      for a1 in range(units[1][0]+1):
       for b1 in range(units[1][1]+1):
        p=(binom.pmf(a0,units[0][0],pi[0])*binom.pmf(b0,units[0][1],pi[0])*binom.pmf(a1,units[1][0],pi[1])*binom.pmf(b1,units[1][1],pi[1]))
        st.append((a0,b0,a1,b1)); pr.append(p)
    st=np.array(st,float); pr=np.array(pr)
    keep=(st[:,0]+st[:,1]+st[:,2]+st[:,3])>0           # non-empty catalogue (Theorem 7 assumption)
    return st[keep],pr[keep]/pr[keep].sum()            # condition on non-empty (probability mass removed is ~1e-8)
S,PR=R_states()
def Hf(p0,p1,S):
    a=S[:,0]/p0+S[:,2]/p1; d=(S[:,0]+S[:,1])/p0+(S[:,2]+S[:,3])/p1
    return a/d
def cov(x,y,w): return (w*(x-(w*x).sum())*(y-(w*y).sum())).sum()
H0=Hf(pi[0],pi[1],S); Vcat=cov(H0,H0,PR)
print("toy: V_cat=%.6f"%Vcat)
print(" n   V        V_cat+Ecov+2Cov(H0,b)+Var(b)   residual   T*n   Cross_pi*n  Cross_logit*n   Ecov*n   E[g'Sg]*n(logit)  |Ecov-E[g'Sg]|*n^2")
for n in (25,50,100,200,400):
    r=np.arange(n+1); p0=binom.pmf(r,n,pi[0]); p1=binom.pmf(r,n,pi[1]); ph=(r+.5)/(n+1)
    # E[H|R], E[H^2|R] over validation outcomes
    EH=np.zeros(len(S)); EH2=np.zeros(len(S))
    for i0 in r:
        for i1 in r:
            w=p0[i0]*p1[i1]
            if w<1e-18: continue
            h=Hf(ph[i0],ph[i1],S); EH+=w*h; EH2+=w*h*h
    EH/=1; 
    varH_given_R=EH2-EH**2; Ecov=(PR*varH_given_R).sum()
    b=EH-H0; V=cov(EH,EH,PR)+Ecov
    T=2*cov(H0,b,PR); 
    comp=Vcat+Ecov+T+cov(b,b,PR)
    # gradients at the truth by central differences
    eps=1e-6
    g_pi=np.stack([(Hf(pi[0]+eps,pi[1],S)-Hf(pi[0]-eps,pi[1],S))/(2*eps),(Hf(pi[0],pi[1]+eps,S)-Hf(pi[0],pi[1]-eps,S))/(2*eps)],1)
    lg=lambda q:np.log(q/(1-q)); ex=lambda t:1/(1+np.exp(-t))
    bt=lg(pi); g_b=np.stack([(Hf(ex(bt[0]+eps),pi[1],S)-Hf(ex(bt[0]-eps),pi[1],S))/(2*eps),(Hf(pi[0],ex(bt[1]+eps),S)-Hf(pi[0],ex(bt[1]-eps),S))/(2*eps)],1)
    m_pi=np.array([(p0*ph).sum()-pi[0],(p1*ph).sum()-pi[1]]); m_b=np.array([(p0*lg(ph)).sum()-bt[0],(p1*lg(ph)).sum()-bt[1]])
    Sig_pi=np.diag([(p0*ph**2).sum()-(p0*ph).sum()**2,(p1*ph**2).sum()-(p1*ph).sum()**2])
    Sig_b=np.diag([(p0*lg(ph)**2).sum()-(p0*lg(ph)).sum()**2,(p1*lg(ph)**2).sum()-(p1*lg(ph)).sum()**2])
    Cpi=2*cov(H0,g_pi@m_pi,PR); Cb=2*cov(H0,g_b@m_b,PR)
    EgSg=(PR*np.einsum('ij,jk,ik->i',g_b,Sig_b,g_b)).sum()
    print(f"{n:4d} {V:.7f} {comp:.7f}  {abs(V-comp):.1e}  {T*n:+.4f}  {Cpi*n:+.4f}  {Cb*n:+.4f}   {Ecov*n:.4f}  {EgSg*n:.4f}  {abs(Ecov-EgSg)*n*n:.3f}")
