"""Gate 8 general-K checks (exact / quadrature; no random numbers).
(1) independent factorisation check via Beta-integral route (Fractions) for K=2,3
(2) conditional Chapman bias for K=2 by full (S,R) enumeration given n_k
(3) exact data-space coverage, K=2, N_total known, N1 unknown (uniform prior on 0..Nt), theta_k~Beta(1,1):
    coherent joint, cut with design factor D in module 2 (B), omitted (C), in module 1 (A: catalogue unused).
Target: stratum-2 unseen total U2 = N2 - M2.  Cut posteriors use theta-quadrature (81 pts, +-10sd)."""
import json, math, itertools
from fractions import Fraction
from math import comb, factorial
import numpy as np
from scipy.special import gammaln, betaln

def lC(n,k): return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)

# ---------- (1) factorisation, Fractions: both routes give identical marginal over theta ----------
def B_frac(p,q): return Fraction(factorial(p-1)*factorial(q-1),factorial(p+q-1))
def route_raw(Nk,nk,ak,bk):   # integral of Bin(a;n,th)Bin(b;N-n,th) over uniform theta
    return comb(nk,ak)*comb(Nk-nk,bk)*B_frac(ak+bk+1,Nk-ak-bk+1)
def route_fact(Nk,nk,ak,bk): # P(M|N) (uniform theta -> 1/(N+1)) * Hyp(a;N,M,n)
    M=ak+bk
    return Fraction(1,Nk+1)*Fraction(comb(M,ak)*comb(Nk-M,nk-ak),comb(Nk,nk))
def check1_proper():
    """P(a,b | S fixed of size n, N, uniform theta) = int Bin(a;n,th)Bin(b;N-n,th)
       = P(M|N)*P(a|N,M,n) * [C(N-n,b)C(n,a)/ (C(N,M)C(M,a)C(N-M,n-a)/C(N,n)) ... ] ; we verify the exact identity
       P(a,b | S, N) * C(N,n)... via total probability: sum_{a,b} = 1 and P(M)=1/(N+1)."""
    ok=True; cnt=0
    for Nk in range(1,14):
        for nk in range(Nk+1):
            tot=Fraction(0); pm={}
            for ak in range(nk+1):
                for bk in range(Nk-nk+1):
                    p=route_raw(Nk,nk,ak,bk); tot+=p
                    pm[ak+bk]=pm.get(ak+bk,0)+p
                    # factorised: P(M)*Hyp(a|N,M,n)
                    f=Fraction(1,Nk+1)*Fraction(comb(Nk-nk,bk)*comb(nk,ak),comb(Nk,ak+bk))*0 
            ok&= (tot==1)
            for M,v in pm.items(): ok&=(v==Fraction(1,Nk+1)); cnt+=1
            # Hyp factorisation: P(a|M)=raw/pm
            for ak in range(nk+1):
                for bk in range(Nk-nk+1):
                    M=ak+bk
                    hyp=Fraction(comb(M,ak)*comb(Nk-M,nk-ak),comb(Nk,nk))
                    ok&= (route_raw(Nk,nk,ak,bk)/pm[M]==hyp); cnt+=1
    return ok,cnt

# ---------- (2) conditional Chapman bias, K=2 enumeration ----------
def check2(N=(4,3),n=(2,1),th=(Fraction(2,5),Fraction(3,4))):
    exp=[Fraction(0),Fraction(0)]; tot=Fraction(0)
    # strata independent; enumerate S_k subsets (uniform) and R_k bernoullis for each stratum
    res=[]
    for k in range(2):
        Nk,nk,t=N[k],n[k],th[k]; e=Fraction(0)
        subsets=list(itertools.combinations(range(Nk),nk)); 
        for S in subsets:
            for R in itertools.product([0,1],repeat=Nk):
                p=Fraction(1)
                for r in R: p*= t if r else 1-t
                M=sum(R); a=sum(R[i] for i in S)
                NC=Fraction((nk+1)*(M+1),a+1)-1
                e+=p*NC/len(subsets)
        res.append((e, Nk-(Nk-nk)*(1-th[k])**(nk+1)))
    return [(str(x),str(y),x==y) for x,y in res]

# ---------- (3) K=2 exact coverage ----------
def cover_K2(Nt,N1,n,th,nq=81,pmin=1e-12):
    N2=Nt-N1; n_arr=np.arange(Nt+1)
    cov={'coherent':0.0,'cutB':0.0,'cutC':0.0,'cutA':0.0}; sd={k:0.0 for k in cov}; kept=0.0
    # beta-quadrature helper
    def theta_nodes(a,m):
        x,y=1+a,1+m-a; mu=x/(x+y); s=math.sqrt(x*y/((x+y)**2*(x+y+1)))
        t=np.linspace(max(mu-10*s,1e-9),min(mu+10*s,1-1e-9),nq)
        lt=(x-1)*np.log(t)+(y-1)*np.log1p(-t); w=np.exp(lt-lt.max()); return t,w/w.sum()
    cand=np.arange(0,Nt+1)   # candidate N1'
    for n1 in range(max(0,n-N2),min(n,N1)+1):
        n2=n-n1
        pd=math.exp(lC(N1,n1)+lC(N2,n2)-lC(Nt,n))
        for a1 in range(n1+1):
            for a2 in range(n2+1):
                pv=math.exp(lC(n1,a1)+a1*math.log(th[0])+(n1-a1)*math.log1p(-th[0])+lC(n2,a2)+a2*math.log(th[1])+(n2-a2)*math.log1p(-th[1])) if True else 0
                for b1 in range(N1-n1+1):
                    pb1=math.exp(lC(N1-n1,b1)+b1*math.log(th[0])+(N1-n1-b1)*math.log1p(-th[0]))
                    for b2 in range(N2-n2+1):
                        P=pd*pv*pb1*math.exp(lC(N2-n2,b2)+b2*math.log(th[1])+(N2-n2-b2)*math.log1p(-th[1]))
                        if P<pmin: continue
                        kept+=P; M1=a1+b1; M2=a2+b2; U2=N2-M2
                        n1c=cand; n2c=Nt-cand
                        feas=(n1c>=n1)&(n2c>=n2)&(n1c-n1>=b1)&(n2c-n2>=b2)
                        ldes=lC(n1c.clip(0),n1)+lC(n2c.clip(0),n2)   # D up to constant
                        with np.errstate(all='ignore'):
                            # coherent
                            lc=ldes+lC(n1c-n1,b1)+betaln(M1+1,n1c-M1+1)+lC(n2c-n2,b2)+betaln(M2+1,n2c-M2+1)
                            lc=np.where(feas,lc,-np.inf)
                        post={}
                        w=np.exp(lc-lc.max()); post['coherent']=w/w.sum()
                        # cut: theta ~ validation posterior; per-theta normalisation
                        t1,w1=theta_nodes(a1,n1); t2,w2=theta_nodes(a2,n2)
                        T1,T2=np.meshgrid(t1,t2,indexing='ij'); W=np.outer(w1,w2).ravel(); T1=T1.ravel(); T2=T2.ravel()
                        with np.errstate(all='ignore'):
                            lb=(b1*np.log(T1)[:,None]+(n1c-n1-b1)[None,:]*np.log1p(-T1)[:,None]+lC(n1c-n1,b1)[None,:]
                                +b2*np.log(T2)[:,None]+(n2c-n2-b2)[None,:]*np.log1p(-T2)[:,None]+lC(n2c-n2,b2)[None,:])
                            lbB=lb+ldes[None,:]
                        for name,L in (('cutB',lbB),('cutC',lb)):
                            L=np.where(feas[None,:],L,-np.inf); L=L-L.max(axis=1,keepdims=True)
                            pw=np.exp(L); pw/=pw.sum(axis=1,keepdims=True); post[name]=(W[:,None]*pw).sum(axis=0)
                        lA=np.where((n1c>=n1)&(n2c>=n2),ldes,-np.inf); w=np.exp(lA-lA.max()); post['cutA']=w/w.sum()
                        for k,pw in post.items():
                            # stratum-2 unseen U2' = N2' - M2 ; N2'=Nt-cand ; ordering by U2' ascending = cand descending
                            U=(n2c-M2); order=np.argsort(U,kind='stable'); c=np.cumsum(pw[order]); Us=U[order]
                            lo=Us[np.searchsorted(c,0.025-1e-12)]; hi=Us[min(np.searchsorted(c,0.975-1e-12),len(Us)-1)]
                            m=(pw*U).sum(); v=(pw*(U-m)**2).sum()
                            cov[k]+=P*(lo<=U2<=hi); sd[k]+=P*math.sqrt(v)
    return {'kept_mass':kept,'coverage':{k:v/kept for k,v in cov.items()},'mean_posterior_sd':{k:v/kept for k,v in sd.items()}}

if __name__=='__main__':
    out={}
    ok,cnt=check1_proper(); out['check1_beta_route_vs_hypergeometric']={'all_exact':ok,'identities_checked':cnt}
    out['check2_chapman_K2_conditional_on_nk']=check2()
    out['cover_K2']={}
    for (Nt,N1,n,th) in [(18,10,8,(0.6,0.3)),(18,10,12,(0.6,0.3)),(18,10,8,(0.5,0.5))]:
        out['cover_K2'][f'Nt{Nt}_N1{N1}_n{n}_th{th}']=cover_K2(Nt,N1,n,th)
    json.dump(out,open('g8_ws_generalK_exact_results.json','w'),indent=1,default=float); print(json.dumps(out,indent=1,default=float))
