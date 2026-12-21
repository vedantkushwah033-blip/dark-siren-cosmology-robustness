"""Deterministic checks (no randomness): (1) Bregman/CGF identities for tempered feedback; (2) two-way unboundedness of KL(q||f)/KL(f||q)."""
import numpy as np
rng_free_f = np.array([0.1,0.2,0.3,0.25,0.15]); Z = np.array([0.5,1.0,2.0,3.5,0.8])
def Lam(e): return np.log(np.sum(rng_free_f*Z**e))
def dLam(e): 
    w=rng_free_f*Z**e; return np.sum(w*np.log(Z))/np.sum(w)
f=rng_free_f; q=f*Z/np.sum(f*Z)
def post(e): p=f*Z**e; return p/p.sum()
def KL(a,b): return np.sum(a*np.log(a/b))
for e in (0,0.25,0.5,0.9,1.0,1.7):
    # KL(q||post_e) = Lam(e)-Lam(1)-(e-1)Lam'(1) ; KL(f||post_e)=Lam(e)-Lam(0)-e*Lam'(0)
    assert abs(KL(q,post(e)) - (Lam(e)-Lam(1)-(e-1)*dLam(1)))<1e-12
    assert abs(KL(f,post(e)) - (Lam(e)-Lam(0)-e*dLam(0)))<1e-12
print("Bregman identities ok")
# two-way unboundedness
for eps,r in ((1e-3,1e3),(1e-5,1e5),(1e-7,1e7)):
    t=eps*r
    f2=np.array([1-eps,eps]); Za=np.array([1.0,r]); qa=f2*Za/np.sum(f2*Za)
    A=(KL(qa,f2),KL(f2,qa))   # eps*r=1: KL(q||f) large, KL(f||q) bounded
    Zb=np.array([r,1.0]); qb=f2*Zb/np.sum(f2*Zb); B=(KL(qb,f2),KL(f2,qb))
    print("eps=%g r=%g  A: KL(q||f)=%.4f KL(f||q)=%.4f | B: KL(q||f)=%.3e KL(f||q)=%.3e"%(eps,r,A[0],A[1],B[0],B[1]))
    assert A[0]/A[1]>1 and B[1]/B[0]>1
print("ALL PHASE-18 CHECKS PASSED")
