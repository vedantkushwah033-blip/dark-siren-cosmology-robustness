"""Stage 2 check (Claude, 2026-12-20). (A) Independent verification of the exact SRSWOR count of non-existence of the
unpenalised logistic MLE (intercept + one covariate with DISTINCT z) against a brute-force Albert-Anderson/LP test, on random small frames.
(B) Intercept-only non-existence probability [C(N0,n)+C(N1,n)]/C(M,n) for rare-event frames. No Monte Carlo except choosing small test frames (fixed seed).
Usage: python3 s2_mle_existence_check.py"""
import itertools, math, random
import numpy as np
from scipy.optimize import linprog
def exists_mle(z,y):
    """MLE exists iff there is NO (a,b)!=0 with s_i(a+b z_i)>=0 for all i (s=2y-1)  [Albert & Anderson 1984, quasi/complete separation incl. all-equal labels]."""
    s=[2*v-1 for v in y]
    for c in ((1,0),(-1,0),(0,1),(0,-1)):          # normalise: sum of a fixed direction component = +-1 to exclude 0
        # find (a,b) with s_i(a+b z_i)>=0 and  c.(a,b)=1  (feasible for some c in axis directions iff nonzero solution exists, since any nonzero soln has a nonzero coord;
        # sign flip of the solution covers -c)
        A=[[-si,-si*zi] for si,zi in zip(s,z)]; b=[0]*len(z)
        r=linprog([0,0],A_ub=A,b_ub=b,A_eq=[list(c)],b_eq=[1],bounds=[(None,None)]*2,method="highs")
        if r.status==0: return False
    return True
def formula_fail_count(z_sorted_labels,n):
    y=z_sorted_labels; M=len(y); pos=[i for i in range(M) if y[i]==1]; neg=[i for i in range(M) if y[i]==0]
    P,N=len(pos),len(neg); C=lambda a,k: math.comb(a,k) if 0<=k<=a else 0
    tot=C(N,n)+C(P,n)
    for orient in (0,1):               # orient 0: positives left of negatives; orient 1: labels reversed
        pp,nn=(pos,neg) if orient==0 else (neg,pos)
        for i in pp:
            for j in nn:
                if j>i:
                    left=sum(1 for t in pp if t<i); right=sum(1 for t in nn if t>j)
                    tot+=C(left+right,n-2)
    return tot
random.seed(7); bad=0; cases=0
for _ in range(25):
    M=random.choice([6,7,8,9]); y=[random.randint(0,1) for _ in range(M)]
    if sum(y) in (0,M): continue
    z=sorted(random.sample(range(100),M)); z=[float(v) for v in z]
    for n in range(2,M):
        bf=sum(0 if exists_mle([z[i] for i in S],[y[i] for i in S]) else 1 for S in itertools.combinations(range(M),n))
        cases+=1; bad+= bf!=formula_fail_count(y,n)
print(f"(A) cases={cases} mismatches={bad}")
print("(B) intercept-only non-existence probability, M=1500:")
for ev in (24,93,750):
    for n in (100,300,600,1000):
        p=(math.comb(1500-ev,n)+math.comb(ev,n))/math.comb(1500,n)
        print(f"   events={ev:4d} n={n:5d}  P(no MLE)={p:.3e}")
