"""Stage 7 independent re-check (Claude, 2026-12-20). Written separately from the author's scripts: uses combinations
(not permutations) and exact Fractions; no random numbers. Verifies (i) fixed-frame SRSWOR variance, (ii) iid-frame
total variance = sigma^2/n, (iii) two-phase marginal variance with FPC (1-n/N), for frames/laws DIFFERENT from the originals.
Usage: python3 s7_independent_enumeration_check.py"""
from fractions import Fraction as F
from itertools import combinations, product
def mean(v): return sum(v, F(0))/len(v)
def pvar(v): m=mean(v); return sum(((x-m)**2 for x in v), F(0))/len(v)
def S2(v): m=mean(v); return sum(((x-m)**2 for x in v), F(0))/(len(v)-1)
ok=True
# (i) fixed frame, new frame
fr=[F(x) for x in (0,3,3,5,11,12,20)]; M=len(fr)
for n in range(1,M+1):
    means=[mean(s) for s in combinations(fr,n)]       # all C(M,n) subsets equally likely
    ok&= pvar(means)==(1-F(n,M))*S2(fr)/n
# (ii) iid frames from discrete law, M=4, n=1..4; sample = subset of frame
sup=[F(-1),F(2),F(5)]; pr=[F(1,5),F(1,2),F(3,10)]
mu=sum(p*x for p,x in zip(pr,sup)); s2=sum(p*(x-mu)**2 for p,x in zip(pr,sup)); M2=4
for n in range(1,M2+1):
    m1=m2=F(0)
    for idx in product(range(3),repeat=M2):
        w=F(1)
        for k in idx: w*=pr[k]
        v=[sup[k] for k in idx]; ms=[mean(s) for s in combinations(v,n)]
        m1+=w*mean(ms); m2+=w*mean([a*a for a in ms])
    ok&= (m2-m1*m1)==s2/n and m1==mu
# (iii) two-phase, new population
P=[F(x) for x in (2,3,7,8,15,16,21,40)]; N=len(P)
for M_,n in ((5,2),(6,4),(7,3)):
    allm=[]; econd=F(0); cnt=0; fm=[]
    for Fm in combinations(range(N),M_):
        v=[P[i] for i in Fm]; ms=[mean(s) for s in combinations(v,n)]
        allm+=ms; econd+=pvar(ms); cnt+=1; fm.append(mean(v))
    ok&= pvar(allm)==(1-F(n,N))*S2(P)/n
    ok&= econd/cnt==(1-F(n,M_))*S2(P)/n
    ok&= pvar(fm)==(1-F(M_,N))*S2(P)/M_
print("ALL INDEPENDENT EXACT CHECKS PASS =", ok)
