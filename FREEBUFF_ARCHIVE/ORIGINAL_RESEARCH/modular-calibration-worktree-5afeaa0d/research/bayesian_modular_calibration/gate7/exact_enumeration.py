"""Gate 7, check 1: EXACT enumeration with rational arithmetic (no Monte Carlo, no numpy).
Tiny population: every SRSWOR subset S and every retention vector R is enumerated.
Compares exact moments with the closed forms derived in docs/16.
Run: python3 exact_enumeration.py   -> prints table, writes exact_enumeration_results.json
"""
import itertools, json
from fractions import Fraction as F

def moments(p, n):
    N = len(p)
    subsets = list(itertools.combinations(range(N), n))
    wS = F(1, len(subsets))
    EA = EB = EAA = EBB = EAB = F(0)
    for S in subsets:
        for R in itertools.product((0, 1), repeat=N):
            pr = F(1)
            for i in range(N):
                pr *= p[i] if R[i] else 1 - p[i]
            pr *= wS
            A = F(sum(R[i] for i in S), n)   # validation retained fraction
            B = F(sum(R), N)                 # realised retained fraction = M/N
            EA += pr*A; EB += pr*B; EAA += pr*A*A; EBB += pr*B*B; EAB += pr*A*B
    return dict(EA=EA, EB=EB, VarA=EAA-EA*EA, VarB=EBB-EB*EB, CovAB=EAB-EA*EB,
                VarAminusB=(EAA-EA*EA)+(EBB-EB*EB)-2*(EAB-EA*EB))

def closed_forms(p, n):
    N = len(p); f = F(n, N)
    pb = sum(p)/N
    m = sum(x*(1-x) for x in p)/N
    Sp2 = sum((x-pb)**2 for x in p)/(N-1)
    return dict(EA=pb, EB=pb, VarA=m/n+(1-f)*Sp2/n, VarB=m/N, CovAB=m/N,
                VarAminusB=(1-f)*(m+Sp2)/n)

def stratified_check(p, strata, nk):
    """Exact variance of the post-stratified estimator given stratum sample sizes nk."""
    N = len(p); w = [F(len(s), N) for s in strata]
    subsets = [itertools.combinations(s, k) for s, k in zip(strata, nk)]
    subsets = [list(x) for x in subsets]
    E = E2 = F(0); tot = 1
    for x in subsets: tot *= len(x)
    wS = F(1, tot)
    for combo in itertools.product(*subsets):
        for R in itertools.product((0, 1), repeat=N):
            pr = wS
            for i in range(N): pr *= p[i] if R[i] else 1 - p[i]
            est = sum(w[j]*F(sum(R[i] for i in combo[j]), nk[j]) for j in range(len(strata)))
            E += pr*est; E2 += pr*est*est
    # closed form
    cf = F(0); pbar = sum(p)/N
    for j, s in enumerate(strata):
        Nk = len(s); pk = [p[i] for i in s]; pkb = sum(pk)/Nk
        mk = sum(x*(1-x) for x in pk)/Nk; S2 = sum((x-pkb)**2 for x in pk)/(Nk-1)
        cf += w[j]**2*(mk/nk[j] + (1-F(nk[j], Nk))*S2/nk[j])
    return dict(mean=E, target=pbar, var=E2-E*E, closed=cf)

if __name__ == "__main__":
    out = {}
    cases = {"N6_n3": ([F(2,10),F(35,100),F(1,2),F(6,10),F(8,10),F(9,10)], 3),
             "N6_n2": ([F(1,10),F(3,10),F(1,2),F(1,2),F(7,10),F(95,100)], 2),
             "N5_n4": ([F(2,10),F(4,10),F(5,10),F(7,10),F(9,10)], 4)}
    for name, (p, n) in cases.items():
        ex, cf = moments(p, n), closed_forms(p, n)
        out[name] = {k: {"exact": str(ex[k]), "closed": str(cf[k]), "equal": ex[k] == cf[k]} for k in ex}
        print(name, {k: out[name][k]["equal"] for k in ex})
    p = [F(2,10),F(3,10),F(5,10),F(6,10),F(8,10),F(9,10)]
    st = stratified_check(p, [[0,1,2],[3,4,5]], [1,2])
    out["stratified_N6_nk_1_2"] = {k: str(v) for k, v in st.items()} | {"var_equal": st["var"] == st["closed"], "unbiased": st["mean"] == st["target"]}
    print("stratified", out["stratified_N6_nk_1_2"]["var_equal"], out["stratified_N6_nk_1_2"]["unbiased"])
    assert all(v["equal"] for c in cases for v in out[c].values())
    assert out["stratified_N6_nk_1_2"]["var_equal"] and out["stratified_N6_nk_1_2"]["unbiased"]
    json.dump(out, open("exact_enumeration_results.json", "w"), indent=1)
    print("ALL EXACT CHECKS PASSED")
