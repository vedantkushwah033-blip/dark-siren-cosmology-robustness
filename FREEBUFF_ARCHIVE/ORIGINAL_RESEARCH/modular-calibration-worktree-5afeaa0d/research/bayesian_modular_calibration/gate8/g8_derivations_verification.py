"""Gate 8, derivation checks (docs/18). Exact rational arithmetic (fractions) wherever the quantity is rational; exact data-space summation
(NOT Monte Carlo) for coverage. No random numbers are used anywhere in this file.
V1  factorisation  P(n,a,b|N,theta) = P(n|N) prod_k Bin(M_k;N_k,theta_k) Hyp(a_k;N_k,M_k,n_k)           [exact, Fractions]
V2  Chapman estimator: E[N_C|N,M] = N - (n+1)C(N-M,n+1)/C(N,n);  E[N_C|N,theta] = N - (N-n)(1-theta)^(n+1)   [exact, Fractions; brute force for tiny N]
V3  Seber variance estimator is exactly unbiased for Var(N_C|N,M) when n+M>=N (classical claim re-checked); delta-method variance vs exact
V4  Cov(a,M | N,theta,n) = n theta (1-theta);  Corr = sqrt(n/N)                                             [exact, brute force]
V5  posterior closed forms (cut, coherent joint, naive joint; flat prior on N, Beta prior on theta) vs brute-force marginalisation over N
V6  exact repeated-sampling coverage of posterior intervals by summing over the whole data space (conditional on fixed N, theta, n)
V7  propriety/tail exponent of the flat-N posterior;  allocation of stratum-proportion information (K=2, exact quadrature)
Output: g8_derivations_verification_results.json"""
import itertools, json, math, sys
from fractions import Fraction as F
from math import comb
import numpy as np
from scipy.special import gammaln
def Bin(k, n, th): return comb(n, k)*th**k*(1-th)**(n-k) if 0 <= k <= n else F(0)
def Hyp(a, N, M, n): return F(comb(M, a)*comb(N-M, n-a), comb(N, n)) if 0 <= a <= min(M, n) and n-a <= N-M else F(0)
res = {}
# ---------------- V1
def V1():
    out = {}
    for Nk, th, n in (((5, 4), (F(2, 5), F(3, 4)), 4), ((6, 3, 4), (F(1, 3), F(1, 2), F(4, 5)), 5), ((7,), (F(3, 10),), 4)):
        N = sum(Nk); K = len(Nk); worst = F(0); tot = F(0); keys = 0
        def comps(total, K):
            if K == 1: yield (total,); return
            for i in range(total+1):
                for r in comps(total-i, K-1): yield (i,)+r
        for nk in comps(n, K):
            if any(nk[k] > Nk[k] for k in range(K)): continue
            for ak in itertools.product(*[range(nk[k]+1) for k in range(K)]):
                for bk in itertools.product(*[range(Nk[k]-nk[k]+1) for k in range(K)]):
                    Mk = [ak[k]+bk[k] for k in range(K)]
                    lhs = F(1)
                    for k in range(K): lhs *= comb(Nk[k], nk[k])*Bin(ak[k], nk[k], th[k])*Bin(bk[k], Nk[k]-nk[k], th[k])
                    lhs /= comb(N, n)
                    rhs = F(1)
                    for k in range(K): rhs *= comb(Nk[k], nk[k])*Bin(Mk[k], Nk[k], th[k])*Hyp(ak[k], Nk[k], Mk[k], nk[k])
                    rhs /= comb(N, n)
                    worst = max(worst, abs(lhs-rhs)); tot += lhs; keys += 1
        out[str(Nk)] = dict(keys=keys, total_probability=str(tot), max_abs_diff=str(worst), exact=(worst == 0 and tot == 1))
    return out
res["V1_factorisation"] = V1()
# ---------------- V2
def chapman(n, M, a): return F((n+1)*(M+1), a+1) - 1
def V2():
    out = {"conditional": {}, "unconditional": {}, "brute_force": {}}
    for N, n, M in [(20, 5, 7), (20, 14, 7), (20, 13, 7), (30, 10, 12), (12, 12, 5), (15, 3, 0), (15, 3, 15)]:
        E = sum(Hyp(a, N, M, n)*chapman(n, M, a) for a in range(0, min(n, M)+1))
        formula = N - F((n+1)*comb(N-M, n+1), comb(N, n))
        out["conditional"][f"N={N},n={n},M={M}"] = dict(exact_E=str(E), formula=str(formula), equal=(E == formula), unbiased=(E == N), n_plus_M_ge_N=(n+M >= N))
    for N, n, th in [(20, 6, F(1, 2)), (25, 8, F(3, 10)), (30, 5, F(7, 10)), (14, 4, F(1, 5))]:
        E = sum(Bin(M, N, th)*Hyp(a, N, M, n)*chapman(n, M, a) for M in range(N+1) for a in range(0, min(n, M)+1))
        formula = N - (N-n)*(1-th)**(n+1)
        out["unconditional"][f"N={N},n={n},theta={th}"] = dict(exact_E=str(E), formula=str(formula), equal=(E == formula))
    # brute force enumeration of (S, R)
    for N, n, th in [(6, 3, F(2, 5)), (7, 2, F(1, 3))]:
        subs = list(itertools.combinations(range(N), n)); E = F(0)
        for S in subs:
            for R in itertools.product((0, 1), repeat=N):
                pr = F(1, len(subs))
                for r in R: pr *= th if r else 1-th
                E += pr*chapman(n, sum(R), sum(R[i] for i in S))
        formula = N-(N-n)*(1-th)**(n+1)
        out["brute_force"][f"N={N},n={n},theta={th}"] = dict(enumerated=str(E), formula=str(formula), equal=(E == formula))
    return out
res["V2_chapman"] = V2()
# ---------------- V3
def V3():
    out = {}
    for N, n, M in [(20, 14, 7), (20, 5, 7), (40, 12, 15), (200, 40, 80), (200, 100, 80)]:
        pm = {a: Hyp(a, N, M, n) for a in range(0, min(n, M)+1)}
        E = sum(p*chapman(n, M, a) for a, p in pm.items()); V = sum(p*(chapman(n, M, a)-E)**2 for a, p in pm.items())
        seber = sum(p*F((n+1)*(M+1)*(n-a)*(M-a), (a+1)**2*(a+2)) for a, p in pm.items())
        delta = F(N*N*(N-M)*(N-n), n*M*(N-1)) if M > 0 else None
        out[f"N={N},n={n},M={M}"] = dict(exact_var=float(V), seber_mean=float(seber), seber_exact_unbiased=(seber == V), n_plus_M_ge_N=(n+M >= N),
                                          delta_var=float(delta), delta_over_exact=float(delta/V), exact_bias=float(E-N))
    return out
res["V3_variance"] = V3()
# ---------------- V4
def V4():
    out = {}
    for N, n, th in [(6, 3, F(2, 5)), (7, 3, F(1, 2))]:
        subs = list(itertools.combinations(range(N), n)); Ea = EM = Eaa = EMM = EaM = F(0)
        for S in subs:
            for R in itertools.product((0, 1), repeat=N):
                pr = F(1, len(subs))
                for r in R: pr *= th if r else 1-th
                a = sum(R[i] for i in S); M = sum(R)
                Ea += pr*a; EM += pr*M; Eaa += pr*a*a; EMM += pr*M*M; EaM += pr*a*M
        cov = EaM-Ea*EM; va = Eaa-Ea*Ea; vm = EMM-EM*EM
        out[f"N={N},n={n},theta={th}"] = dict(cov=str(cov), n_theta_1mtheta=str(n*th*(1-th)), cov_equal=(cov == n*th*(1-th)), var_a_equal=(va == n*th*(1-th)),
                                               var_M_equal=(vm == N*th*(1-th)), corr_squared=str(cov*cov/(va*vm)), n_over_N=str(F(n, N)), corr2_equal=(cov*cov/(va*vm) == F(n, N)))
    return out
res["V4_covariance"] = V4()
# ---------------- V5 closed forms
def lbeta(x, y): return gammaln(x)+gammaln(y)-gammaln(x+y)
def Etheta_inv(x, y, p): # E[theta^-p], p=1,2 (x>p)
    return (x+y-1)/(x-1) if p == 1 else (x+y-1)*(x+y-2)/((x-1)*(x-2))
def closed_moments(x, y, b, shift):   # u = shift + d, d | theta ~ NB(b+1, theta), theta ~ Beta(x,y)
    e1 = Etheta_inv(x, y, 1); e2 = Etheta_inv(x, y, 2)
    mean_d = (b+1)*(e1-1); var_d = (b+1)*(e2-e1) + (b+1)**2*(e2-e1**2)
    return shift+mean_d, var_d
def bnb_pmf(d, b, x, y): return np.exp(gammaln(b+d+1)-gammaln(b+1)-gammaln(d+1)+lbeta(x+b+1, y+d)-lbeta(x, y))
def V5():
    out = {}
    for n, a, M, al, be in [(30, 12, 40, 1.0, 1.0), (60, 25, 70, 1.0, 1.0), (30, 12, 40, 0.5, 0.5)]:
        b = M-a
        # brute-force coherent joint (flat prior on N >= n+b; theta ~ Beta(al,be) integrated analytically)
        Ns = np.arange(n+b, 4_000_000, dtype=float)
        lw = gammaln(Ns-n+1)-gammaln(b+1)-gammaln(Ns-n-b+1) + lbeta(M+al, Ns-M+be)
        w = np.exp(lw-lw.max()); w /= w.sum(); u = Ns-M
        bf_mean = (w*u).sum(); bf_var = (w*u*u).sum()-bf_mean**2
        cm, cv = closed_moments(al+a-1, be+n-a, b, n-a)
        cut_m, cut_v = closed_moments(al+a, be+n-a, b, n-a)
        # naive joint: u ~ NB(M+1, theta), theta ~ Beta(al+a-1, be+n-a)
        nv_m, nv_v = closed_moments(al+a-1, be+n-a, M, 0)
        # brute-force cut: integrate over theta numerically with the exact NB moments
        from scipy.integrate import quad
        from scipy.stats import beta as Beta
        m_th = quad(lambda t: Beta.pdf(t, al+a, be+n-a)*(b+1)*(1-t)/t, 0, 1, limit=200)[0]
        out[f"n={n},a={a},M={M},prior=Beta({al},{be})"] = dict(
            joint_bruteforce_mean=bf_mean, joint_closed_mean=float(cm), joint_bruteforce_var=bf_var, joint_closed_var=float(cv),
            cut_closed_mean=float(cut_m), cut_quad_mean=(n-a)+m_th, cut_closed_var=float(cut_v), naive_closed_mean=float(nv_m), naive_closed_var=float(nv_v),
            truncation_mass_note="sum over N up to 4e6; tail ~N^-(a+1)")
    return out
res["V5_posterior_closed_forms"] = V5()
# ---------------- V6 exact coverage by summation over the data space
def post_pmf(method, n, a, M, N_cap=None, al=1.0, be=1.0):
    b = M-a
    if method == "cut": x, y, bb = al+a, be+n-a, b; shift = n-a
    elif method == "joint": x, y, bb = al+a-1, be+n-a, b; shift = n-a
    elif method == "naive": x, y, bb = al+a-1, be+n-a, M; shift = 0
    if x <= 0: return None, None
    D = 4000
    d = np.arange(D, dtype=float); p = bnb_pmf(d, bb, x, y)
    while p.sum() < 1-1e-9 and D < 400000:
        D *= 4; d = np.arange(D, dtype=float); p = bnb_pmf(d, bb, x, y)
    return shift+d, p
def interval(u, p, lo=0.025, hi=0.975):
    c = np.cumsum(p); c /= c[-1]
    return u[np.searchsorted(c, lo)], u[np.searchsorted(c, hi)]
def plugin_pmf(n, a, M):
    b = M-a; th = (a+1)/(n+2); d = np.arange(0, 20000, dtype=float)
    lp = gammaln(b+d+1)-gammaln(b+1)-gammaln(d+1)+(b+1)*np.log(th)+d*np.log(1-th)
    return (n-a)+d, np.exp(lp)
def V6(N, n, th, tail_a=3):
    out = dict(N=N, n=n, theta=th, f=n/N)
    Ms = [M for M in range(N+1) if math.exp(gammaln(N+1)-gammaln(M+1)-gammaln(N-M+1)+M*math.log(th)+(N-M)*math.log(1-th)) > 1e-14]
    stats = {m: dict(cov=0.0, width=0.0, postvar=0.0, mass=0.0, excluded=0.0) for m in ("cut", "joint", "naive", "plugin")}
    err2 = 0.0; mass_all = 0.0; chap_bias = 0.0
    for M in Ms:
        pM = math.exp(gammaln(N+1)-gammaln(M+1)-gammaln(N-M+1)+M*math.log(th)+(N-M)*math.log(1-th)); utrue = N-M
        for a in range(0, min(n, M)+1):
            if n-a > N-M: continue
            pa = math.exp(gammaln(M+1)-gammaln(a+1)-gammaln(M-a+1)+gammaln(N-M+1)-gammaln(n-a+1)-gammaln(N-M-n+a+1)-(gammaln(N+1)-gammaln(n+1)-gammaln(N-n+1)))
            pr = pM*pa
            if pr < 1e-16: continue
            mass_all += pr; err2 += pr*(float((n+1)*(M+1))/(a+1)-1-N)**2; chap_bias += pr*(float((n+1)*(M+1))/(a+1)-1-N)
            for m in stats:
                if m == "plugin": u, p = plugin_pmf(n, a, M)
                else: u, p = post_pmf(m, n, a, M)
                if u is None or a < tail_a and m != "plugin":
                    stats[m]["excluded"] += pr; continue
                lo, hi = interval(u, p); pn = p/p.sum(); mean = (u*pn).sum(); var = (u*u*pn).sum()-mean**2
                stats[m]["cov"] += pr*(lo <= utrue <= hi); stats[m]["width"] += pr*(hi-lo); stats[m]["postvar"] += pr*var; stats[m]["mass"] += pr
    for m, s in stats.items():
        out[m] = dict(coverage=s["cov"]/s["mass"], mean_width=s["width"]/s["mass"], mean_posterior_var=s["postvar"]/s["mass"], excluded_mass=s["excluded"])
    out["data_space_mass"] = mass_all
    out["exact_var_chapman_error"] = err2/mass_all - (chap_bias/mass_all)**2
    out["exact_bias_chapman"] = chap_bias/mass_all
    out["delta_first_order_var"] = N*(1-th)*(1-n/N)/((n/N)*th)
    return out
res["V6_exact_coverage_target_realised_u"] = [V6(300, 60, 0.5), V6(300, 150, 0.5), V6(600, 120, 0.3), V6(300, 30, 0.5)]
# ---------------- V7a tail exponent of flat-N posterior
def V7a():
    out = {}
    for a in (0, 1, 2, 3, 4):
        n, M = 20, 15; b = M-a
        def lw(N): return gammaln(N-n+1)-gammaln(b+1)-gammaln(N-n-b+1)+lbeta(M+1, N-M+1)
        s = (lw(1e7)-lw(1e6))/(math.log(1e7)-math.log(1e6))
        out[f"a={a}"] = dict(loglog_slope=s, predicted=-(a+1))
    return out
res["V7a_tail_exponent"] = V7a()
# ---------------- V7b allocation of stratum-proportion information (K=2, N known)
def V7b(N=62, M=(24, 10), nk=(12, 8), ak=(8, 3)):
    n = sum(nk); bk = (M[0]-ak[0], M[1]-ak[1]); nodes, wts = np.polynomial.legendre.leggauss(400); t = (nodes+1)/2; wt = wts/2
    feas = [N1 for N1 in range(0, N+1) if N1-nk[0]-bk[0] >= 0 and (N-N1)-nk[1]-bk[1] >= 0 and N1 >= M[0] and N-N1 >= M[1]]
    def lcat(N1):   # log of the catalogue factor on the theta grid, per stratum
        N2 = N-N1; Ns = (N1, N2); out = []
        for k in (0, 1):
            lc = gammaln(Ns[k]-nk[k]+1)-gammaln(bk[k]+1)-gammaln(Ns[k]-nk[k]-bk[k]+1)+bk[k]*np.log(t)+(Ns[k]-nk[k]-bk[k])*np.log1p(-t)
            out.append(lc)
        return out
    def ldesign(N1):
        N2 = N-N1
        return sum(gammaln(Ns+1)-gammaln(q+1)-gammaln(Ns-q+1) for Ns, q in ((N1, nk[0]), (N2, nk[1])))-(gammaln(N+1)-gammaln(n+1)-gammaln(N-n+1))
    lval = [ak[k]*np.log(t)+(nk[k]-ak[k])*np.log1p(-t) for k in (0, 1)]
    L1, L2 = lcat  , None
    Lval2 = np.exp(lval[0])[:, None]*np.exp(lval[1])[None, :]
    wgrid = wt[:, None]*wt[None, :]
    pval = Lval2*wgrid; pval /= pval.sum()                     # module-1 posterior of theta (uniform prior)
    def outcome(weights):
        w = np.array([weights[N1] for N1 in feas]); w /= w.sum(); u2 = np.array([(N-N1)-M[1] for N1 in feas])
        m = (w*u2).sum(); return dict(mean_u2=m, sd_u2=float(np.sqrt((w*u2*u2).sum()-m*m)))
    cat = {N1: np.exp(lcat(N1)[0])[:, None]*np.exp(lcat(N1)[1])[None, :] for N1 in feas}
    des = {N1: math.exp(ldesign(N1)) for N1 in feas}
    def mixed(design_power):
        return {N1: (des[N1]**design_power)*(Lval2*cat[N1]*wgrid).sum() for N1 in feas}
    def cut(design_power):
        Z = sum((des[N1]**design_power)*cat[N1] for N1 in feas)           # per-theta normaliser of module 2
        return {N1: (pval*(des[N1]**design_power)*cat[N1]/Z).sum() for N1 in feas}
    out = dict(
        coherent_exact_likelihood=outcome(mixed(1)), joint_design_factor_omitted_C=outcome(mixed(0)), joint_design_factor_twice=outcome(mixed(2)),
        cut_design_in_module2_B=outcome(cut(1)), cut_design_omitted_C=outcome(cut(0)),
        cut_design_in_module1_A=outcome({N1: des[N1] for N1 in feas}),
        catalogue_only_no_validation_no_design=outcome({N1: (cat[N1]*wgrid).sum() for N1 in feas}),
        known_total_unseen=N-sum(M))
    return out
res["V7b_allocation_K2"] = V7b()
json.dump(res, open("gate8/g8_derivations_verification_results.json", "w"), indent=1, default=str)
print(json.dumps({k: v for k, v in res.items() if k in ("V1_factorisation", "V4_covariance")}, indent=1)[:1500])
print("V2 all exact:", all(v["equal"] for sec in res["V2_chapman"].values() for v in sec.values()))
for k, v in res["V3_variance"].items(): print(k, {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()})
for k, v in res["V5_posterior_closed_forms"].items(): print(k, {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()})
for r in res["V6_exact_coverage_target_realised_u"]: print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if not isinstance(v, dict)}, {m: {kk: round(vv, 4) for kk, vv in r[m].items()} for m in ("cut", "joint", "naive", "plugin")})
print(res["V7a_tail_exponent"]); print(json.dumps(res["V7b_allocation_K2"], indent=1))
