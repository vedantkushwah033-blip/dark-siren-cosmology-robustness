"""Gate 8, step 1: exact checks supporting the specification in docs/17 (unknown stratum sizes, same-frame SRSWOR validation).
(1) brute-force enumeration (Fractions) of the exact likelihood P(n_k,a_k,b_k | N_k, theta_k);
(2) with theta ~ Uniform(0,1): P(M | N) = 1/(N+1) exactly (catalogue count alone);
(3) K=1, N unknown, exact posterior of the unseen total u = N - M with and without validation, and the exact pre-posterior variance reduction;
(4) K=2, N known, stratum allocation unknown: exact posterior of u_2 with and without validation.
No Monte Carlo anywhere. Writes g8_spec_verification_results.json."""
import itertools, json, math
from fractions import Fraction as F
from math import comb, lgamma, exp, log
# ---------- (1) enumeration of the exact likelihood
def binom(k, n, th): return comb(n, k) * th**k * (1-th)**(n-k) if 0 <= k <= n else F(0)
def check_likelihood(Nk, theta, n):
    N = sum(Nk); K = len(Nk); strat = [i for k in range(K) for i in [k]*Nk[k]]
    agg = {}
    subsets = list(itertools.combinations(range(N), n))
    for S in subsets:
        for R in itertools.product((0, 1), repeat=N):
            pr = F(1, len(subsets))
            for i in range(N): pr *= theta[strat[i]] if R[i] else 1 - theta[strat[i]]
            nk = [sum(1 for i in S if strat[i] == k) for k in range(K)]
            ak = [sum(R[i] for i in S if strat[i] == k) for k in range(K)]
            Mk = [sum(R[i] for i in range(N) if strat[i] == k) for k in range(K)]
            key = (tuple(nk), tuple(ak), tuple(Mk[k]-ak[k] for k in range(K)))
            agg[key] = agg.get(key, F(0)) + pr
    maxdiff = F(0)
    for (nk, ak, bk), v in agg.items():
        f = F(1)
        for k in range(K): f *= comb(Nk[k], nk[k]) * binom(ak[k], nk[k], theta[k]) * binom(bk[k], Nk[k]-nk[k], theta[k])
        f /= comb(N, n); maxdiff = max(maxdiff, abs(f - v))
    # total probability over all keys that formula assigns (feasible keys) must be 1
    tot = sum(agg.values())
    return dict(keys=len(agg), total=str(tot), max_abs_diff=str(maxdiff), exact=(maxdiff == 0 and tot == 1))
# ---------- (2)
def beta_int_binom(M, N):   # int_0^1 C(N,M) t^M (1-t)^(N-M) dt  as a Fraction
    return comb(N, M) * F(math.factorial(M)*math.factorial(N-M), math.factorial(N+1))
# ---------- (3) K=1
def lpois(N, lam): return -lam + N*log(lam) - lgamma(N+1)
def posterior_K1(n, M, a, lam, Nmax=800):
    b = M - a; w = {}
    for N in range(max(n + b, M, n), Nmax+1):
        lw = lpois(N, lam) + (lgamma(N-n+1)-lgamma(b+1)-lgamma(N-n-b+1)) + lgamma(M+1)+lgamma(N-M+1)-lgamma(N+2)
        w[N] = lw
    return w
def moments_u(w, M):
    mx = max(w.values()); z = {N: exp(v-mx) for N, v in w.items()}; s = sum(z.values())
    m = sum((N-M)*p for N, p in z.items())/s; v = sum((N-M)**2*p for N, p in z.items())/s - m*m
    return m, v, s, mx
def K1_study(n=30, M=40, lam=80.0, Nmax=800):
    # M-only (N >= max(n, M)); prior Poisson(lam); P(M | N) = 1/(N+1)
    w0 = {N: lpois(N, lam) - log(N+1) for N in range(max(n, M), Nmax+1)}
    m0, v0, s0, mx0 = moments_u(w0, M)
    lP_M_only = mx0 + log(s0)
    # pre-posterior: P(a, M) for each feasible a
    rows = []; EV = 0.0; Pm = 0.0; mean_post = []
    for a in range(0, min(n, M)+1):
        b = M - a
        w = posterior_K1(n, M, a, lam, Nmax)
        if not w: continue
        mw = max(w.values()); sw = sum(exp(v-mw) for v in w.values())
        lPa = lgamma(n+1)-lgamma(a+1)-lgamma(n-a+1) + mw + log(sw)      # log P(a, M) (theta integrated)
        m, v, _, _ = moments_u(w, M); rows.append((a, exp(lPa), m, v)); Pm += exp(lPa)
    EV = sum(p*v for a, p, m, v in rows)/Pm
    mean_of_means = sum(p*m for a, p, m, v in rows)/Pm
    var_of_means = sum(p*(m-mean_of_means)**2 for a, p, m, v in rows)/Pm
    return dict(n=n, M=M, lam=lam, check_sum_P_a_M=Pm, check_P_M_only=exp(lP_M_only), rel_check=Pm/exp(lP_M_only)-1,
                postmean_u_M_only=m0, postvar_u_M_only=v0, E_postvar_u_given_M_a=EV, var_of_postmean_given_M=var_of_means,
                total_variance_identity_gap=(v0 - (EV + var_of_means)), mean_of_means=mean_of_means,
                table=[dict(a=a, P=p/Pm, post_mean=m, post_sd=v**.5) for a, p, m, v in rows if p/Pm > 1e-3])
# ---------- (4) K=2, N known
def K2_study(N=62, n=20, M=(24, 10), nk=(12, 8), ak=(8, 3)):
    bk = (M[0]-ak[0], M[1]-ak[1]); out = {}
    def lw_M_only(N1):
        N2 = N - N1
        if N1 < M[0] or N2 < M[1]: return None
        return -log(N1+1) - log(N2+1)
    def lw_val(N1):
        N2 = N - N1; Ns = (N1, N2)
        if any(Ns[k] < nk[k] + bk[k] or Ns[k] < M[k] for k in (0, 1)): return None
        lw = -lgamma(N+1)+lgamma(n+1)+lgamma(N-n+1)    # 1/C(N,n)
        for k in (0, 1):
            lw += log(comb(Ns[k], nk[k])) + log(comb(nk[k], ak[k])) + log(comb(Ns[k]-nk[k], bk[k]))
            lw += lgamma(M[k]+1)+lgamma(Ns[k]-M[k]+1)-lgamma(Ns[k]+2)
        return lw
    for name, fn in (("M_only", lw_M_only), ("M_and_validation", lw_val)):
        w = {N1: fn(N1) for N1 in range(0, N+1) if fn(N1) is not None}
        mx = max(w.values()); z = {k: exp(v-mx) for k, v in w.items()}; s = sum(z.values())
        u2 = {k: (N-k)-M[1] for k in z}
        m = sum(u2[k]*z[k] for k in z)/s; v = sum(u2[k]**2*z[k] for k in z)/s-m*m
        out[name] = dict(post_mean_u2=m, post_sd_u2=v**.5, support=[min(z), max(z)])
    out["known_total_unseen_N_minus_M"] = N - sum(M)
    return out
if __name__ == "__main__":
    res = {}
    res["likelihood_enumeration"] = {name: check_likelihood(Nk, th, n) for name, (Nk, th, n) in {
        "N=(3,2), n=2": ((3, 2), (F(2, 5), F(7, 10)), 2),
        "N=(2,2,1), n=3": ((2, 2, 1), (F(1, 3), F(1, 2), F(4, 5)), 3)}.items()}
    res["uniform_theta_identity"] = {f"N={N},M={M}": str(beta_int_binom(M, N)) == str(F(1, N+1)) for N in (5, 12, 30) for M in range(N+1)}
    res["uniform_theta_identity_all"] = all(res["uniform_theta_identity"].values()); del res["uniform_theta_identity"]
    res["K1"] = [K1_study(30, 40, 80.0), K1_study(30, 40, 40.0), K1_study(60, 40, 80.0)]
    res["K2_N_known"] = K2_study()
    res["K2_N_known_other_validation"] = K2_study(ak=(5, 5))
    json.dump(res, open("gate8/g8_spec_verification_results.json", "w"), indent=1, default=str)
    print(json.dumps(res["likelihood_enumeration"], indent=1)); print("uniform identity:", res["uniform_theta_identity_all"])
    for r in res["K1"]:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k != "table"})
        print("  table:", [(t['a'], round(t['P'], 3), round(t['post_mean'], 1), round(t['post_sd'], 1)) for t in r["table"]][:12])
    print(res["K2_N_known"]); print(res["K2_N_known_other_validation"])
