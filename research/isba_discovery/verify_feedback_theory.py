#!/usr/bin/env python3
"""Deterministic verification of the Phase 13 feedback-theory statements (double precision via log-gamma,
exact Fractions where parameters are integers). No random numbers, no Monte Carlo. Imports nothing from the repo.

 V1  separable family: q_c(pi) = sum_{N>=c} p_k(N) C(N,c) pi^c (1-pi)^{N-c} = Gamma(c+k)/c! * pi^{-k},  p_k(N)=Gamma(N+k)/N!
 V1x exact-Fraction check of the coefficient identity behind uniqueness
 V2  non-separability for proper / non-family priors (q_2/q_1 depends on pi)
 V3  K=1 Gate-8 model, flat N prior: cut pmf of N == joint pmf with prior Beta(al+1,be); != joint with Beta(al,be)
 V4  Track-A-type model with N-prior p_k and validation r~Bin(v,pi): cut(al,be) == joint(al+k,be)
 V5  price of cutting: I(pi; c | r) in a proper model, exact summation, scaling with v
"""
import json, sys, math
from fractions import Fraction
import numpy as np
from scipy import integrate
from scipy.special import gammaln, betaln

out = {}
lg = gammaln

# ---------------- V1 ----------------
def log_q_series(kappa, c, pi, Nmax=200000):
    N = np.arange(max(c, 1), Nmax, dtype=float)
    lt = lg(N + kappa) - lg(N + 1) + (lg(N + 1) - lg(c + 1) - lg(N - c + 1)) + c * math.log(pi) + (N - c) * math.log1p(-pi)
    m = lt.max()
    return m + math.log(np.exp(lt - m).sum())
worst = 0.0; n = 0
for kappa in [-0.5, 0.0, 0.5, 1.0, 2.0, 3.5]:
    for c in [1, 2, 3, 5]:
        for pi in [0.1, 0.37, 0.8]:
            got = log_q_series(kappa, c, pi)
            want = lg(c + kappa) - lg(c + 1) - kappa * math.log(pi)
            worst = max(worst, abs(math.exp(got - want) - 1)); n += 1
out['V1_max_rel_err'] = worst; out['V1_cases'] = n
print('V1 max rel err', worst, 'cases', n); assert worst < 1e-9

# exact coefficient identity: binom(c+m-1,m)/binom(c+m,c) == c/(c+m)
ok = all(Fraction(math.comb(c + m - 1, m), math.comb(c + m, c)) == Fraction(c, c + m) for c in range(1, 30) for m in range(0, 60))
out['V1x_exact_identity'] = ok; print('V1x exact identity (c<30,m<60):', ok); assert ok
# exact check kappa=1 (flat) via closed form with Fractions: sum_{N>=c} C(N,c) pi^c x^{N-c} = pi^{-1}  (partial sums converge)
pi = Fraction(3, 5); x = 1 - pi
for c in (1, 2, 4):
    s = sum(Fraction(math.comb(N, c)) * pi**c * x**(N - c) for N in range(c, c + 400))
    assert abs(float(s) - float(1 / pi)) < 1e-12
print('V1x flat prior: q_c = 1/pi exactly (partial sums, c=1,2,4): ok')

# ---------------- V2 ----------------
def q_dense(logpmf, c, pi, Nmax=6000):
    N = np.arange(c, Nmax, dtype=float)
    lt = logpmf(N) + lg(N + 1) - lg(c + 1) - lg(N - c + 1) + c * math.log(pi) + (N - c) * math.log1p(-pi)
    m = lt.max(); return math.exp(m) * np.exp(lt - m).sum()
lam = 30.0
logpois = lambda N: -lam + N * math.log(lam) - lg(N + 1)
s_, rho_ = 2.0, 0.05
lognb = lambda N: lg(N + s_) - lg(s_) - lg(N + 1) + s_ * math.log(rho_ / (1 + rho_)) - N * math.log1p(rho_)
ratios = {}
for name, lp in [('poisson30', logpois), ('negbin_s2_rho0.05', lognb)]:
    r = [q_dense(lp, 2, p) / q_dense(lp, 1, p) for p in (0.2, 0.5, 0.8)]
    ratios[name] = r; print('V2', name, 'q2/q1 at pi=.2,.5,.8:', [round(v, 6) for v in r]); assert max(r) / min(r) > 1.1
out['V2_ratios'] = ratios

# ---------------- V3 ----------------
def norm(v): v = np.asarray(v); return v / v.sum()
def joint_logw(n_, a, b, al, be, Nmax):
    M = a + b; N = np.arange(n_ + b, Nmax, dtype=float)
    return N, (lg(N - n_ + 1) - lg(b + 1) - lg(N - n_ - b + 1)) + betaln(al + M, be + N - M)
def cut_logw(n_, a, b, al, be, Nmax):
    A, B = al + a, be + n_ - a
    d = np.arange(0, Nmax - n_ - b, dtype=float)
    return n_ + b + d, lg(b + d + 1) - lg(d + 1) - lg(b + 1) + betaln(A + b + 1, B + d) - betaln(A, B)
worst3 = 0.0
for (n_, a, b, al, be) in [(30, 12, 28, 1, 1), (30, 12, 28, .5, .5), (40, 15, 35, 2, 3), (20, 9, 10, 1, 1)]:
    Nmax = 400000
    Nc, lc = cut_logw(n_, a, b, al, be, Nmax); pc = norm(np.exp(lc - lc.max()))
    _, ls = joint_logw(n_, a, b, al + 1, be, Nmax); ps = norm(np.exp(ls - ls.max()))
    _, l0 = joint_logw(n_, a, b, al, be, Nmax); p0 = norm(np.exp(l0 - l0.max()))
    d1 = np.abs(pc - ps).max(); d0 = np.abs(pc - p0).max(); worst3 = max(worst3, d1)
    print('V3', (n_, a, b, al, be), 'max|cut - joint(al+1)|=%.2e' % d1, ' max|cut - joint(al)|=%.2e' % d0)
    assert d1 < 1e-13 and d0 > 1e-5
out['V3_max_abs_diff'] = worst3

# ---------------- V4 ----------------
def cut_u(c, k, A, B, umax):
    u = np.arange(umax, dtype=float)
    return norm(np.exp(lg(c + k + u) - lg(c + k) - lg(u + 1) + betaln(A + c + k, B + u) - betaln(A, B)))
def joint_u(c, k, a0, b0, r, v, umax):
    u = np.arange(umax, dtype=float); N = c + u
    lw = lg(N + k) - lg(N + 1) + (lg(N + 1) - lg(c + 1) - lg(u + 1)) + betaln(a0 + r + c, b0 + v - r + u)
    return norm(np.exp(lw - lw.max()))
worst4 = 0.0
for (c, k, a0, b0, r, v) in [(5, .5, 3, 2, 12, 30), (8, 1.0, 2, 2, 20, 40), (3, 2.0, 4, 1, 15, 20), (6, -.5, 2, 3, 9, 25)]:
    umax = 2000000
    cut = cut_u(c, k, a0 + r, b0 + v - r, umax)
    jt = joint_u(c, k, a0 + k, b0, r, v, umax)
    j0 = joint_u(c, k, a0, b0, r, v, umax)
    d1 = np.abs(cut - jt).max(); d0 = np.abs(cut - j0).max(); worst4 = max(worst4, d1)
    print('V4', (c, k, a0, b0, r, v), 'max|cut - joint(a0+k)|=%.2e' % d1, ' max|cut - joint(a0)|=%.2e' % d0)
    assert d1 < 1e-12 and d0 > 1e-6
out['V4_max_abs_diff'] = worst4

# ---------------- V5 ----------------
def cond_MI(v, s, rho, a0=2.0, b0=2.0, cmax=150):
    def logLc(c, pi):
        p = rho / (rho + pi); return lg(c + s) - lg(s) - lg(c + 1) + s * np.log(p) + c * np.log1p(-p)
    total = 0.0
    for r in range(v + 1):
        A, B = a0 + r, b0 + v - r
        lpr = math.lgamma(v + 1) - math.lgamma(r + 1) - math.lgamma(v - r + 1) + betaln(A, B) - betaln(a0, b0)
        dens = lambda pi: np.exp((A - 1) * np.log(pi) + (B - 1) * np.log1p(-pi) - betaln(A, B))
        inner = 0.0
        for c in range(cmax):
            f = lambda pi: dens(pi) * np.exp(logLc(c, pi))
            m = integrate.quad(f, 0, 1, epsabs=0, epsrel=1e-11, limit=200)[0]
            if m < 1e-300: continue
            g = lambda pi: dens(pi) * np.exp(logLc(c, pi)) / m * (logLc(c, pi) - math.log(m))
            kl = integrate.quad(g, 0, 1, epsabs=0, epsrel=1e-10, limit=200)[0]
            inner += m * kl
        total += math.exp(lpr) * inner
    return total
res5 = {}
for (s, rho) in [(2.0, 0.05), (5.0, 0.1)]:
    row = []
    for v in [5, 10, 20, 40]:
        val = cond_MI(v, s, rho); row.append((v, val))
        print('V5 s=%g rho=%g v=%d  I(pi;c|r)=%.6f nats   v*I=%.5f' % (s, rho, v, val, v * val))
    res5['s%g_rho%g' % (s, rho)] = row
out['V5_cond_MI_nats'] = res5
json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else 'verify_feedback_theory_results.json', 'w'), indent=1)
print('ALL CHECKS PASSED')
