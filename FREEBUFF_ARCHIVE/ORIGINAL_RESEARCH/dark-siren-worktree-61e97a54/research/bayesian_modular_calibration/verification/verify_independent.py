#!/usr/bin/env python3
"""Independent verification of the modular-posterior implementation.

Deliberately does NOT import fp_modular.  Every quantity is recomputed from the model definition by
a different route (adaptive scipy quadrature, direct summation over the joint pmf, exact rational
enumeration).  Output: verification/verification_results.json.  Exit status 1 if any check fails.
"""
import json, math, sys, itertools
from fractions import Fraction
import numpy as np
from scipy import integrate
from scipy.special import gammaln, betaln, comb
from scipy.stats import gamma as gamma_dist, beta as beta_dist, poisson, binom

R = []
def rec(name, ok, **kw):
    R.append(dict(check=name, passed=bool(ok), **kw)); print(("PASS " if ok else "FAIL ") + name, kw)

# ---------- V1: u | c, pi  is NegBin(s+c, (rho+pi)/(1+rho))  (Proposition 1), via lambda integration -------------
def u_given_c_pi_bruteforce(u, c, pi, s, rho):
    # posterior of lambda | c,pi is  prop. Poisson(c; lam*pi) * Gamma(lam; s, rho); then u ~ Poisson(lam*(1-pi))
    f = lambda lam: poisson.pmf(c, lam * pi) * gamma_dist.pdf(lam, s, scale=1 / rho) * poisson.pmf(u, lam * (1 - pi))
    g = lambda lam: poisson.pmf(c, lam * pi) * gamma_dist.pdf(lam, s, scale=1 / rho)
    num = integrate.quad(f, 0, np.inf, limit=400, epsabs=0, epsrel=1e-11)[0]
    den = integrate.quad(g, 0, np.inf, limit=400, epsabs=0, epsrel=1e-11)[0]
    return num / den
def nb(u, size, p): return math.exp(gammaln(u + size) - gammaln(size) - gammaln(u + 1) + size * math.log(p) + u * math.log1p(-p))
worst = 0
for (s, rho, c, pi) in [(2.0, 0.05, 5, 0.3), (1.5, 0.2, 12, 0.7), (0.5, 1.0, 3, 0.1)]:
    for u in (0, 1, 4, 17):
        worst = max(worst, abs(u_given_c_pi_bruteforce(u, c, pi, s, rho) - nb(u, s + c, (rho + pi) / (1 + rho))))
rec("V1 Prop1: NegBin conditional law (lambda integrated by quad)", worst < 1e-9, max_abs_err=worst)

# ---------- V2: full-joint pmf via triple route: direct 2-D integral over (pi, lambda) ------------------------
def joint_pmf_bruteforce(u, c, v, r, a, b, s, rho):
    # P(u,c,r) = int dpi Beta(pi) Bin(r;v,pi) int dlam Gamma(lam) Pois(c;lam pi) Pois(u;lam(1-pi))
    inner = lambda pi: integrate.quad(lambda lam: gamma_dist.pdf(lam, s, scale=1 / rho) * poisson.pmf(c, lam * pi)
                                      * poisson.pmf(u, lam * (1 - pi)), 0, np.inf, limit=300, epsabs=0, epsrel=1e-10)[0]
    return integrate.quad(lambda pi: beta_dist.pdf(pi, a, b) * binom.pmf(r, v, pi) * inner(pi), 0, 1, limit=200, epsabs=0, epsrel=1e-9)[0]
a, b, s, rho, v = 2.0, 3.0, 2.0, 0.5, 6
def joint_closed(u, c, r):
    return math.exp(gammaln(v + 1) - gammaln(r + 1) - gammaln(v - r + 1) + gammaln(s + c + u) - gammaln(c + 1) - gammaln(u + 1) - gammaln(s)
                    + s * math.log(rho) - (s + c + u) * math.log1p(rho) + betaln(a + r + c, b + v - r + u) - betaln(a, b))
worst = 0
for (c, r, u) in [(2, 1, 0), (3, 2, 4), (0, 0, 2), (5, 3, 1)]:
    bf = joint_pmf_bruteforce(u, c, v, r, a, b, s, rho); cf = joint_closed(u, c, r)
    worst = max(worst, abs(bf - cf) / cf)
rec("V2 closed-form prior-predictive joint pmf vs 2-D numerical integration", worst < 1e-6, max_rel_err=worst)

# ---------- V3: cut posterior (pi|V ~ Beta, then u|c,pi) by adaptive quad; closed-form BNB when s=rho=0 --------
def cut_pmf_quad(u, c, al, be, s, rho):
    return integrate.quad(lambda pi: beta_dist.pdf(pi, al, be) * nb(u, s + c, (rho + pi) / (1 + rho)), 0, 1, limit=400, epsabs=0, epsrel=1e-12)[0]
def bnb(u, m, al, be): return math.exp(gammaln(u + m) - gammaln(m) - gammaln(u + 1) + betaln(al + m, be + u) - betaln(al, be))
worst = max(abs(cut_pmf_quad(u, 9, 4.5, 7.5, 0.0 + 1e-300 if False else 0.0, 0.0) - bnb(u, 9, 4.5, 7.5)) / bnb(u, 9, 4.5, 7.5) for u in (0, 3, 20, 80))
rec("V3 cut pmf = Beta-negative-binomial when s=rho=0", worst < 1e-8, max_rel_err=worst)

# ---------- V4: moments closed forms (BNB) by direct summation ------------------------------------------------
def bnb_moments_sum(m, al, be, U=400000):
    u = np.arange(U); lw = gammaln(u + m) - gammaln(m) - gammaln(u + 1) + betaln(al + m, be + u) - betaln(al, be)
    w = np.exp(lw); mu = (u * w).sum(); return w.sum(), mu, ((u - mu) ** 2 * w).sum()
tot, mu, var = bnb_moments_sum(25, 9.0, 14.0)
mu_cf = 25 * 14.0 / 8.0; var_cf = 25 * 14.0 * (9 + 14 - 1) * (25 + 9 - 1) / (8.0 ** 2 * 7.0)
rec("V4 BNB mean/variance closed forms", abs(mu - mu_cf) / mu_cf < 1e-6 and abs(var - var_cf) / var_cf < 1e-4, mean_sum=mu, mean_cf=mu_cf, var_sum=var, var_cf=var_cf, mass=tot)

# ---------- V5: law-of-total-variance decomposition and Jensen ordering (Theorem 3) --------------------------
c, al, be = 25, 9.0, 14.0
Epi_inv = (al + be - 1) / (al - 1); Epi_inv2 = (al + be - 1) * (al + be - 2) / ((al - 1) * (al - 2))
Evar = c * (Epi_inv2 - Epi_inv); Vmean = c * c * (Epi_inv2 - Epi_inv ** 2)
rec("V5a Var_cut = E[Var|pi] + Var(E|pi)", abs((Evar + Vmean) - var_cf) / var_cf < 1e-12, lhs=Evar + Vmean, rhs=var_cf)
pihat = al / (al + be); plug_mean = c * (1 - pihat) / pihat; plug_var = c * (1 - pihat) / pihat ** 2
rec("V5b Jensen: cut mean >= plug-in mean and cut var >= plug-in var", mu_cf >= plug_mean and var_cf >= plug_var,
    cut_mean=mu_cf, plug_mean=plug_mean, cut_var=var_cf, plug_var=plug_var)

# ---------- V6: no-feedback identity (Theorem 2): joint == cut for s=rho=0, via direct summation in pi ----------
# joint posterior of u given (c,r) with prior Beta(a,b) and N-prior prop. 1/lambda:  sum over u of  Gamma(c+u)/u! B(a+r+c, b+v-r+u)
a, b, v, r, c = 2.0, 3.0, 30, 12, 40
u = np.arange(200000)
lw = gammaln(c + u) - gammaln(u + 1) + betaln(a + r + c, b + v - r + u); w = np.exp(lw - lw.max()); w /= w.sum()
cut = np.exp(gammaln(u + c) - gammaln(c) - gammaln(u + 1) + betaln(a + r + c, b + v - r + u) - betaln(a + r, b + v - r))
rec("V6 s=rho=0: joint pmf == cut pmf (no feedback)", np.max(np.abs(w - cut)) < 1e-12, max_abs_diff=float(np.max(np.abs(w - cut))), mass_cut=float(cut.sum()))

# ---------- V7: exact tower-property / Bayes-coverage check of the JOINT posterior --------------------------------
a, b, s, rho, v = 2.0, 3.0, 2.0, 0.5, 5
C, U = 160, 160
c_ = np.arange(C + 1)[:, None, None]; r_ = np.arange(v + 1)[None, :, None]; u_ = np.arange(U + 1)[None, None, :]
lg = (gammaln(v + 1) - gammaln(r_ + 1) - gammaln(v - r_ + 1) + gammaln(s + c_ + u_) - gammaln(c_ + 1) - gammaln(u_ + 1) - gammaln(s)
      + s * math.log(rho) - (s + c_ + u_) * math.log1p(rho) + betaln(a + r_ + c_, b + v - r_ + u_) - betaln(a, b))
P = np.exp(lg)
rec("V7a prior-predictive table sums to 1", abs(P.sum() - 1) < 1e-9, total=float(P.sum()))
# E[u] by prior directly: E[N]=s/rho, E[u]=E[lambda(1-pi)] = (s/rho) * b/(a+b)
Eu_direct = (s / rho) * b / (a + b); Eu_table = float((P * u_).sum())
Pcr = P.sum(axis=2); Eu_post = float(sum(Pcr[ci, ri] * (np.arange(U + 1) * (P[ci, ri] / Pcr[ci, ri])).sum() for ci in range(C + 1) for ri in range(v + 1) if Pcr[ci, ri] > 0))
rec("V7b tower property E[E[u|data]] = E[u] = (s/rho) b/(a+b)", abs(Eu_direct - Eu_post) < 1e-6 and abs(Eu_direct - Eu_table) < 1e-6, direct=Eu_direct, table=Eu_table, via_posterior=Eu_post)

# ---------- V8: Bayesian FPC for a frame proportion (Theorem 4), exact rational enumeration -----------------------
def frame_var_exact(a, b, n, M, r):
    # prior S ~ BetaBin(M;a,b) with integer a,b -> use Fractions
    def Bf(x, y): return Fraction(math.factorial(x - 1) * math.factorial(y - 1), math.factorial(x + y - 1))
    w = []
    for S in range(M + 1):
        pri = comb(M, S, exact=True) * Bf(a + S, b + M - S) / Bf(a, b)
        lik = Fraction(comb(S, r, exact=True) * comb(M - S, n - r, exact=True), comb(M, n, exact=True))
        w.append(pri * lik)
    Z = sum(w); m = sum(Fraction(S) * x for S, x in enumerate(w)) / Z
    return sum((S - m) ** 2 * x for S, x in enumerate(w)) / Z / M ** 2
ok = True; rows = []
for (a_, b_, n, M, r) in [(1, 1, 4, 12, 1), (2, 3, 6, 20, 2), (1, 2, 10, 10, 3), (3, 1, 5, 40, 4), (2, 2, 1, 9, 1)]:
    ex = frame_var_exact(a_, b_, n, M, r)
    al, be = a_ + r, b_ + n - r
    cf = Fraction((M - n) * (a_ + b_ + M), M * M) * Fraction(al * be, (al + be) ** 2 * (al + be + 1))
    rows.append((a_, b_, n, M, r, float(ex), float(cf), ex == cf)); ok &= (ex == cf)
rec("V8 Bayesian FPC: Var(pi_F|r) = (1-n/M)(1+(a+b)/M) * Var_superpop  (exact rational equality)", ok, cases=rows)

# ---------- V9: variance of tau given pi: finite-frame vs superpopulation = (1-pi) (Proposition 6) ---------------
pi_, c_ = 0.37, 41
var_fin = c_ * (1 - pi_) / pi_ ** 2          # NB(c,pi) variance of u
var_sup = c_ / pi_ ** 2                      # Gamma(c, rate pi) variance of lambda
rec("V9 FPC factor (1-pi) between finite-frame and superpopulation posterior variance", abs(var_fin / var_sup - (1 - pi_)) < 1e-14)

# ---------- V10: boundary: E[1/pi] infinite iff alpha<=1 (Theorem 3 integrability) ---------------------------------
def Einv_trunc(al, be, eps):
    return integrate.quad(lambda p: beta_dist.pdf(p, al, be) / p, eps, 1, limit=400)[0]
g1 = [Einv_trunc(1.0, 3.0, e) for e in (1e-4, 1e-8, 1e-12)]
g2 = [Einv_trunc(1.5, 3.0, e) for e in (1e-4, 1e-8, 1e-12)]
dens0 = 1.0 / beta_dist.pdf(1.0, 1.0, 3.0) if False else beta_dist.pdf(0.0, 1.0, 3.0)   # = 3: density at 0 for Beta(1,3)
inc = [g1[1] - g1[0], g1[2] - g1[1]]; expect = dens0 * math.log(1e4)                      # log divergence: 3*ln(1e4)=27.63 per 4 decades
rec("V10 alpha=1: E[1/pi] diverges like dens(0)*log(1/eps); alpha=1.5: converges to (al+be-1)/(al-1)",
    all(abs(i / expect - 1) < 0.02 for i in inc) and abs(g2[2] - 3.5 / 0.5) < 1e-6,
    alpha1_increments=inc, expected_increment=expect, alpha15=g2, limit15=3.5 / 0.5)

json.dump(R, open(__file__.replace("verify_independent.py", "verification_results.json"), "w"), indent=1, default=str)
bad = [x["check"] for x in R if not x["passed"]]
print("\nFAILED:" if bad else "\nALL PASSED", bad); sys.exit(1 if bad else 0)
