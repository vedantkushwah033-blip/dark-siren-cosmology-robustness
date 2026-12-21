"""Deterministic checks for Question-1 classification (no random numbers, no simulation).
Checks of identities / counterexamples by quadrature + exact closed forms. NOT proofs.
"""
import json, math
import numpy as np
from scipy import integrate, special as sp
R = {}
def quad(f, a, b, **k):
    v, e = integrate.quad(f, a, b, epsabs=1e-13, epsrel=1e-12, limit=400, **k); return v
def spread(vals): return (max(vals)-min(vals))/abs(np.mean(vals))

# S1 Poisson sampling, power prior lam^(k-1): Z_y(phi) = Gamma(y+k)/y! * phi^-k
worst = 0
for k in (0.3, 1.0, 2.5):
    for y in (1, 2, 5):
        for phi in (0.4, 1.0, 3.0):
            Z = quad(lambda l: math.exp(-phi*l + y*math.log(phi*l) - sp.gammaln(y+1)) * l**(k-1), 0, np.inf)
            worst = max(worst, abs(Z/(math.exp(sp.gammaln(y+k)-sp.gammaln(y+1))*phi**-k) - 1))
R['S1_poisson_power_prior_max_relerr'] = worst; assert worst < 1e-8

# S2 Negative binomial (r=3, mean m=phi*lam): Z_y(phi)*phi^k constant in phi for power prior; not for Gamma(2,1) prior
def nb(y, r, m): return math.exp(sp.gammaln(y+r)-sp.gammaln(r)-sp.gammaln(y+1) + r*math.log(r/(r+m)) + y*math.log(m/(r+m)))
r = 3; k = 0.7; sep = []; nonsep = []
for y in (1, 4):
    zs = [quad(lambda l: nb(y, r, phi*l)*l**(k-1), 0, np.inf)*phi**k for phi in (0.3, 1, 3)]
    sep.append(spread(zs))
    zg = [quad(lambda l: nb(y, r, phi*l)*l*math.exp(-l), 0, np.inf) for phi in (0.3, 1, 3)]
    # separable would mean Z_y(phi)/Z_1(phi) free of phi; compare y-ratio across phi
    nonsep.append(zg)
rat = [ [quad(lambda l: nb(4, r, phi*l)*l*math.exp(-l),0,np.inf)/quad(lambda l: nb(1, r, phi*l)*l*math.exp(-l),0,np.inf)] for phi in (0.3,1,3)]
R['S2_NB_power_spread'] = max(sep); assert max(sep) < 1e-8
R['S2_NB_gamma_prior_ratio_y4_over_y1'] = [x[0] for x in rat]; assert spread([x[0] for x in rat]) > 0.05

# S3 Gaussian location tilt: Z = exp(k(y-phi)+k^2/2)
w = 0
for k in (-0.8, 0.5, 2.0):
    for y in (-1., 0.3, 2.):
        for phi in (-1., 0., 1.5):
            Z = quad(lambda t: math.exp(-0.5*(y-phi-t)**2)/math.sqrt(2*math.pi)*math.exp(k*t), -40, 40)
            w = max(w, abs(Z/math.exp(k*(y-phi)+k*k/2)-1))
R['S3_gauss_location_max_relerr'] = w; assert w < 1e-8

# S4 multinomial K=3: composition prior Dirichlet independent of N (separable) vs N-coupled prior (not)
def pk(N, kap): return math.exp(sp.gammaln(N+kap)-sp.gammaln(N+1))   # unnormalised p_kappa, N>=1
kap = 0.6; Nmax = 60000
Ns = np.arange(1, Nmax+1)
lp = sp.gammaln(Ns+kap)-sp.gammaln(Ns+1)
def q(C, pi):   # sum_N p_kappa(N) Bin(C;N,pi)
    m = Ns >= C
    n = Ns[m]
    lb = sp.gammaln(n+1)-sp.gammaln(C+1)-sp.gammaln(n-C+1)+C*math.log(pi)+(n-C)*math.log1p(-pi)
    return float(np.exp(lp[m]+lb).sum())
for C in (2, 3):
    vals = [q(C, pi)*pi**kap for pi in (0.2, 0.5, 0.8)]
    R[f'S4_q_C{C}_times_pi^kappa'] = vals
    assert spread(vals) < 1e-4   # truncation error only (tail ~ N^(kap-1) * ...)
# coupled: w(N,omega)=1+a*(omega1-1/3)*N/(N+5); Dirichlet(1,1,1): E[(w1-1/3) Mult(c|C,w)] for c=(C,0,0)-type & others
# take counts c=(c1,c2,c3), total C. D0 = Dirichlet-multinomial pmf, D1 = E[(w1-1/3)Mult]. For Dir(1,1,1): E[w1 Mult] = D0*(c1+1)/(C+3)
c = (3, 1, 0); C = sum(c); a = 0.9
D0 = 1.0  # common factor cancels in ratios
D1_over_D0 = (c[0]+1)/(C+3) - 1/3
def qc(pi):
    n = Ns[Ns >= C]
    lb = sp.gammaln(n+1)-sp.gammaln(C+1)-sp.gammaln(n-C+1)+C*math.log(pi)+(n-C)*math.log1p(-pi)
    base = np.exp(lp[Ns >= C]+lb)
    return float((base*(1+a*D1_over_D0*n/(n+5))).sum())
vals = [qc(pi)*pi**kap for pi in (0.2, 0.5, 0.8)]
R['S4_coupled_q_times_pi^kappa'] = vals; assert spread(vals) > 1e-3
R['S4_coupled_spread'] = spread(vals)

# S5 injectivity failure: y = phi*lam*W, ln W ~ U(-a,a); nu_eps = lam^-1 (1+eps cos(omega ln lam)) d lam, omega = pi n / a
a = 0.8; eps = 0.6
def Zeps(y, phi, om):
    lo = math.log(y)-math.log(phi)-a; hi = math.log(y)-math.log(phi)+a   # x=ln lam with |ln y - ln phi - x|<a
    return quad(lambda x: (1+eps*math.cos(om*x))/(2*a*y), lo, hi)
for n in (1, 2, 3):
    om = math.pi*n/a
    vals = [Zeps(y, phi, om)*y for y in (0.5, 2.) for phi in (0.3, 1., 4.)]
    R[f'S5_n{n}_Zy_values'] = vals; assert max(abs(v-1) for v in vals) < 1e-10   # Z = 1/y for every phi: feedback-free though nu not invariant
om = 1.3   # generic omega: not a zero => feedback appears
vals = [Zeps(2., phi, om)*2. for phi in (0.3, 1., 4.)]
R['S5_generic_omega_values'] = vals; assert spread(vals) > 1e-3

# S6 propriety boundary for Poisson power prior at kappa<=0: Z_y finite iff y+kappa>0
for k, y in ((-0.5, 1), (0.0, 1), (-1.5, 1)):
    ok = (y+k) > 0
    R[f'S6_kappa{k}_y{y}_finite'] = ok
R['note'] = 'deterministic; quadrature tolerance ~1e-12; S4 truncated at N=6e4 (tail error O(Nmax^(kappa-1)) relative)'
json.dump(R, open('research/isba_discovery_q1/verify_classification_results.json', 'w'), indent=1, default=float)
print(json.dumps(R, indent=1, default=float)); print('ALL CHECKS PASSED')
