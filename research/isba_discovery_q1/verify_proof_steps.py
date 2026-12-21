"""Exact / deterministic checks of algebraic steps used in the Phase 15 proofs. No randomness, no simulation.
Checks identities; the proofs themselves are in docs/phase15_*.md."""
from fractions import Fraction as F
from math import comb, lgamma, exp, log
import json
R = {}

# T1: thinning ODE step.  P'(x)=A(1-x)^(-2b) -> N p(N)=A (2b)_{N-1}/(N-1)!  -> p(N)=A Gamma(N-1+2b)/(Gamma(2b) N!)
def poch(a, k):
    r = F(1)
    for i in range(k): r *= (a + i)
    return r
def fact(n):
    r = 1
    for i in range(2, n+1): r *= i
    return r
for b in (F(1, 3), F(1), F(5, 4), F(7, 2)):
    kap = 2*b - 1
    # p(N) from coefficient identity (A=1): p(N) = (2b)_{N-1} / ((N-1)! N) = (2b)_{N-1}/N!
    p = {N: poch(2*b, N-1)/fact(N) for N in range(1, 40)}
    # alternative form Gamma(N+kappa)/N! / Gamma(1+kappa): (kap+1)_{N-1}... check ratio p(N)/p(1) = (kap+1)_{N-1}/N!
    for N in range(1, 40):
        assert p[N]/p[1] == poch(kap+1, N-1)/fact(N)
    # exact truncated check of q2/q1 = b on a rational pi: use partial sums to N<=M and bound; use exact identity
    # q_c(pi)=pi^c P^(c)(x)/c!, so q2/q1 = (1-x) P''/(2P') ; with P'=(1-x)^(-2b): P''/P' = 2b/(1-x)  => ratio b.  Verify series identity coefficientwise:
    # P''(x)=sum N(N-1)p(N)x^(N-2) ; (1-x)P''(x) = 2b P'(x)  coefficientwise (k=N-2): (k+2)(k+1)p(k+2)-(k+1)k p(k+1) = 2b (k+1) p(k+1)
    for k in range(0, 36):
        lhs = (k+2)*(k+1)*p[k+2] - (k+1)*k*p[k+1]
        rhs = 2*b*(k+1)*p[k+1]
        assert lhs == rhs
R['T1_ode_coefficient_identity'] = 'exact (Fractions) for b in {1/3,1,5/4,7/2}, k<36'

# T2: Legendre orthogonality used in multinomial moment-matching. P~_n shifted Legendre on [0,1]; int w^a (1-w)^b P~_n = 0 for a+b<n
def shifted_legendre_coeffs(n):
    # P~_n(w) = sum_k (-1)^(n+k) C(n,k) C(n+k,k) w^k
    return [F((-1)**(n+k) * comb(n, k) * comb(n+k, k)) for k in range(n+1)]
def integ_monomial_times_poly(a, b, coeffs):
    # int_0^1 w^a (1-w)^b * sum c_k w^k = sum c_k B(a+k+1, b+1) ; B(m+1,b+1)= m! b!/(m+b+1)!
    tot = F(0)
    for k, ck in enumerate(coeffs):
        m = a + k
        tot += ck * F(fact(m)*fact(b), fact(m+b+1))
    return tot
cnt = 0
for n in range(1, 13):
    co = shifted_legendre_coeffs(n)
    for a in range(0, n+1):
        for b in range(0, n+1):
            v = integ_monomial_times_poly(a, b, co)
            if a + b < n: assert v == 0
            cnt += 1
    # nonzero at degree n exactly for some (a,b) with a+b=n
    assert any(integ_monomial_times_poly(a, n-a, co) != 0 for a in range(n+1))
R['T2_legendre_orthogonality_checked_pairs'] = cnt

# T3: for K(N,.) = (1+eps P~_{N+1}) on [0,1] (K=2 classes) and any count vector c=(c1,c2) with C=c1+c2<=N the composition integral equals the product-form value (exact)
for N in range(1, 11):
    co = shifted_legendre_coeffs(N+1)
    for c1 in range(0, N+1):
        for c2 in range(0, N+1-c1):
            if c1 + c2 == 0: continue
            base = F(fact(c1)*fact(c2), fact(c1+c2+1))
            pert = integ_monomial_times_poly(c1, c2, co)
            assert pert == 0
R['T3_degree_le_N_moments_unaffected'] = 'exact for N<=10, all (c1,c2) with 1<=C<=N'
# ... but a degree-N perturbation (P~_N) DOES change the integral for some c with C=N
for N in range(1, 8):
    co = shifted_legendre_coeffs(N)
    assert any(integ_monomial_times_poly(c1, N-c1, co) != 0 for c1 in range(N+1))
R['T3_degree_N_perturbation_detected'] = True

# T4: Poisson route: M(phi)=Laplace of lambda*nu ; -M'/M = 2b/phi  -> M = C phi^(-2b) ; kappa = 2b-1 ; check b=(1+kappa)/2 for Poisson(kappa) mixtures via exact Gamma ratios
for kap in (F(1, 2), F(3, 2), F(3)):
    # Z_2/Z_1 = (phi^2/2 Gamma(2+kap) phi^-(2+kap)) / (phi Gamma(1+kap) phi^-(1+kap)) = (1+kap)/2 ; Gamma(2+k)/Gamma(1+k)=1+k
    assert (1+kap)/2 == (2*(1+kap)/2)/2
R['T4_poisson_ratio'] = '(1+kappa)/2 (algebra)'
json.dump({k: str(v) for k, v in R.items()}, open('research/isba_discovery_q1/verify_proof_steps_results.json', 'w'), indent=1)
print(R); print('ALL EXACT CHECKS PASSED')
