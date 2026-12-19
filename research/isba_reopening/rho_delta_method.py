"""Deterministic delta-method calculation of the catalogue-noise share rho (NO simulation, NO random numbers).

Standalone: imports nothing from the repo, modifies no repo code. Constants copied from
src/dark_siren_robustness/generative_selection.py (commit 5afeaa0d / 4c512e03) and the pilot/replicate scripts.
Run:  python rho_delta_method.py
Everything is numerical quadrature of closed-form expressions derived in docs/phase5_rho_delta_method.md.
"""
import json
import numpy as np
from scipy.stats import norm
from scipy.special import expit
from scipy.optimize import brentq, minimize

C = 299_792.458
ZMIN, ZMAX = 0.01, 0.40
SIG, T, H0 = 140.0, 250.0, 70.0
X0, XS = 0.205, 0.195
BETA = -3.9

z = np.linspace(ZMIN, ZMAX, 4001)
dz = z[1] - z[0]
trap = lambda f, ax=-1, dx=None: np.trapezoid(f, dx=dx, axis=ax)
inten = 1.0 + 2.2*np.exp(-0.5*((z-0.105)/0.025)**2) + 1.6*np.exp(-0.5*((z-0.275)/0.040)**2)
fpar = inten/np.trapezoid(inten, z)                       # parent redshift density
w = 1.0 + 1.5*(z-ZMIN)/(ZMAX-ZMIN)                        # event host weight
mu0 = fpar*w/np.trapezoid(fpar*w, z)                      # true event host density (population limit)
wbar = np.trapezoid(fpar*w, z)
x = (z-X0)/XS
x2c = np.trapezoid(fpar*x**2, z)                          # parent-average of x^2 (quadratic_logit_parent_measure)

d = np.linspace(T, 3200.0, 6001)
dd = d[1] - d[0]


def pi_true(gamma):
    # alpha calibrated so the parent-averaged rate equals that of gamma=0, alpha_ref=0 (as in the repo)
    rate = np.trapezoid(fpar*expit(BETA*x), z)
    f = lambda a: np.trapezoid(fpar*expit(a+BETA*x+gamma*(x**2-x2c)), z) - rate
    a = 0.0 if gamma == 0 else brentq(f, -40, 40, xtol=1e-13)
    return expit(a+BETA*x+gamma*(x**2-x2c)), a


def kernels(h):
    m = C*z/h                                             # mean distance per z
    dm = -C*z/h**2
    ph = norm.pdf((d[:, None]-m[None, :])/SIG)/SIG        # phi(d;z)  (d x z)
    dph = ph*((d[:, None]-m[None, :])/SIG**2)*dm[None, :]
    u = (T-m)/SIG
    B = norm.sf(u)
    dB = norm.pdf(u)/SIG*dm
    return ph, dph, B, dB


def sandwich(mu, h, ph, dph, B, dB):
    N = ph@(mu*dz)                                        # trapezoid-ish (uniform grid): fine at this resolution
    dN = dph@(mu*dz)
    beta = np.sum(B*mu)*dz
    dbeta = np.sum(dB*mu)*dz
    return N, dN, beta, dbeta


def score_expect(h, mu_model, mu_true=mu0, h_true=H0):
    """E_true[ d/dh log f(d | h, mu_model) ], true law f0 = f(. | h_true, mu_true)."""
    ph0, _, B0, _ = kernels(h_true)
    N0 = ph0@(mu_true*dz); b0 = np.sum(B0*mu_true)*dz
    f0 = N0/b0
    ph, dph, B, dB = kernels(h)
    N, dN, beta, dbeta = sandwich(mu_model, h, ph, dph, B, dB)
    s = dN/N - dbeta/beta
    return np.sum(f0*s)*dd


def solve_hstar(mu_model, lo=40.0, hi=120.0):
    return brentq(lambda h: score_expect(h, mu_model), lo, hi, xtol=1e-12)


def fisher_and_kappa():
    ph, dph, B, dB = kernels(H0)
    N0, dN0, b0, db0 = sandwich(mu0, H0, ph, dph, B, dB)
    f0 = N0/b0
    s = dN0/N0 - db0/b0
    J = np.sum(f0*s**2)*dd
    # kappa(z): derivative of E_true[score] w.r.t. the host measure in direction delta_z
    t1 = (f0[:, None]*(dph/N0[:, None] - (dN0*N0**-2)[:, None]*ph)).sum(0)*dd
    t2 = dB/b0 - db0*B/b0**2
    kappa = t1 - t2
    return J, kappa, f0, s


def analyse(label, gamma, degree, N, n_e, n_val, verbose=True):
    J, kappa, f0, s = fisher_and_kappa()
    psi = kappa/J
    pit, a_true = pi_true(gamma)
    pbar = np.trapezoid(fpar*pit, z)
    psibar = np.trapezoid(mu0*psi, z)
    # catalogue design variance of Hajek estimator of mu0(psi) given the frame (Bernoulli thinning), large-N form
    vc_unit = np.trapezoid(fpar*(1-pit)/pit*w**2*(psi-psibar)**2, z)/wbar**2     # = N * Var_C
    n_c = N*pbar
    var_C = vc_unit/N
    # validation / sensitivity term (needs a correctly specified fit: gamma=0,deg1  or deg2)
    s_vec = [(1-pit), (1-pit)*x] + ([(1-pit)*(x**2-x2c)] if degree == 2 else [])
    phi_vec = [np.ones_like(z), x] + ([x**2-x2c] if degree == 2 else [])
    k = len(phi_vec)
    g = np.array([-(np.trapezoid(mu0*psi*sj, z) - psibar*np.trapezoid(mu0*sj, z)) for sj in s_vec])
    I = np.array([[np.trapezoid(fpar*pit*(1-pit)*phi_vec[i]*phi_vec[j], z) for j in range(k)] for i in range(k)])
    var_theta_unit = float(g@np.linalg.solve(I, g))      # per validation observation
    VE = 1.0/(n_e*J)
    VT = var_theta_unit/n_val
    rho = var_C/(VE+VT)
    out = dict(label=label, gamma=gamma, degree=degree, N=N, n_e=n_e, n_val=n_val, pbar=pbar, n_c=n_c,
               J=J, sd_E_only=VE**0.5, sd_theta_part=VT**0.5, sd_catalogue=var_C**0.5,
               sd_reported_cut=(VE+VT)**0.5, rho=rho, coverage_P=2*norm.cdf(1.96/np.sqrt(1+rho))-1,
               g=g.tolist(), n_e_over_n_c=n_e/n_c)
    if verbose:
        print(json.dumps({k_: (round(v, 5) if isinstance(v, float) else v) for k_, v in out.items()}))
    return out, psi, kappa


if __name__ == "__main__":
    results = {}
    # --- (1) internal checks -------------------------------------------------------------------
    J, kappa, f0, s = fisher_and_kappa()
    ph, dph, B, dB = kernels(H0)
    print("normalisations: parent", np.trapezoid(fpar, z), "mu0", np.trapezoid(mu0, z), "f0", np.sum(f0)*dd)
    print("score mean under truth (should be ~0):", np.sum(f0*s)*dd)
    # information equality: J = -d/dh E_true[score(h, mu0)] at h=H0 (central finite difference)
    eps = 1e-3
    Jfd = -(score_expect(H0+eps, mu0)-score_expect(H0-eps, mu0))/(2*eps)
    print("J (outer product) =", J, " J (-dScore/dh) =", Jfd)
    results["J"] = J; results["J_fd"] = Jfd
    # finite-difference check of the host-measure derivative: h*(mu0 + e*nu) - h0 ~ e * nu(kappa)/J
    nu = np.sin(2*np.pi*(z-ZMIN)/(ZMAX-ZMIN))*mu0            # perturbation; mass approx 0 after centring
    nu = nu-mu0*np.trapezoid(nu, z)
    hs0 = solve_hstar(mu0)                                    # quadrature baseline (differs from H0 by ~1e-3 discretisation error)
    print("baseline h*(mu0) =", hs0)
    for e in (1e-3, 1e-2):
        hs = solve_hstar(mu0+e*nu)
        print(f"FD check e={e}: (h*(mu0+e nu)-h*(mu0))/e = {(hs-hs0)/e:.6f}   delta-method nu(kappa)/J = {np.trapezoid(nu*kappa, z)/J:.6f}")
    results["fd_check"] = {"baseline": hs0, "fd": (solve_hstar(mu0+1e-3*nu)-hs0)/1e-3, "dm": float(np.trapezoid(nu*kappa, z)/J)}
    # finite-difference check of dh/dtheta for gamma=0, degree 1 (population plug-in measure mu_theta ∝ f w pi0/pi_theta)
    pit0, a0 = pi_true(0.0)
    def mu_theta(da, db):
        pith = expit(a0+da+(BETA+db)*x)
        m = fpar*w*pit0/pith
        return m/np.trapezoid(m, z)
    g_fd = [(solve_hstar(mu_theta(1e-3, 0))-solve_hstar(mu_theta(-1e-3, 0)))/2e-3,
            (solve_hstar(mu_theta(0, 1e-3))-solve_hstar(mu_theta(0, -1e-3)))/2e-3]
    _, psi, _ = analyse("scratch", 0.0, 1, 1200, 30, 300, verbose=False)
    print("dh/dtheta finite-difference:", g_fd)
    results["g_fd"] = g_fd
    # --- (2) scenarios --------------------------------------------------------------------------
    scen = []
    for (N, ne) in ((1200, 30), (4000, 30), (12000, 250), (1200, 250), (120000, 250)):
        for nv in (100, 300, 1000):
            scen.append(analyse("gamma0_deg1", 0.0, 1, N, ne, nv)[0])
    for gamma in (-1.0, 1.0):
        scen.append(analyse(f"gamma{gamma:+.0f}_deg2_correct", gamma, 2, 1200, 30, 300)[0])
    results["scenarios"] = scen
    # --- (3) regime scaling: rho(b) at fixed a, large N ----------------------------------------
    r = analyse("scaling", 0.0, 1, 1200, 30, 300, verbose=False)[0]
    kap1 = r["n_c"]*r["sd_catalogue"]**2*r["J"]      # n_c Var_C J
    print("kappa1 = n_c*Var_C*J =", kap1, " (rho = (n_e/n_c) kappa1 / (1 + a kappa2))")
    results["kappa1"] = kap1
    # --- (4) misspecification bias: degree-1 fit when gamma != 0 (H2 fails) ----------------------
    mis = []
    for gamma in (-1.0, 1.0):
        pit, _ = pi_true(gamma)
        def kl(th):
            p = expit(th[0]+th[1]*x)
            return -np.trapezoid(fpar*(pit*np.log(p)+(1-pit)*np.log(1-p)), z)
        th = minimize(kl, [0.0, -3.0], method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-14)).x
        pith = expit(th[0]+th[1]*x)
        m = fpar*w*pit/pith; mu_star = m/np.trapezoid(m, z)
        hs = solve_hstar(mu_star)
        # sd of the cut posterior at n_e=30, n_val=300 for scale
        sd = analyse("tmp", 0.0, 1, 1200, 30, 300, verbose=False)[0]["sd_reported_cut"]
        mis.append(dict(gamma=gamma, theta_star=th.tolist(), h_star=hs, bias=hs-solve_hstar(mu0), sd_at_ne30_nv300=sd,
                        delta_in_sd=(hs-solve_hstar(mu0))/sd, n_e_where_bias_equals_one_sd=None))
        print("MISSPEC", json.dumps(mis[-1]))
    results["misspecification"] = mis
    json.dump(results, open("rho_delta_method_results.json", "w"), indent=1, default=float)
