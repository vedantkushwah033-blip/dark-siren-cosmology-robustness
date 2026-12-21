"""Exact (deterministic, quadrature) study of cut vs joint vs tempered-feedback posteriors for pi in the thinning model.
NO random numbers, NO Monte Carlo. Grid quadrature on pi (Gauss-Legendre), exact sums over (r,c).
Model Q (analyst/joint): pi~Beta(2,2), r|pi~Bin(v,pi), N~Poisson(mu), mu~Gamma(s,rho) INDEPENDENT of pi, c|N,pi~Bin(N,pi)
   => feedback Z_c(pi)=NB(c; s, rho/(rho+pi)).
Model P* (neutral truth): N|pi~Poisson(Lam/pi), Lam~Gamma(s, rho*) indep of pi => c~NB(s, rho*/(1+rho*)) free of pi (Prop N), rho*=rho/0.5
   (mean catch matches Q at pi=0.5).
Cut posterior f(pi|r) is the exact posterior under P*; joint is the exact posterior under Q.
Losses (expected KL = expected log-score regret vs the true-model posterior), tempered feedback post_eta ∝ f * Z^eta:
   L_Q(eta)=E_Q KL(q||post_eta)   [eta=0: price of cutting = I_Q(pi;C|R)];  L_P(eta)=E_P* KL(f||post_eta) [eta=1: price of feeding back under neutral truth].
"""
import json, numpy as np
from scipy import special as sp
def nbpmf(c, s, p):  # NB(s, p): P(c)=C(c+s-1,c) p^s (1-p)^c
    return np.exp(sp.gammaln(c+s)-sp.gammaln(s)-sp.gammaln(c+1)+s*np.log(p)+c*np.log1p(-p))
x, wq = np.polynomial.legendre.leggauss(1500); pg = 0.5*(x+1); wg = 0.5*wq
prior = 6*pg*(1-pg)
out = {}
for (s, rho, cmax) in ((2, 0.05, 900), (5, 0.1, 400)):
    Z = nbpmf(np.arange(cmax+1)[:, None], s, rho/(rho+pg)[None, :])      # [c,g]
    rhostar = rho/0.5; m = nbpmf(np.arange(cmax+1), s, rhostar/(1+rhostar))
    for v in (5, 10, 20, 40):
        rr = np.arange(v+1)
        A = (prior*wg)[None, :]*np.exp(sp.gammaln(v+1)-sp.gammaln(rr+1)[:, None]-sp.gammaln(v-rr+1)[:, None]+rr[:, None]*np.log(pg)[None, :]+(v-rr)[:, None]*np.log1p(-pg)[None, :])
        Pr = A.sum(1); f = A/Pr[:, None]
        etas = [0, 0.25, 0.5, 0.75, 1.0]
        LQ = np.zeros(len(etas)); LP = np.zeros(len(etas)); mseQ = np.zeros(len(etas)); mseP = np.zeros(len(etas))
        massQ = 0.0; massP = 0.0
        for ri in rr:
            fr = f[ri]
            for c in range(cmax+1):
                zc = Z[c]
                Qrc = Pr[ri]*np.dot(fr, zc); q = fr*zc/np.dot(fr, zc)          # joint posterior
                wQ = Qrc; wP = Pr[ri]*m[c]
                massQ += wQ; massP += wP
                for k, e in enumerate(etas):
                    pe = fr*zc**e; pe = pe/pe.sum()
                    kq = np.sum(q*(np.log(q+1e-300)-np.log(pe+1e-300))); kp = np.sum(fr*(np.log(fr+1e-300)-np.log(pe+1e-300)))
                    LQ[k] += wQ*kq; LP[k] += wP*kp
                    me = np.dot(pe, pg)
                    mseQ[k] += wQ*(np.dot(q, (pg-me)**2)); mseP[k] += wP*(np.dot(fr, (pg-me)**2))
        key = f"s{s}_rho{rho}_v{v}"
        out[key] = dict(etas=etas, L_Q=(LQ/massQ).tolist(), L_P=(LP/massP).tolist(), MSE_Q=(mseQ/massQ).tolist(), MSE_P=(mseP/massP).tolist(), mass_Q=massQ, mass_P=massP)
        print(key, "mass", round(massQ, 6), round(massP, 6), "I_Q=L_Q(0)=%.4f  J=L_P(1)=%.4f" % (LQ[0]/massQ, LP[-1]/massP), "MSE_Q(cut,joint)=%.5f,%.5f MSE_P(cut,joint)=%.5f,%.5f" % (mseQ[0]/massQ, mseQ[-1]/massQ, mseP[0]/massP, mseP[-1]/massP))
json.dump(out, open('research/isba_discovery_q1/misspec_exact_results.json', 'w'), indent=1)
