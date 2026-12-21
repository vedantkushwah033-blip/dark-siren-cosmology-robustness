"""E1: exact deterministic regret study (no random numbers; Gauss-Legendre quadrature on pi; exact sums over r,c).
Q  (joint model): pi~Beta(a,b); r|pi~Bin(v,pi); N~Poisson(mu), mu~Gamma(s,rho) indep of pi => Z_c(pi)=NB(c;s,rho/(rho+pi)).
P* (neutral truth, SAME marginals of pi, r and c as Q): pi,r as Q; c ~ m(c)=E_{pi~prior} Z_c(pi) independent of pi (and r).
   m is mixed Poisson (mixture over pi of NB), so Prop N applies: N|pi ~ Poisson(Lam/pi), Lam ~ mixture of Gamma(s,rho/pi) over pi.
Posteriors: cut f(pi|r) ; joint q ∝ f Z_c ; tempered post_eta ∝ f Z_c^eta.
Per data (r,c):  Lam(eta)=log E_f Z^eta.  Regret of post_eta against the oracle of truth T:
   under Q : D_Q(eta)=Lam(eta)-Lam(1)-(eta-1)Lam'(1);   under P*: D_P(eta)=Lam(eta)-eta*Lam'(0).
Averaged over each truth's (r,c) law:  A_Q(eta)=E_Q D_Q, A_P(eta)=E_P* D_P.  I=A_Q(0)=I(pi;C|R);  J=A_P(1).
Mixture truth T_w (latent regime shared per dataset): regret R_w(eta)=w A_Q(eta)+(1-w) A_P(eta)  [oracle posterior is data-weighted mixture;
   regret of a method against mixture-oracle is NOT this in general -- see note in report; here we use the 'regime known to the scorer' loss]. 
Second-order criterion: eta_hat(w)=w V_Q/(w V_Q+(1-w) V_P),  V_T=E_T Var_f(log Z).
"""
import json, sys, time, numpy as np
from scipy import special as sp
ETAS = np.linspace(0, 1, 21)
WS = [0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95]
def logbeta_pdf(g, a, b): return sp.gammaln(a+b)-sp.gammaln(a)-sp.gammaln(b)+(a-1)*np.log(g)+(b-1)*np.log1p(-g)
def run(a, b, s, rho, v, cmax, nq=800):
    x, wq = np.polynomial.legendre.leggauss(nq); g = 0.5*(x+1); wg = 0.5*wq
    pw = np.exp(logbeta_pdf(g, a, b))*wg
    cc = np.arange(cmax+1)[:, None]; p = rho/(rho+g)[None, :]
    logZ = sp.gammaln(cc+s)-sp.gammaln(s)-sp.gammaln(cc+1)+s*np.log(p)+cc*np.log1p(-p)   # [c,g]
    Z = np.exp(logZ)
    m = Z@pw                                                   # m(c) = E_prior Z_c
    rr = np.arange(v+1)
    lA = (sp.gammaln(v+1)-sp.gammaln(rr+1)-sp.gammaln(v-rr+1))[:, None]+rr[:, None]*np.log(g)[None, :]+(v-rr)[:, None]*np.log1p(-g)[None, :]
    A = pw[None, :]*np.exp(lA); Pr = A.sum(1); F = A/Pr[:, None]
    AQ = np.zeros(len(ETAS)); AP = np.zeros(len(ETAS)); VQ = VP = 0.0; mQ = mP = 0.0; skQ = skP = 0.0
    Zeta = [np.exp(e*logZ) for e in ETAS]
    for ri in rr:
        Fr = F[ri]
        S = [Ze@Fr for Ze in Zeta]                              # E_f Z^eta  [c]
        Ld = [(Ze*logZ)@Fr/Sx for Ze, Sx in zip(Zeta, S)]       # Lam'(eta)
        L = [np.log(Sx) for Sx in S]
        wQ = Pr[ri]*S[-1]; wP = Pr[ri]*m
        mQ += wQ.sum(); mP += wP.sum()
        for k, e in enumerate(ETAS):
            AQ[k] += np.sum(wQ*(L[k]-L[-1]-(e-1)*Ld[-1])); AP[k] += np.sum(wP*(L[k]-e*Ld[0]))
        var = (logZ**2)@Fr-(logZ@Fr)**2
        VQ += np.sum(wQ*var); VP += np.sum(wP*var)
    AQ /= mQ; AP /= mP; VQ /= mQ; VP /= mP
    res = dict(a=a, b=b, s=s, rho=rho, v=v, massQ=mQ, massP=mP, I=AQ[0], J=AP[-1], VQ=VQ, VP=VP)
    res['AQ'] = AQ.tolist(); res['AP'] = AP.tolist()
    # optimal eta(w) from grid by parabolic refinement of convex R_w
    etastar = {}; etahat = {}; regret_gap = {}
    for w in WS:
        R = w*AQ+(1-w)*AP; k = int(np.argmin(R))
        if 0 < k < len(ETAS)-1:
            y0, y1, y2 = R[k-1], R[k], R[k+1]; d = (y0-2*y1+y2); off = 0.5*(y0-y2)/d if d > 0 else 0.0
            e = ETAS[k]+off*(ETAS[1]-ETAS[0])
        else: e = ETAS[k]
        etastar[w] = float(e); etahat[w] = w*VQ/(w*VQ+(1-w)*VP)
        eh = etahat[w]; Rh = np.interp(eh, ETAS, R); regret_gap[w] = float(Rh-R.min())
    res['eta_star'] = etastar; res['eta_hat'] = etahat; res['regret_gap_at_eta_hat'] = regret_gap
    res['minimax_eta'] = float(ETAS[int(np.argmin(np.maximum(AQ, AP)))]); res['minimax_val'] = float(np.min(np.maximum(AQ, AP)))
    return res
if __name__ == '__main__':
    out = []; t0 = time.time()
    for (a, b) in ((2, 2), (1, 1), (5, 2)):
        for (s, rho, cmax) in ((1, 0.02, 1400), (2, 0.05, 900), (5, 0.1, 450), (20, 0.4, 300)):
            for v in (5, 10, 20, 40):
                r = run(a, b, s, rho, v, cmax); out.append(r)
                print("Beta(%g,%g) s=%g rho=%g v=%d  mass=%.6f/%.6f I=%.4f J=%.4f J/I=%.2f VQ=%.3f VP=%.3f  minimax_eta=%.2f  eta*(.5)=%.3f eta_hat(.5)=%.3f" % (a, b, s, rho, v, r['massQ'], r['massP'], r['I'], r['J'], r['J']/r['I'], r['VQ'], r['VP'], r['minimax_eta'], r['eta_star'][0.5], r['eta_hat'][0.5]), flush=True)
    json.dump(out, open('research/isba_discovery_q1/E1_regret_surface_results.json', 'w'), indent=0)
    print("done in %.0fs" % (time.time()-t0))
