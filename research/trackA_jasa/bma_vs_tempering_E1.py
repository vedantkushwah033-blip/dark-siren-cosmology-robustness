"""Deterministic comparison (no random numbers): Bayesian model averaging of cut and joint posteriors (two-regime prior w0)
versus best fixed tempering eta, in the E1 matched-marginal configurations.
Truth Q: coupled (joint model).  Truth P*: neutral (c indep of pi,r; same marginals).  Regrets = expected KL to the true-model posterior.
BMA posterior: rho = om*q + (1-om)*f with om(r,c) = w0*Q(r,c) / (w0*Q(r,c)+(1-w0)*P*(r,c)), Q(r,c)=P(r)E_f Z_c, P*(r,c)=P(r) m(c).
"""
import json, numpy as np
from scipy import special as sp
def run(a, b, s, rho, v, cmax, w0=0.5, nq=800):
    x, wq = np.polynomial.legendre.leggauss(nq); g = 0.5*(x+1); wg = 0.5*wq
    pw = np.exp(sp.gammaln(a+b)-sp.gammaln(a)-sp.gammaln(b)+(a-1)*np.log(g)+(b-1)*np.log1p(-g))*wg
    cc = np.arange(cmax+1)[:, None]; p = rho/(rho+g)[None, :]
    Z = np.exp(sp.gammaln(cc+s)-sp.gammaln(s)-sp.gammaln(cc+1)+s*np.log(p)+cc*np.log1p(-p)); m = Z@pw
    rr = np.arange(v+1)
    lA = (sp.gammaln(v+1)-sp.gammaln(rr+1)-sp.gammaln(v-rr+1))[:, None]+rr[:, None]*np.log(g)[None, :]+(v-rr)[:, None]*np.log1p(-g)[None, :]
    A = pw[None, :]*np.exp(lA); Pr = A.sum(1); F = A/Pr[:, None]
    RQ = RP = mQ = mP = 0.0
    with np.errstate(divide='ignore', invalid='ignore'):
        for ri in rr:
            f = F[ri]; EZ = Z@f; q = Z*f[None, :]/EZ[:, None]
            Qrc = Pr[ri]*EZ; Prc = Pr[ri]*m
            om = w0*Qrc/(w0*Qrc+(1-w0)*Prc)
            rh = om[:, None]*q+(1-om)[:, None]*f[None, :]
            kq = np.nansum(q*(np.log(q)-np.log(rh)), 1); kf = np.nansum(f[None, :]*(np.log(f)[None, :]-np.log(rh)), 1)
            RQ += np.sum(Qrc*kq); RP += np.sum(Prc*kf); mQ += Qrc.sum(); mP += Prc.sum()
    return RQ/mQ, RP/mP
E1 = json.load(open('research/isba_discovery_q1/E1_regret_surface_results.json'))
wins = 0; rows = []
for x in E1:
    cm = {1: 1400, 2: 900, 5: 450, 20: 300}[x['s']]
    RQ, RP = run(x['a'], x['b'], x['s'], x['rho'], x['v'], cm)
    best_temper = x['minimax_val']; bma = max(RQ, RP)
    rows.append((x['a'], x['b'], x['s'], x['rho'], x['v'], RQ, RP, bma, best_temper))
    wins += bma < best_temper
    print("Beta(%g,%g) s=%g v=%d  BMA regret Q=%.4f P*=%.4f max=%.4f | best-eta minimax=%.4f  ratio=%.2f" % (x['a'], x['b'], x['s'], x['v'], RQ, RP, bma, best_temper, bma/best_temper))
print("BMA max-regret < best-tempering minimax in", wins, "of", len(E1))
json.dump(rows, open('research/trackA_jasa/bma_vs_tempering_results.json', 'w'))
