#!/usr/bin/env python3
"""Independent (clean-room) numerical verification of Props 1,2,4,5,7 and the
Theorem-7 / Lemma-4 claims of the FPC project.  Written from the statements in the
manuscript, NOT from the project's own source code.

Experiment identifier for the Monte Carlo parts: FPC-VER-001 (exploratory verification,
new study; NOT a recovery or reproduction of historical Experiment A).

Usage: python3 verify_independent.py OUTDIR
"""
import sys, json, itertools, math, hashlib, platform, time
from fractions import Fraction
import numpy as np

OUT = sys.argv[1] if len(sys.argv) > 1 else "out"
import os; os.makedirs(OUT, exist_ok=True)
LOG = []
def log(k, **kw): LOG.append({"check": k, **kw}); print(k, kw)

expit = lambda x: 1.0 / (1.0 + np.exp(-x))

# ---------------------------------------------------------------- V1: exact rational identities
def V1():
    rng = np.random.default_rng(20261207)
    # Prop 1 and 2 with Fractions, enumerating every sample / every permutation prefix pair
    M = 7; y = [Fraction(int(v)) for v in rng.integers(-5, 6, size=M)]
    ybar = sum(y) / M; S2 = sum((v - ybar) ** 2 for v in y) / (M - 1)
    for n in (2, 3, 5):
        means = [sum(c) / n for c in itertools.combinations(y, n)]
        E = sum(means) / len(means); V = sum((m - E) ** 2 for m in means) / len(means)
        log("Prop1_exact_mean_var", M=M, n=n, mean_ok=(E == ybar), var_ok=(V == (1 - Fraction(n, M)) * S2 / n))
    n1, n2 = 2, 5
    cov = Fraction(0); v2 = Fraction(0); cnt = 0; m1s = []; m2s = []
    for p in itertools.permutations(range(M)):
        m1s.append(sum(y[i] for i in p[:n1]) / n1); m2s.append(sum(y[i] for i in p[:n2]) / n2)
    K = len(m1s); a = sum(m1s) / K; b = sum(m2s) / K
    cov = sum((x - a) * (z - b) for x, z in zip(m1s, m2s)) / K
    v2 = sum((z - b) ** 2 for z in m2s) / K
    corr2 = cov ** 2 / ((sum((x - a) ** 2 for x in m1s) / K) * v2)
    f1, f2 = Fraction(n2, M), Fraction(n1, M)
    claimed = ((1 - f1) / (1 - f2)) * Fraction(n2, n1) ** -1  # (1-n2/M)n1 / ((1-n1/M) n2)
    log("Prop2_nested_prefix_exact", cov_equals_var_larger=(cov == v2), corr_squared_ok=(corr2 == claimed), perms=K)
    # Prop 4 two-phase: N=8, M=5, n=3
    N, Mf, nn = 8, 5, 3
    P = [Fraction(int(v)) for v in rng.integers(-4, 5, size=N)]
    Pbar = sum(P) / N; SP2 = sum((v - Pbar) ** 2 for v in P) / (N - 1)
    sample_means = []; counts = {}; condexp = Fraction(0); frame_means = []; tot = 0
    for fr in itertools.combinations(range(N), Mf):
        fv = [P[i] for i in fr]; fbar = sum(fv) / Mf; SF2 = sum((v - fbar) ** 2 for v in fv) / (Mf - 1)
        condexp += (1 - Fraction(nn, Mf)) * SF2 / nn; frame_means.append(fbar); tot += 1
        for sidx in itertools.combinations(fr, nn):
            counts[sidx] = counts.get(sidx, 0) + 1
            sample_means.append(sum(P[i] for i in sidx) / nn)
    uniform = len(set(counts.values())) == 1 and len(counts) == math.comb(N, nn)
    E = sum(sample_means) / len(sample_means)
    V = sum((m - E) ** 2 for m in sample_means) / len(sample_means)
    fm = sum(frame_means) / tot
    varF = sum((m - fm) ** 2 for m in frame_means) / tot
    lhs = condexp / tot + varF
    target = (1 - Fraction(nn, N)) * SP2 / nn
    log("Prop4_two_phase_exact", a_uniform_srswor=uniform, b_var_ok=(V == target), c_identity_ok=(lhs == target),
        VarF_ok=(varF == (1 - Fraction(Mf, N)) * SP2 / Mf), misapplied_factor_1_minus_n_over_M_vs_N=float((1 - Fraction(nn, Mf)) / (1 - Fraction(nn, N))))
V1()

# ---------------------------------------------------------------- logistic helpers
def newton_batch(Phi, R, iters=60, tol=1e-11, ridge=0.0):
    """Batched Newton for B logistic fits. Phi: (B,n,d), R: (B,n). returns beta (B,d), ok (B,)"""
    B, n, d = Phi.shape
    beta = np.zeros((B, d)); ok = np.zeros(B, bool)
    active = np.ones(B, bool)
    for it in range(iters):
        eta = np.einsum('bnd,bd->bn', Phi, beta)
        p = expit(eta)
        g = np.einsum('bnd,bn->bd', Phi, R - p) / n - ridge * beta
        W = p * (1 - p)
        H = np.einsum('bnd,bn,bne->bde', Phi, W, Phi) / n + ridge * np.eye(d)
        try:
            step = np.linalg.solve(H, g[..., None])[..., 0]
        except np.linalg.LinAlgError:
            step = np.full_like(g, np.nan)
        step[~np.isfinite(step)] = 0
        # step halving guard against divergence
        beta = beta + np.clip(step, -5, 5) * active[:, None]
        conv = np.max(np.abs(g), axis=1) < tol
        ok = conv
        active = ~conv
        if not active.any(): break
    ok &= np.all(np.isfinite(beta), axis=1) & (np.max(np.abs(beta), axis=1) < 50)
    return beta, ok

def fit_one(Phi, R, ridge=0.0):
    b, ok = newton_batch(Phi[None], R[None], ridge=ridge)
    return b[0], bool(ok[0])

# ---------------------------------------------------------------- V2: Prop 5(a) exact enumeration + Prop 7
def V2():
    rng = np.random.default_rng(20261208)
    M = 10
    z = np.linspace(0.01, 0.1, M); Phi = np.c_[np.ones(M), (z / 0.1) ** 2]
    while True:
        R = (rng.random(M) < expit(1.0 - 2.0 * (z / 0.1) ** 2)).astype(float)
        bF, ok = fit_one(Phi, R)
        if ok and 0 < R.sum() < M: break
    pF = expit(Phi @ bF); AM = (Phi * (pF * (1 - pF))[:, None]).T @ Phi / M
    gF = Phi.T @ (R - pF) / M
    U = (R - pF)[:, None] * Phi; Su2 = U.T @ U / (M - 1)
    Ainv = np.linalg.inv(AM)
    for n in (3, 5, 8):
        ells = []
        for s in itertools.combinations(range(M), n):
            s = list(s); g = U[s].mean(0)  # g_s(beta_F) = mean of (R-pi) phi over s
            ells.append(-Ainv @ g)
        ells = np.array(ells); mean = ells.mean(0); cov = (ells - mean).T @ (ells - mean) / len(ells)
        claim = (1 - n / M) * Ainv @ Su2 @ Ainv.T / n
        log("Prop5a_exact_enumeration", n=n, M=M, frameScoreNorm=float(np.linalg.norm(gF)), mean_abs=float(np.abs(mean).max()),
            max_rel_err_cov=float(np.abs(cov - claim).max() / np.abs(claim).max()), n_samples=len(ells))
    # Prop 7: nested prefixes, all permutations of a 7-unit sub-frame
    sub = list(range(7)); n1, n2 = 2, 5
    Us = U[sub] - U[sub].mean(0)  # recentre on the sub-frame so mean-zero property holds there
    L1 = []; L2 = []
    for p in itertools.permutations(range(7)):
        L1.append(Us[list(p[:n1])].mean(0)); L2.append(Us[list(p[:n2])].mean(0))
    L1 = np.array(L1); L2 = np.array(L2)
    C = L1.T @ L2 / len(L1); V2m = L2.T @ L2 / len(L2)
    log("Prop7_nested_prefix_score", cov_minus_var_max_abs=float(np.abs(C - V2m).max()), scale=float(np.abs(V2m).max()), perms=len(L1))
V2()

# ---------------------------------------------------------------- V3: Prop 5(b) deterministic remainder bound
def V3():
    rng = np.random.default_rng(20261209)
    M = 2000; t = np.linspace(-1, 1, M); c = 0.6
    Phi = (c * t)[:, None]  # d=1 so that lambda0, delta0 are not vanishingly small
    while True:
        R = (rng.random(M) < expit(0.2 + 1.1 * t)).astype(float)
        bF, ok = fit_one(Phi, R)
        if ok: break
    pF = expit(Phi @ bF); AM = (Phi * (pF * (1 - pF))[:, None]).T @ Phi / M
    lam0 = float(np.linalg.eigvalsh(AM).min()); L = float(np.linalg.norm(Phi, axis=1).max())
    r = 5 * lam0 / (2 * L ** 3); delta0 = min(lam0 / 4, r * lam0 / 8)
    c2 = (2 / lam0 ** 2) * max(1, L ** 3 / (5 * lam0))
    U = (R - pF)[:, None] * Phi; Ainv = np.linalg.inv(AM)
    n = 1800; reps = 6000; inE = 0; viol_a = 0; viol_b_c2 = 0; viol_b_invc2 = 0; worst = {}
    ratios_b = []
    for _ in range(reps):
        s = rng.choice(M, n, replace=False)
        g = U[s].mean(0); Hs = (Phi[s] * (pF[s] * (1 - pF[s]))[:, None]).T @ Phi[s] / n
        # event with delta = delta0
        gn = np.linalg.norm(g); dH = np.linalg.norm(Hs - AM, 2)
        if gn <= delta0 and dH <= delta0:
            inE += 1
            b, ok = fit_one(Phi[s], R[s])
            if not ok: viol_a += 1; continue
            err = np.linalg.norm(b - bF); lin = np.linalg.norm(b - bF - Ainv @ g)  # g here is mean of (R-p)phi, i.e. minus the loss gradient
            if err > 4 * gn / lam0 + 1e-15: viol_a += 1
            rem_claim = (delta0 + gn) * gn
            if lin > c2 * rem_claim + 1e-15: viol_b_c2 += 1
            if lin > rem_claim / c2 + 1e-15: viol_b_invc2 += 1
            ratios_b.append(lin / max(rem_claim, 1e-300))
    bound_prob = 2 * 1 * math.exp(-n * delta0 ** 2 / (2 * 1 * L ** 2)) + 2 * 1 * math.exp(-8 * n * delta0 ** 2 / (1 * L ** 4))
    log("Prop5b_deterministic_bound", M=M, n=n, reps=reps, lam0=lam0, L=L, r=r, delta0=delta0, c2=c2, n_in_event=inE,
        violations_beta_error_bound=viol_a, violations_remainder_c2_reading=viol_b_c2, violations_remainder_inverse_c2_reading=viol_b_invc2,
        max_ratio_lin_to_rem=float(max(ratios_b)) if ratios_b else None, hoeffding_complement_bound_value=bound_prob)
V3()

# ---------------------------------------------------------------- V4: Theorem 7 decomposition (exploratory MC)  FPC-VER-001
def sample_z(rng, size, zmax=0.1):
    return zmax * rng.random(size) ** (1 / 3)   # density proportional to z^2 on [0,zmax]

def V4(n, reps, seed):
    rng = np.random.default_rng(np.random.SeedSequence([20261207, 7, n, seed]))
    beta_star = np.array([2.5, -4.0]); zmax = 0.1
    phi = lambda z: np.c_[np.ones_like(z), (z / zmax) ** 2]
    Ncat = 4000
    zc = sample_z(np.random.default_rng(12345), Ncat)        # fixed parent redshifts (catalogue frame)
    Pc = phi(zc); h = zc / zmax + 0.3 * np.sin(12 * zc / zmax)   # arbitrary bounded host functional
    pi_c = expit(Pc @ beta_star)
    B = reps
    # validation fits, independent of catalogue draws
    zv = sample_z(rng, (B, n)); Pv = np.stack([np.ones_like(zv), (zv / zmax) ** 2], -1)
    Rv = (rng.random((B, n)) < expit(Pv @ beta_star)).astype(float)
    bh, ok = newton_batch(Pv, Rv)
    # catalogue draws: R random, independent of validation data
    Rc = (rng.random((B, Ncat)) < pi_c).astype(float)
    def Hfun(beta, Rm):
        w = 1.0 / expit(Pc @ beta.T).T if beta.ndim == 2 else 1.0 / expit(Pc @ beta)
        return (Rm * w * h).sum(-1) / (Rm * w).sum(-1)
    w0 = 1.0 / pi_c
    H0 = (Rc * w0 * h).sum(1) / (Rc * w0).sum(1)
    # gradient g = dH/dbeta at beta*  (Hajek with w=1/pi_beta)
    dw = -((1 - pi_c) / pi_c)[:, None] * Pc                    # (N,d) = d w_i / d beta
    sw = (Rc * w0).sum(1)
    g = np.einsum('bi,id,bi->bd', Rc, dw, (h[None, :] - H0[:, None])) / sw[:, None]
    wh = 1.0 / expit(np.einsum('nd,bd->bn', Pc, bh))
    Hh = (Rc * wh * h).sum(1) / (Rc * wh).sum(1)
    good = ok & np.isfinite(Hh)
    Bg = int(good.sum())
    bhg = bh[good]; H0g = H0[good]; gg = g[good]; Hhg = Hh[good]
    Sigma = np.cov(bhg.T, ddof=1); m_n = bhg.mean(0) - beta_star
    V_tot = Hhg.var(ddof=1); V_cat = H0g.var(ddof=1)
    term2 = float(np.mean(np.einsum('bd,de,be->b', gg, Sigma, gg)))
    cross = float(2 * np.array([np.cov(H0g, gg[:, j], ddof=1)[0, 1] for j in range(2)]) @ m_n)
    pred = V_cat + term2 + cross
    # MC standard error of a variance (normal approx; informative only)
    se_tot = V_tot * math.sqrt(2.0 / (Bg - 1))
    # also the delta-method-only reference: E[g]' Sigma E[g]
    row = dict(experiment_id="FPC-VER-001", n=n, reps=B, fits_ok=Bg, fit_failures=int(B - Bg), seed=seed, Ncat=Ncat,
               V_total=V_tot, V_cat_oracle=V_cat, term_E_gSg=term2, cross=cross, prediction=pred,
               remainder=V_tot - pred, rem_over_total=(V_tot - pred) / V_tot, se_V_total=se_tot,
               rem_in_se_units=(V_tot - pred) / se_tot, usual_estimator_underestimates_by=1 - V_cat / V_tot,
               bias_Hhat_minus_H0=float(np.mean(Hhg - H0g)))
    np.savez_compressed(os.path.join(OUT, f"raw_theorem7_n{n}.npz"), beta_hat=bhg, H0=H0g, Hhat=Hhg, g=gg, ok=ok)
    log("Theorem7_decomposition", **{k: (float(v) if isinstance(v, (np.floating,)) else v) for k, v in row.items()})
    return row

def V5_lemma4(n, B, seed, tau=5.0):
    """Penalised MAP (Gaussian prior sd tau, penalty beta'beta/(2 tau^2 n) in the mean objective), iid sampling."""
    rng = np.random.default_rng(np.random.SeedSequence([20261207, 9, n, seed]))
    beta_star = np.array([2.5, -4.0]); zmax = 0.1
    z = sample_z(rng, (B, n)); P = np.stack([np.ones_like(z), (z / zmax) ** 2], -1)
    R = (rng.random((B, n)) < expit(P @ beta_star)).astype(float)
    bh, ok = newton_batch(P, R, ridge=1.0 / (tau ** 2 * n))
    bh = bh[ok]
    # population A and B at beta* by large deterministic quadrature in z
    zq = zmax * (np.arange(400000) + 0.5) / 400000; wq = 3 * zq ** 2 / zmax ** 3 * (zmax / 400000)
    Pq = np.c_[np.ones_like(zq), (zq / zmax) ** 2]; pq = expit(Pq @ beta_star)
    A = (Pq * (wq * pq * (1 - pq))[:, None]).T @ Pq
    Bm = A.copy()   # correct model => B = A
    Sig_inf = np.linalg.inv(A) @ Bm @ np.linalg.inv(A)
    V = np.cov(bh.T, ddof=1); mean_dev = bh.mean(0) - beta_star
    r = dict(experiment_id="FPC-VER-001", n=n, reps=B, fits_ok=int(ok.sum()), n_times_var_00=float(n * V[0, 0]), asym_00=float(Sig_inf[0, 0]),
             n_times_var_11=float(n * V[1, 1]), asym_11=float(Sig_inf[1, 1]),
             n32_abs_diff_00=float(n ** 1.5 * abs(V[0, 0] - Sig_inf[0, 0] / n)), n32_abs_diff_11=float(n ** 1.5 * abs(V[1, 1] - Sig_inf[1, 1] / n)),
             mc_noise_n32_00=float(n ** 1.5 * V[0, 0] * math.sqrt(2 / (ok.sum() - 1))), mc_noise_n32_11=float(n ** 1.5 * V[1, 1] * math.sqrt(2 / (ok.sum() - 1))),
             n_abs_bias_0=float(n * abs(mean_dev[0])), n_abs_bias_1=float(n * abs(mean_dev[1])))
    log("Lemma4_scaling", **r); return r

if __name__ == "__main__":
    t0 = time.time()
    rows = [V4(n, 20000, 1) for n in (100, 400, 1600)]
    rows += [V4(400, 20000, 2)]          # second seed-set for replication
    l4 = [V5_lemma4(n, 40000, 1) for n in (100, 200, 400, 800, 1600)]
    env = dict(python=platform.python_version(), numpy=np.__version__, platform=platform.platform(), wall_seconds=time.time() - t0,
               script_sha256=hashlib.sha256(open(__file__, 'rb').read()).hexdigest())
    json.dump(dict(environment=env, log=LOG), open(os.path.join(OUT, "verification_log.json"), "w"), indent=1, default=str)
    print("done", env)
