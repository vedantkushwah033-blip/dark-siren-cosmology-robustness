"""Replication A' runner (fresh re-implementation). Run: PYTHONPATH=<repo>/src python3 repA_run.py MASTER R F S OUTDIR [cell-substring]
regen : R replicates, each a FRESH frame of M=round(n/f) iid units and an SRSWOR sample of n (target theta*)
fixed : F frames x S SRSWOR samples per frame (targets theta_F and theta*)
nested: M=1000, prefixes n=100 and 300 of one permutation, R replicates, per model case.
One compressed .npz per task, written atomically; resumable; failures are counted, never dropped silently."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool
import repA_core as C
MASTER, R, F, S, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
FILT = sys.argv[6] if len(sys.argv) > 6 else ""
NS, FRACS = (100, 300, 1000), (0.1, 0.3, 0.5, 0.7)
CASES = [(0.0, 1, "correct_g0_deg1"), (1.0, 2, "correct_g1_deg2"), (1.0, 1, "MISSPEC_g1_deg1")]
os.makedirs(OUT, exist_ok=True)

def tasks():
    cid = 0; out = []
    for ci, (g, deg, name) in enumerate(CASES):
        for n in NS:
            for f in FRACS:
                cid += 1; M = int(round(n / f)); tag = f"{name}_n{n}_f{f}_M{M}"
                out.append(("regen", cid, g, deg, n, M, tag)); out.append(("fixed", cid, g, deg, n, M, tag))
        out.append(("nested", 9000 + ci, g, deg, 100, 1000, f"{name}_nested"))
    return [t for t in out if FILT in t[6]]

def run(t):
    kind, cid, g, deg, n, M, tag = t; fn = f"{OUT}/{kind}_{tag}.npz"
    if os.path.exists(fn): return (fn, "skipped")
    t0 = time.time(); G = C.design(C.ZK, deg, g); ne = len(C.EST)
    if kind == "regen":
        est = np.full((R, 4), np.nan); var = np.full((R, ne, 4), np.nan); fail = 0
        for r in range(R):
            rng = np.random.default_rng(np.random.SeedSequence([MASTER, cid, 1, r]))
            z, y = C.frame(rng, M, g); sel = rng.permutation(M)[:n]; X = C.design(z[sel], deg, g); th, ok = C.mle(X, y[sel])
            if not ok: fail += 1; continue
            v = C.estimators(X, y[sel], th, M, G); est[r] = G @ th
            for k, e in enumerate(C.EST): var[r, k] = v[e]
        np.savez_compressed(fn + ".tmp.npz", est=est, var=var, fail=fail, R=R, M=M, n=n, ests=np.array(C.EST))
    elif kind == "fixed":
        est = np.full((F, S, 4), np.nan); var = np.full((F, S, ne, 4), np.nan); tF = np.full((F, 4), np.nan); fail = 0; failF = 0
        for fr in range(F):
            rng = np.random.default_rng(np.random.SeedSequence([MASTER, cid, 2, fr]))
            z, y = C.frame(rng, M, g); thF, okF = C.mle(C.design(z, deg, g), y)
            if not okF: failF += 1; continue
            tF[fr] = G @ thF
            for s in range(S):
                sel = rng.permutation(M)[:n]; X = C.design(z[sel], deg, g); th, ok = C.mle(X, y[sel])
                if not ok: fail += 1; continue
                v = C.estimators(X, y[sel], th, M, G); est[fr, s] = G @ th
                for k, e in enumerate(C.EST): var[fr, s, k] = v[e]
        np.savez_compressed(fn + ".tmp.npz", est=est, var=var, tF=tF, fail=fail, failF=failF, F=F, S=S, M=M, n=n, ests=np.array(C.EST))
    else:
        e1 = np.full((R, 4), np.nan); e3 = np.full((R, 4), np.nan); fail = 0
        for r in range(R):
            rng = np.random.default_rng(np.random.SeedSequence([MASTER, cid, 3, r])); z, y = C.frame(rng, M, g); sel = rng.permutation(M); es = []; oks = []
            for nn in (100, 300):
                th, ok = C.mle(C.design(z[sel[:nn]], deg, g), y[sel[:nn]]); es.append(G @ th); oks.append(ok)
            if all(oks): e1[r], e3[r] = es
            else: fail += 1
        np.savez_compressed(fn + ".tmp.npz", e1=e1, e3=e3, fail=fail, R=R, M=M)
    os.replace(fn + ".tmp.npz", fn); return (fn, f"done {time.time()-t0:.0f}s")

if __name__ == "__main__":
    T = tasks(); print(f"MASTER={MASTER} R={R} F={F} S={S} tasks={len(T)} OUT={OUT}", flush=True); t0 = time.time()
    with Pool(2) as p:
        for fn, st in p.imap_unordered(run, T): print(f"  {os.path.basename(fn)}: {st}", flush=True)
    print(f"TOTAL wall {time.time()-t0:.0f}s")
