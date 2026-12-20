"""Replication A' unit tests (fresh re-implementation of the listed 10 checks). Run BEFORE the frozen run:
PYTHONPATH=<repo>/src python3 repA_unit_tests.py"""
import itertools, numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy import stats
import repA_core as C
rng = np.random.default_rng(7); res = []
def check(name, ok, info=""): res.append(ok); print(("PASS " if ok else "FAIL ") + name + " " + info)
mx = 0
for t in range(20):
    n = 200; X = np.c_[np.ones(n), rng.normal(size=(n, 2))]; b0 = rng.normal(size=3) * 0.7; y = (rng.random(n) < expit(X @ b0)).astype(float)
    th, ok = C.mle(X, y); f = lambda b: -(y @ (X @ b) - np.logaddexp(0, X @ b).sum()); r = minimize(f, np.zeros(3), method="BFGS", options={"gtol": 1e-10})
    mx = max(mx, np.abs(th - r.x).max())
check("Newton MLE agrees with scipy BFGS (20 random problems)", mx < 1e-5, f"max|diff|={mx:.2e}")
n = 300; X = np.c_[np.ones(n), rng.normal(size=(n, 2))]; y = (rng.random(n) < expit(X @ np.array([.3, -.5, .8]))).astype(float); th, _ = C.mle(X, y)
ll = lambda b: y @ (X @ b) - np.logaddexp(0, X @ b).sum(); eps = 1e-5; Hn = np.zeros((3, 3))
for i in range(3):
    for j in range(3):
        ei, ej = np.eye(3)[i] * eps, np.eye(3)[j] * eps; Hn[i, j] = (ll(th + ei + ej) - ll(th + ei - ej) - ll(th - ei + ej) + ll(th - ei - ej)) / (4 * eps * eps)
G = np.eye(3); v = C.estimators(X, y, th, 10 ** 9, G)["model"]
check("model variance equals inverse numerical Hessian", np.abs(v - np.diag(np.linalg.inv(-Hn))).max() < 1e-6, f"max|diff|={np.abs(v-np.diag(np.linalg.inv(-Hn))).max():.2e}")
dels = []
for i in range(n):
    m = np.ones(n, bool); m[i] = False; t2, _ = C.mle(X[m], y[m]); dels.append(t2 - th)
dels = np.array(dels); vt = (n - 1) / n * ((dels - dels.mean(0)) ** 2).sum(0); vj = C.estimators(X, y, th, 10 ** 9, G)["JK1"]
check("one-step jackknife approximates true delete-1 refit (relative error)", np.abs(vj / vt - 1).max() < 0.02, f"max rel err={np.abs(vj/vt-1).max():.4f}")
e = C.estimators(X, y, th, 10 ** 9, G)
check("HC0 <= HC2 <= HC3 componentwise; HC1 = n/(n-p) HC0", all(e["HC0"] <= e["HC2"] + 1e-15) and all(e["HC2"] <= e["HC3"] + 1e-15) and np.allclose(e["HC1"], n / (n - 3) * e["HC0"]), "")
pop = np.array([1., 2., 4., 8., 9., 15.]); M = len(pop); k = 3
means = np.array([pop[list(c)].mean() for c in itertools.combinations(range(M), k)]); S2 = pop.var(ddof=1)
check("exact SRSWOR variance of mean = (1-n/M) S^2/n (enumeration, M=6,n=3)", abs(means.var() - (1 - k / M) * S2 / k) < 1e-12, f"{means.var():.10f} vs {(1-k/M)*S2/k:.10f}")
R = 200000; xb = rng.normal(size=(R, 25)).mean(1); se = 1 / np.sqrt(25); cov = (np.abs(xb) <= C.Z95 * se).mean()
check("Wald z-interval coverage for normal mean with known sd = 0.95", abs(cov - 0.95) < 4 * np.sqrt(.95 * .05 / R), f"{cov:.4f}")
check("Z68 constant gives the 68.0% nominal central interval", abs(2 * stats.norm.cdf(C.Z68) - 1 - 0.68) < 1e-9, f"{2*stats.norm.cdf(C.Z68)-1:.10f}")
z, yv = C.frame(np.random.default_rng(1), 400000, 1.0)
check("frame redshift mean matches density integral", abs(z.mean() - np.trapezoid(C.grid * C.dens, C.grid)) < 3e-3, f"{z.mean():.4f}")
check("empirical prevalence matches integral of pi", abs(yv.mean() - np.trapezoid(C.pitrue(C.grid, 1.0) * C.dens, C.grid)) < 4e-3, f"{yv.mean():.4f}")
check("pseudo-true degree-2 equals (alpha, beta, gamma) at gamma=+1", np.abs(C.pseudo_true(1.0, 2) - np.array([C.CAL[1.0]['alpha'], C.CAL[1.0]['beta'], 1.0])).max() < 1e-6, "")
print("\nALL PASS" if all(res) else "\nSOME FAILED"); raise SystemExit(0 if all(res) else 1)
