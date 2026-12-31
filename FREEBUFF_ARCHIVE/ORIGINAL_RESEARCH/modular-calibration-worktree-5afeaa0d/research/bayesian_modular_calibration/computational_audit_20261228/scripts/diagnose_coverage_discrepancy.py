"""Small deterministic diagnostic for the reported coverage pair
(cut 0.9669, plug-in 0.6745, first-order plug-in limit 0.8342, nominal 0.95).

This does NOT run any simulation and uses no random numbers. It evaluates the
Gate 8 K=1 finite-population design exactly (complete data-space sum):

    N fixed, M ~ Bin(N, theta), a | (N, M, n) ~ Hypergeom(N, M, n).
    Target: realised unseen total U = N - M.
    Plug-in: theta_hat = (a + 1)/(n + 2); d ~ NegBin(b + 1, theta_hat), b = M - a;
             u = (n - a) + d; equal-tailed 95% interval on integers.
    Cut: theta ~ Beta(1 + a, 1 + n - a); d | theta ~ NegBin(b + 1, theta);
             u = (n - a) + d; equal-tailed 95% interval (Beta-negative-binomial).

It asks which sampling fraction f = n/N is implied by the reported plug-in
coverage under the first-order limit 2*Phi(1.96*sqrt(f)) - 1, and compares
exact coverages with the reported numbers. It is a diagnostic only: it does
not adjudicate an unknown external DGP and cannot reproduce a value whose
source code and DGP are unavailable.
"""
import json
import math
import os

import numpy as np
from scipy.special import betaln, gammaln
from scipy.stats import binom, hypergeom, norm, nbinom

OUT_DIR = os.path.join(os.path.dirname(__file__), "..", "results")
BASE = os.path.normpath(os.path.join(os.path.dirname(__file__), "..", ".."))
os.makedirs(OUT_DIR, exist_ok=True)


def first_order_plugin(f: float, level: float = 0.95) -> float:
    z = norm.ppf(1 - (1 - level) / 2)
    return float(2 * norm.cdf(z * math.sqrt(f)) - 1)


def implied_f(coverage: float, level: float = 0.95) -> float:
    z = norm.ppf(1 - (1 - level) / 2)
    if not (0.5 < coverage < 1.0):
        return float("nan")
    zz = norm.ppf((1 + coverage) / 2)
    return float((zz / z) ** 2)


def plugin_exact(N: int, n: int, theta: float, level: float = 0.95):
    """Exact frequentist coverage of the plug-in equal-tailed NB interval."""
    q_lo, q_hi = (1 - level) / 2, 1 - (1 - level) / 2
    cov = width = mass = 0.0
    Ms = np.arange(N + 1)
    pM = binom.pmf(Ms, N, theta)
    for M, p in zip(Ms, pM):
        if p < 1e-16:
            continue
        a_lo, a_hi = max(0, n - (N - M)), min(n, M)
        if a_lo > a_hi:
            continue
        a = np.arange(a_lo, a_hi + 1)
        pa = hypergeom.pmf(a, N, M, n)
        keep = pa > 0
        a, pa = a[keep], pa[keep]
        b = M - a
        th = (a + 1.0) / (n + 2.0)
        lo_d = nbinom.ppf(q_lo, b + 1, th)
        hi_d = nbinom.ppf(q_hi, b + 1, th)
        lo = (n - a) + lo_d
        hi = (n - a) + hi_d
        U = N - M
        w = p * pa
        cov += float(np.sum(w * ((lo <= U) & (U <= hi))))
        width += float(np.sum(w * (hi - lo)))
        mass += float(np.sum(w))
    return dict(coverage=cov / mass, mean_width=width / mass, kept_mass=mass)


def bnb_pmf(d, b, alpha, beta):
    return np.exp(
        gammaln(b + d + 1) - gammaln(b + 1) - gammaln(d + 1)
        + betaln(alpha + b + 1, beta + d) - betaln(alpha, beta)
    )


def cut_exact(N: int, n: int, theta: float, level: float = 0.95,
              weight_floor: float = 1e-13):
    """Exact frequentist coverage of the cut equal-tailed BNB interval."""
    q_lo, q_hi = (1 - level) / 2, 1 - (1 - level) / 2
    cov = width = mass = 0.0
    Ms = np.arange(N + 1)
    pM = binom.pmf(Ms, N, theta)
    for M, p in zip(Ms, pM):
        if p < 1e-14:
            continue
        a_lo, a_hi = max(0, n - (N - M)), min(n, M)
        if a_lo > a_hi:
            continue
        a = np.arange(a_lo, a_hi + 1)
        pa = p * hypergeom.pmf(a, N, M, n)
        keep = pa > weight_floor
        for ai, wi in zip(a[keep], pa[keep]):
            b = int(M - ai)
            alpha, beta = 1.0 + ai, 1.0 + n - ai
            # NB at the posterior mean gives a safe finite grid for the BNB tail.
            th_mean = alpha / (alpha + beta)
            dmax = int(nbinom.ppf(1 - 1e-12, b + 1, th_mean)) + 128
            d = np.arange(dmax + 1, dtype=float)
            pm = bnb_pmf(d, b, alpha, beta)
            c = np.cumsum(pm)
            while c[-1] < 1 - 1e-9 and dmax < 200000:
                dmax *= 2
                d = np.arange(dmax + 1, dtype=float)
                pm = bnb_pmf(d, b, alpha, beta)
                c = np.cumsum(pm)
            if c[-1] < 1 - 1e-8:
                return dict(coverage=float("nan"), mean_width=float("nan"),
                            kept_mass=float("nan"),
                            error=f"tail not converged for M={M}, a={ai}, dmax={dmax}")
            c = c / c[-1]
            lo_d = int(np.searchsorted(c, q_lo))
            hi_d = int(np.searchsorted(c, q_hi))
            U = N - M
            lo = int(n - ai + lo_d)
            hi = int(n - ai + hi_d)
            cov += float(wi) * (lo <= U <= hi)
            width += float(wi) * (hi - lo)
            mass += float(wi)
    return dict(coverage=cov / mass, mean_width=width / mass, kept_mass=mass)


def main():
    results = {"reported_pair": {"cut": 0.9669, "plugin": 0.6745,
                                 "first_order_limit": 0.8342, "nominal": 0.95},
               "implied_f_from_plugin_06745": implied_f(0.6745),
               "implied_f_from_limit_08342": implied_f(0.8342),
               "first_order_by_f": {str(f): first_order_plugin(f)
                                    for f in (0.2, 0.25, 0.3, 0.5)},
               "exact_plugin": [], "validation_against_stored_gate8": {},
               "exact_cut_selected": []}

    configs = [(300, 60, 0.5), (300, 75, 0.5), (300, 90, 0.5), (300, 150, 0.5),
               (300, 60, 0.1), (300, 75, 0.1), (300, 30, 0.5)]
    for N, n, th in configs:
        r = plugin_exact(N, n, th)
        r.update(N=N, n=n, theta=th, f=n / N,
                 first_order=first_order_plugin(n / N))
        results["exact_plugin"].append(r)

    # Validate this independent implementation against stored Gate 8 numbers.
    stored = [(300, 60, 0.5, 0.6381), (300, 150, 0.5, 0.8498),
              (300, 60, 0.1, 0.6317), (300, 30, 0.5, 0.4934)]
    reps = {(r["N"], r["n"], r["theta"]): r["coverage"]
            for r in results["exact_plugin"]}
    for N, n, th, ref in stored:
        got = reps.get((N, n, th))
        results["validation_against_stored_gate8"][f"N={N},n={n},theta={th}"] = {
            "recomputed": got, "stored_docs18": ref,
            "abs_diff": None if got is None else abs(got - ref)}

    # Cut coverage at f=0.25 and a stored validation point (300,60,0.5).
    for N, n, th in [(300, 60, 0.5), (300, 75, 0.5)]:
        r = cut_exact(N, n, th)
        r.update(N=N, n=n, theta=th, f=n / N)
        results["exact_cut_selected"].append(r)

    # Closest stored configurations to the reported 0.9669.
    stored_g8 = {
        "N=300,n=60,theta=0.1 (flat, marginal over complete data space)": 0.9531,
        "N=300,n=60,theta=0.1 (docs/18 conditional a>=3)": 0.967,
        "N=100,n=90,theta=0.5 (flat, exact)": 0.9668,
        "N=300,n=60,theta=0.5 (flat, exact)": 0.9533,
        "N=300,n=150,theta=0.5 (flat, exact)": 0.9536,
    }
    results["reported_cut_09669_context"] = {
        "closest_stored_values": stored_g8,
        "note": ("0.9669 is not present in any file in the repository or workspace. "
                 "0.9668 is the exact cut coverage at N=100,n=90,theta=0.5, but "
                 "the plug-in coverage there is 0.9565, not 0.6745. The value 0.967 "
                 "in docs/18 is conditional on a>=3 at N=300,n=60,theta=0.1; the "
                 "marginal cut coverage there is 0.9531 and plug-in is 0.6317.")}

    # Provenance check: the stored exploratory independent-validation model.
    # Model: c ~ Bin(N, pi), r ~ Bin(v, pi) independent, Beta(a,b) prior on pi,
    # scale-invariant prior on N, u = N - c, plug-in pi_hat = (a+r)/(a+b+v).
    # This is NOT the Gate 7/8 same-frame SRSWOR design.
    N0, pi0, v0, a0, b0 = 60, 0.6, 10, 2, 3
    W = V = 0.0
    for c in range(N0 + 1):
        pc = binom.pmf(c, N0, pi0)
        for r in range(v0 + 1):
            w = pc * binom.pmf(r, v0, pi0)
            ph = (a0 + r) / (a0 + b0 + v0)
            var_post = c * (1 - ph) / ph ** 2
            mean_post = c * (1 - ph) / ph
            W += w * var_post
            V += w * (mean_post - (N0 - c)) ** 2
    rho = W / V
    stored = json.load(open(os.path.join(BASE, "verification", "exact_calibration_results.json")))
    stored_row = stored["frequentist_coverage"][2]
    results["independent_validation_provenance"] = {
        "stored_file": "verification/exact_calibration_results.json",
        "stored_row": stored_row,
        "stored_plugin_rounds_to": round(stored_row["plugin"], 4),
        "model": "c~Bin(60,0.6), r~Bin(10,0.6) independent; Beta(2,3) prior; scale-invariant N; u=N-c",
        "first_order_ratio_W_over_V": rho,
        "first_order_coverage_at_own_parameters": 2 * norm.cdf(1.96 * math.sqrt(rho)) - 1,
        "gate7_f05_limit": 0.834223727104296,
        "interpretation": (
            "0.6744786 (reported as 0.6745) is the exact plug-in coverage at N=60, pi=0.6, v=10 "
            "in the OLD independent-validation model (docs/02, docs/05), not in the Gate 7/8 "
            "same-frame SRSWOR model. Its own first-order prediction is about 0.588, so finite-sample "
            "discreteness/skew remains, but it is far from the Gate 7 f=0.5 limit 0.8342. "
            "Comparing 0.6745 with 0.8342 compares two different models/designs; the pair is not "
            "a contradiction of the Gate 7/8 first-order formula.")}

    path = os.path.join(OUT_DIR, "diagnose_coverage_discrepancy.json")
    with open(path, "w") as fh:
        json.dump(results, fh, indent=2)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
