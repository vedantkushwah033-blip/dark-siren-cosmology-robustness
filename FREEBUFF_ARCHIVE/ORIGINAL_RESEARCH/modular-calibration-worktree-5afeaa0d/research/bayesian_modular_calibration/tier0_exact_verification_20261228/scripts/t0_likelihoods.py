"""T0-04: independent exact verification of three likelihoods.

No random numbers, no Monte Carlo. All small-population checks use exact
rational arithmetic (fractions.Fraction) or exact finite enumeration.

Mechanisms:
  A. Independent validation (D-A; docs/02, fp_modular): c ~ Bin(N, pi) and
     r ~ Bin(v, pi) independent. Used by the Track A count model.
  B. Disjoint SRSWOR validation split (D-C; validation_design.py): validation
     S (size n) is removed from the analysis frame; validation labels and the
     remaining analysis catalogue are separate counts.
  C. Same-frame SRSWOR with conditional hypergeometric overlap (D-B; Gate 7/8,
     docs/15 V-a, docs/17-21): S is an SRSWOR of the same frame, C is the
     retained set, a = |S intersect C|, b = |C \\ S|, M = a + b.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
import json
import os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(OUT, exist_ok=True)


def binom_pmf(k, n, p):
    return F(comb(n, k)) * p ** k * (1 - p) ** (n - k)


def subset_prob(n, N):
    return F(1, comb(N, n))


def check_independent_validation(N=6, v=3, pi=F(2, 5)):
    """Mechanism A: exact enumeration of (c, r) and independence checks."""
    pc = {c: binom_pmf(c, N, pi) for c in range(N + 1)}
    pr = {r: binom_pmf(r, v, pi) for r in range(v + 1)}
    joint = {(c, r): pc[c] * pr[r] for c in pc for r in pr}
    total = sum(joint.values())
    marg_c = {c: sum(joint[(c, r)] for r in pr) for c in pc}
    marg_r = {r: sum(joint[(c, r)] for c in pc) for r in pr}
    Ec = sum(c * p for c, p in pc.items())
    Er = sum(r * p for r, p in pr.items())
    Ec2 = sum(c * c * p for c, p in pc.items())
    Er2 = sum(r * r * p for r, p in pr.items())
    Ecr = sum(c * r * p for (c, r), p in joint.items())
    cov = Ecr - Ec * Er
    checks = {
        "total_probability_equals_1": total == 1,
        "marginal_c_equals_binomial": all(marg_c[c] == pc[c] for c in pc),
        "marginal_r_equals_binomial": all(marg_r[r] == pr[r] for r in pr),
        "joint_equals_product_of_marginals": all(
            joint[(c, r)] == pc[c] * pr[r] for (c, r) in joint),
        "cov_independence_zero": cov == 0,
        "sum_c_equals_N_pi": Ec == N * pi,
        "sum_r_equals_v_pi": Er == v * pi,
    }
    # Conditional law of c given r is Bin(N, pi) (same as marginal).
    cond_indep = all(joint[(c, r)] == pc[c] * pr[r] for c in pc for r in pr)
    checks["conditional_c_given_r_equals_binomial"] = cond_indep
    return {
        "mechanism": "A_INDEPENDENT_VALIDATION_D-A",
        "N": N, "v": v, "pi": str(pi),
        "probability_space": "c ~ Bin(N,pi); r ~ Bin(v,pi), independent",
        "checks": {k: bool(vv) for k, vv in checks.items()},
        "all_pass": all(checks.values()),
        "note": "Cov(c,r)=0 and P(c,r)=P(c)P(r) are exact for all N,v,pi; exact enumeration shown for one case.",
    }


def enumerate_same_frame(N, n, theta):
    """Enumerate all SRSWOR S (size n) and all retention vectors R.

    Returns dict (a, b, M, n_k?) -> exact probability for K=1, plus totals.
    a = |S intersect C|, b = |C \\ S|, M = a + b.
    """
    subsets = list(combinations(range(N), n))
    wS = subset_prob(n, N)
    agg = {}
    for S in subsets:
        Sset = set(S)
        for R in product((0, 1), repeat=N):
            M = sum(R)
            prob = wS * theta ** M * (1 - theta) ** (N - M)
            a = sum(R[i] for i in S)
            b = M - a
            key = (a, b)
            agg[key] = agg.get(key, F(0)) + prob
    return agg


def check_disjoint_srswor(N=5, n=2, theta=F(2, 5)):
    """Mechanism B: validation S removed from analysis frame.

    Data: a = retained count inside validation S; b = retained count in the
    analysis frame U \\ S (validation objects are excluded from the catalogue).
    Enumerates all SRSWOR S and all retention vectors R. Checks the exact law
    P(a,b) = Bin(a; n, theta) * Bin(b; N-n, theta), total 1, independence.
    """
    agg = enumerate_same_frame(N, n, theta)
    # The brute-force enumerator above computes a and b; for the disjoint
    # mechanism the counts are the same objects with validation excluded.
    total = sum(agg.values())
    model = {}
    for a in range(n + 1):
        for b in range(N - n + 1):
            model[(a, b)] = binom_pmf(a, n, theta) * binom_pmf(b, N - n, theta)
    keys = set(agg) | set(model)
    max_diff = max(abs(agg.get(k, F(0)) - model.get(k, F(0))) for k in keys)
    marg_a = {a: sum(model[(a, b)] for b in range(N - n + 1)) for a in range(n + 1)}
    marg_b = {b: sum(model[(a, b)] for a in range(n + 1)) for b in range(N - n + 1)}
    checks = {
        "total_probability_equals_1": total == 1,
        "brute_force_equals_product_binomials": max_diff == 0,
        "marginal_a_is_Bin_n_theta": all(marg_a[a] == binom_pmf(a, n, theta) for a in marg_a),
        "marginal_b_is_Bin_Nminusn_theta": all(marg_b[b] == binom_pmf(b, N - n, theta) for b in marg_b),
        "a_and_b_independent": all(model[(a, b)] == marg_a[a] * marg_b[b] for (a, b) in model),
    }
    return {
        "mechanism": "B_DISJOINT_SRSWOR_VALIDATION_D-C",
        "N": N, "n": n, "theta": str(theta),
        "probability_space": "SRSWOR S size n removed from analysis frame; a~Bin(n,theta) and b~Bin(N-n,theta) independent given theta",
        "keys_enumerated": len(agg),
        "checks": {k: bool(vv) for k, vv in checks.items()},
        "all_pass": all(checks.values()),
        "max_abs_difference_fraction": str(max_diff),
        "note": ("No overlap between validation objects and analysis catalogue is possible by construction. "
                 "Conditional on total retained M=a+b, a has the hypergeometric law, but the design is disjoint: "
                 "the validation labels are not reused in the analysis catalogue."),
    }


def check_conditional_hypergeometric(N=5, n=2, theta=F(2, 5)):
    """Mechanism C: same-frame SRSWOR overlap likelihood (D-B)."""
    agg = enumerate_same_frame(N, n, theta)
    total = sum(agg.values())
    # Direct formula P(a,b|N,n,theta)=C(n,a)C(N-n,b)theta^(a+b)(1-theta)^(N-a-b)
    formula = {}
    for a in range(n + 1):
        for b in range(N - n + 1):
            formula[(a, b)] = F(comb(n, a) * comb(N - n, b)) * theta ** (a + b) * (1 - theta) ** (N - a - b)
    keys = set(agg) | set(formula)
    max_diff_formula = max(abs(agg.get(k, F(0)) - formula.get(k, F(0))) for k in keys)
    # Factorisation P(M)*Hyp(a|N,M,n) = Bin(M;N,theta)*C(M,a)C(N-M,n-a)/C(N,n)
    fact = {}
    for M in range(N + 1):
        pM = binom_pmf(M, N, theta)
        a_lo, a_hi = max(0, n - (N - M)), min(n, M)
        for a in range(a_lo, a_hi + 1):
            b = M - a
            hyp = F(comb(M, a) * comb(N - M, n - a), comb(N, n))
            fact[(a, b)] = pM * hyp
    max_diff_fact = max(abs(agg.get(k, F(0)) - fact.get(k, F(0))) for k in keys)
    # Conditional hypergeometric check for a fixed M by summing over all
    # (S,R) outcomes with total M: P(a | M) = P(a,M)/P(M).
    cond_ok = True
    for M in range(N + 1):
        pM = sum(agg[(a, M - a)] for a in range(max(0, n - (N - M)), min(n, M) + 1))
        for a in range(max(0, n - (N - M)), min(n, M) + 1):
            hyp = F(comb(M, a) * comb(N - M, n - a), comb(N, n))
            cond_ok &= (agg[(a, M - a)] == pM * hyp)
    # Cov(a, M) = Var(a) = n theta (1-theta)
    # Compute from (a,b) aggregate: M=a+b.
    Ea = sum(a * p for (a, b), p in agg.items())
    EM = sum((a + b) * p for (a, b), p in agg.items())
    Ea2 = sum(a * a * p for (a, b), p in agg.items())
    EaM = sum(a * (a + b) * p for (a, b), p in agg.items())
    var_a = Ea2 - Ea * Ea
    cov_aM = EaM - Ea * EM
    checks = {
        "total_probability_equals_1": total == 1,
        "brute_force_equals_product_formula": max_diff_formula == 0,
        "brute_force_equals_binomial_times_hypergeometric": max_diff_fact == 0,
        "conditional_a_given_M_is_hypergeometric": bool(cond_ok),
        "cov_a_M_equals_var_a": cov_aM == var_a,
        "var_a_equals_n_theta_one_minus_theta": var_a == n * theta * (1 - theta),
        "cov_a_M_equals_n_theta_one_minus_theta": cov_aM == n * theta * (1 - theta),
    }
    return {
        "mechanism": "C_SAME_FRAME_SRSWOR_CONDITIONAL_HYPERGEOMETRIC_D-B",
        "N": N, "n": n, "theta": str(theta),
        "probability_space": "SRSWOR S size n independent of R; R_i~Bern(theta); C={i:R_i=1}; a=|S∩C|, b=|C\\S|, M=a+b",
        "keys_enumerated": len(agg),
        "checks": {k: bool(vv) for k, vv in checks.items()},
        "all_pass": all(checks.values()),
        "max_abs_difference_fraction": str(max_diff_formula),
        "max_abs_difference_factorised_fraction": str(max_diff_fact),
        "cov_a_M": str(cov_aM), "var_a": str(var_a),
    }


def check_K_strata_likelihood(Ns=(2, 2, 1), n=3, theta=(F(2, 5), F(3, 5), F(1, 2))):
    """Independent exact check of the K-strata likelihood D*G1*G2
    (docs/17 L, docs/20 s2) by full SRSWOR + retention enumeration."""
    Ntot = sum(Ns)
    offsets = [0]
    for x in Ns[:-1]:
        offsets.append(offsets[-1] + x)
    strata_of = []
    for k, Nk in enumerate(Ns):
        strata_of += [k] * Nk
    subsets = list(combinations(range(Ntot), n))
    wS = subset_prob(n, Ntot)
    agg = {}
    for S in subsets:
        Sset = set(S)
        for R in product((0, 1), repeat=Ntot):
            prob = wS
            for i, r in enumerate(R):
                k = strata_of[i]
                prob *= theta[k] if r else (1 - theta[k])
            nk = tuple(sum(1 for i in S if strata_of[i] == k) for k in range(len(Ns)))
            ak = tuple(sum(1 for i in S if strata_of[i] == k and R[i] == 1) for k in range(len(Ns)))
            bk = tuple(sum(1 for i in range(Ntot) if i not in Sset and strata_of[i] == k and R[i] == 1) for k in range(len(Ns)))
            key = (nk, ak, bk)
            agg[key] = agg.get(key, F(0)) + prob
    total = sum(agg.values())
    # D*G1*G2 formula
    ok = True
    ndata = 0
    for (nk, ak, bk), p in agg.items():
        D = F(1)
        G = F(1)
        for k in range(len(Ns)):
            Nk, nkk, akk, bkk = Ns[k], nk[k], ak[k], bk[k]
            D *= F(comb(Nk, nkk))
            G *= F(comb(nkk, akk)) * theta[k] ** akk * (1 - theta[k]) ** (nkk - akk)
            G *= F(comb(Nk - nkk, bkk)) * theta[k] ** bkk * (1 - theta[k]) ** (Nk - nkk - bkk)
        D /= F(comb(Ntot, n))
        ok &= (D * G == p)
        ndata += 1
    return {
        "mechanism": "K_STRATA_LIKELIHOOD_D_B",
        "Ns": list(Ns), "n": n, "theta": [str(t) for t in theta],
        "probability_space": "SRSWOR S from total frame; R_i~Bern(theta_k) in stratum k; observed n_k,a_k,b_k",
        "data_keys_enumerated": ndata,
        "total_probability_equals_1": total == 1,
        "brute_force_equals_D_G1_G2": bool(ok),
        "all_pass": bool(total == 1 and ok),
    }


def main():
    res = {
        "experiment_id": "T0-04_likelihood_reconstruction",
        "random_numbers_used": False,
        "assumptions": {
            "D-A": "c~Bin(N,pi), r~Bin(v,pi) independent; used in verification/fp_modular Track A (docs/02).",
            "D-B": "Same frame SRSWOR S (size n) independent of retention R_i~Bern(theta); a=|S∩C|, b=|M-a|; used by Gate 7/8 (docs/15 V-a, docs/17-21).",
            "D-C": "Disjoint SRSWOR validation split: validation S removed from analysis catalogue; used by src/dark_siren_robustness/validation_design.py (docs/06).",
            "D-D": "Track B Bayesian inclusion pipeline (docs/11): independently seeded validation frame with same law; separate SRSWOR validation; not D-B and not D-C.",
        },
        "tests": {
            "A_independent_validation": check_independent_validation(),
            "B_disjoint_srswor": check_disjoint_srswor(),
            "C_conditional_hypergeometric": check_conditional_hypergeometric(),
            "K_strata_likelihood": check_K_strata_likelihood(),
        },
    }
    res["all_pass"] = all(t["all_pass"] for t in res["tests"].values())
    path = os.path.join(OUT, "t0_likelihood_verification.json")
    with open(path, "w") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps(res, indent=2))
    if not res["all_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
