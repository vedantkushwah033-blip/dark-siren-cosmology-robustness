"""Build T0_EXACT_COVERAGE_RESULTS.csv from executed JSON outputs."""
import csv
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
AUDIT = os.path.normpath(os.path.join(HERE, ".."))
OUT = os.path.join(AUDIT, "results")
ROOT = AUDIT
rows = []
cols = ["row_id", "task", "dgp", "estimand", "conditioning_scheme", "prior",
        "N", "n_or_v", "theta_or_pi", "f", "method", "exact_coverage",
        "stored_value", "abs_diff_vs_stored", "first_order_formula",
        "first_order_prediction", "exact_minus_first_order", "verdict",
        "source_script", "notes"]


def add(**kw):
    r = {c: "" for c in cols}
    r.update(kw)
    rows.append(r)


def fmt(x):
    if isinstance(x, float):
        return repr(x)
    return str(x)


da = json.load(open(os.path.join(OUT, "t0_coverage_da.json")))
for r in da["frequentist_rows"]:
    for m in ("cut", "plugin"):
        exact = r["routeA"][m]
        stored = r["stored"][m]
        if m == "plugin":
            form = "2*Phi(1.96*sqrt(W/V))-1; W=E[Var_plugin], V=Var(E_plugin-u), matching D-A DGP"
            pred = r["first_order"]["plugin_prediction_2Phi_z_sqrt_W_over_V_minus_1"]
            diff_fo = exact - pred
        else:
            from scipy.stats import norm
            ratio = r['first_order']['cut_W_over_V']
            pred = float(2 * norm.cdf(1.96 * (ratio ** 0.5)) - 1) if ratio > 0 else float('nan')
            form = ("2*Phi(1.96*sqrt(W/V))-1; W=E[Var_cut(u|c,r)], V=Var(E_cut[u|c,r]-u), "
                    "restricted to alpha>2 states where variance is finite; r=0 (alpha=2) has probability "
                    f"{r['first_order']['cut_P_alpha_le_2_variance_infinite']:.6g} and infinite variance")
            diff_fo = exact - pred
        add(row_id=f"T0-01-DA-F-{r['N']}-{r['pi']}-{r['v']}-{m}", task="T0-01", dgp="D-A independent validation",
            estimand=r["estimand"], conditioning_scheme=r["conditioning"], prior=r["prior"],
            N=fmt(r["N"]), n_or_v=fmt(r["v"]), theta_or_pi=fmt(r["pi"]), f="", method=m,
            exact_coverage=fmt(exact), stored_value=fmt(stored), abs_diff_vs_stored=fmt(abs(exact - stored)),
            first_order_formula=form, first_order_prediction=fmt(pred), exact_minus_first_order=fmt(diff_fo),
            verdict="PASS reproduction" if abs(exact - stored) <= 1e-8 else "FAIL",
            source_script="scripts/t0_coverage_da.py",
            notes="route A vs route B max endpoint mismatches=0; route pmf max rel diff=%.3g" %
                  r["max_relative_pmf_difference_between_routes"])

for r in da["bayes_rows"]:
    prior = r["prior"]
    for m in ("joint", "cut", "plugin"):
        exact = r["coverage"][m]
        stored = r["stored"][m]
        add(row_id=f"T0-01-DA-B-{r['v']}-{r['cmax']}-{prior['s']}-{prior['rho']}-{m}", task="T0-01",
            dgp="D-A independent validation (proper prior)", estimand=r["estimand"],
            conditioning_scheme=r["conditioning"],
            prior=f"Beta({prior['a']},{prior['b']}); s={prior['s']}, rho={prior['rho']}",
            N=f"Pois(lambda), lambda~Gamma(s={prior['s']},rho={prior['rho']})",
            n_or_v=fmt(r["v"]), theta_or_pi=f"pi~Beta({prior['a']},{prior['b']})", f="", method=m,
            exact_coverage=fmt(exact), stored_value=fmt(stored), abs_diff_vs_stored=fmt(abs(exact - stored)),
            first_order_formula="", first_order_prediction="", exact_minus_first_order="",
            verdict="PASS reproduction" if abs(exact - stored) <= 1e-8 else "FAIL",
            source_script="scripts/t0_coverage_da.py",
            notes=f"prior-predictive table mass={r['table_mass']:.16g}; n_quad={r['n_quad']}")

db = json.load(open(os.path.join(OUT, "t0_coverage_db.json")))
for r in db["k1_flat_rows"]:
    for m in ("cut", "joint", "naive", "plug"):
        exact = r["coverage_improper_as_miss"][m]
        stored = r["stored_improper_as_miss"][m]
        if m == "plug":
            form = "2*Phi(1.96*sqrt(f))-1; D-B K1, realised U, plug-in posterior mean theta_hat=(a+1)/(n+2)"
            pred = r["first_order_plugin_formula"]
            diff_fo = exact - pred
        elif m == "cut":
            form = "benchmark only: nominal 0.95 (no derived matched closed-form asymptotic formula for this unknown-N U estimand in Tier 0)"
            pred = 0.95
            diff_fo = exact - pred
        else:
            form = "no matched first-order formula in Tier 0 (Gate 7 linear-target formulas not applicable)"
            pred = ""
            diff_fo = ""
        add(row_id=f"T0-02-DB-K1-flat-{r['N']}-{r['n']}-{r['theta']}-{m}", task="T0-02", dgp="D-B same-frame SRSWOR K=1",
            estimand="U = N - M (realised unseen total)", conditioning_scheme="complete data space; flat prior on N; a=0 joint/naive improper counted as miss",
            prior="flat on N; theta~Beta(1,1)", N=fmt(r["N"]), n_or_v=fmt(r["n"]),
            theta_or_pi=fmt(r["theta"]), f=fmt(r["f"]), method=m,
            exact_coverage=fmt(exact), stored_value=fmt(stored), abs_diff_vs_stored=fmt(abs(exact - stored)),
            first_order_formula=form, first_order_prediction=fmt(pred), exact_minus_first_order=fmt(diff_fo),
            verdict="PASS reproduction" if abs(exact - stored) <= 2e-6 else "FAIL",
            source_script="scripts/t0_coverage_db.py",
            notes=f"kept state mass={r['kept_mass']:.16g}; D-B matched formula only for plug and nominal cut")

for r in db["boundary_rows"]:
    for m in ("cut", "joint", "naive", "plugin"):
        exact = r["compared_values"][m]
        stored = r["stored_rounded"][m]
        if m == "plugin":
            form = "2*Phi(1.96*sqrt(f))-1"
            pred = 2 * 0.975  # overwritten below
            from scipy.stats import norm
            pred = float(2 * norm.cdf(1.96 * (r["f"] ** 0.5)) - 1)
            diff_fo = exact - pred
        elif m == "cut":
            form = "benchmark only: nominal 0.95 (no derived matched closed-form asymptotic formula for this unknown-N U estimand in Tier 0)"
            pred = 0.95
            diff_fo = exact - pred
        else:
            form = ""
            pred = ""
            diff_fo = ""
        add(row_id=f"T0-02-DB-boundary-{r['N']}-{r['n']}-{r['theta']}-{m}", task="T0-02",
            dgp="D-B same-frame SRSWOR K=1", estimand="U = N - M (realised unseen total)",
            conditioning_scheme=r["comparison_mode"], prior="flat on N; theta~Beta(1,1)",
            N=fmt(r["N"]), n_or_v=fmt(r["n"]), theta_or_pi=fmt(r["theta"]), f=fmt(r["f"]),
            method=m, exact_coverage=fmt(exact), stored_value=fmt(stored),
            abs_diff_vs_stored=fmt(abs(exact - stored)), first_order_formula=form,
            first_order_prediction=fmt(pred), exact_minus_first_order=fmt(diff_fo),
            verdict="PASS reproduction (stored rounded 4dp)" if abs(exact - stored) <= 1e-4 else "FAIL",
            source_script="scripts/t0_coverage_db.py",
            notes="stored values rounded to 4 decimals; theta=0.1 row comparison conditional on a>=3 for cut/joint/naive, plug-in marginal")

pri = json.load(open(os.path.join(OUT, "t0_coverage_db_priors.json")))
for r in pri["rows"]:
    for m in ("cut", "joint", "naive", "plug"):
        exact = r["coverage"][m]
        stored = r["stored"][m]
        add(row_id=f"T0-02-DB-prior-anchor-{r['stored_key']}-{m}", task="T0-02",
            dgp="D-B same-frame SRSWOR K=1 (proper prior anchor)", estimand="U = N - M (realised unseen total)",
            conditioning_scheme="complete data space; proper prior on N; CDF-at-target interval rule",
            prior=str(tuple(r["prior"])), N=fmt(r["N"]), n_or_v=fmt(r["n"]),
            theta_or_pi=fmt(r["theta"]), f=fmt(r["f"]), method=m,
            exact_coverage=fmt(exact), stored_value=fmt(stored), abs_diff_vs_stored=fmt(abs(exact - stored)),
            first_order_formula="", first_order_prediction="", exact_minus_first_order="",
            verdict="PASS reproduction" if abs(exact - stored) <= 1e-8 else "FAIL",
            source_script="scripts/t0_coverage_db_priors.py",
            notes=f"anchor config (300,60,0.5) only; nq={r['nq']} Gauss-Jacobi; historical 81-grid vs Gauss-Jacobi difference={abs(exact-stored):.3g}")

for r in db["k2_rows"]:
    for m in ("coherent", "cutB", "cutC", "cutA"):
        exact = r["coverage"][m]
        stored = r["stored"]["coverage"][m]
        add(row_id=f"T0-02-DB-K2-{r['Nt']}-{r['N1']}-{r['n']}-{r['theta']}-{m}", task="T0-02",
            dgp="D-B same-frame SRSWOR K=2", estimand="U2 = N2 - M2 (realised unseen total, stratum 2)",
            conditioning_scheme="complete data space; N total known, N1 unknown flat prior on 0..Nt; theta_k~Beta(1,1); theta quadrature",
            prior="flat on N1; theta_k~Beta(1,1)", N=fmt(r["Nt"]), n_or_v=fmt(r["n"]),
            theta_or_pi=str(tuple(r["theta"])), f=fmt(r["n"] / r["Nt"]), method=m,
            exact_coverage=fmt(exact), stored_value=fmt(stored), abs_diff_vs_stored=fmt(abs(exact - stored)),
            first_order_formula="", first_order_prediction="", exact_minus_first_order="",
            verdict="PASS reproduction (quadrature tolerance 2e-3)" if abs(exact - stored) <= 2e-3 else "FAIL",
            source_script="scripts/t0_coverage_db.py",
            notes=f"our nq={r['nq']} Gauss-Jacobi; historical used 81x81 uniform +/-10sd grid; difference reflects historical quadrature error")

path = os.path.join(ROOT, "T0_EXACT_COVERAGE_RESULTS.csv")
with open(path, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, quoting=csv.QUOTE_ALL)
    w.writeheader()
    w.writerows(rows)
# Verify uniform width and parse
with open(path, newline="", encoding="utf-8") as fh:
    parsed = list(csv.reader(fh))
widths = set(len(x) for x in parsed)
assert widths == {len(cols)}, widths
print("wrote", path, "rows", len(rows), "cols", len(cols), "widths", widths)
print("verdict counts", {v: sum(1 for r in rows if r["verdict"] == v) for v in sorted(set(r["verdict"] for r in rows))})
