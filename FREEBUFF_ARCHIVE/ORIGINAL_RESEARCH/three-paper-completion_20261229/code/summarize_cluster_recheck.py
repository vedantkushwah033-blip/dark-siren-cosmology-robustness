import csv, json, os
p = os.path.join(os.path.dirname(__file__), "..", "results", "paper1_cluster_recheck.csv")
with open(p, newline="") as fh:
    rows = list(csv.DictReader(fh))
for r in rows:
    print(r.get("m"), r.get("method"), "cov", r.get("coverage_unconditional"),
          "var_ratio", r.get("var_ratio"), "bias", r.get("bias_Hhat"),
          "emp_var", r.get("emp_var_Hhat"), "R", r.get("R"))
