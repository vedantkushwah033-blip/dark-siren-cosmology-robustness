#!/usr/bin/env python3
"""Independent audit of Paper 2 local MLE-existence/remainder certificates."""
from __future__ import annotations
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np

MATH_NONEXISTENCE={"all_zero","all_one","complete_separation"}

def digest(p:Path)->str:
    h=hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""): h.update(block)
    return h.hexdigest()

def read(p:Path):
    with p.open(newline="",encoding="utf-8") as f: return list(csv.DictReader(f))

def audit_scenario(d:Path):
    raw,summary,manifest=d/"replicate_estimates.csv",d/"design_summary.csv",d/"manifest.json"
    rows,summaries=read(raw),read(summary)
    meta=json.loads(manifest.read_text(encoding="utf-8"))
    if digest(raw)!=meta["raw_csv_sha256"] or digest(summary)!=meta["summary_csv_sha256"]:
        raise SystemExit(f"{d.name}: manifest checksum mismatch")
    if len(rows)!=meta["attempted_fits_total"]: raise SystemExit(f"{d.name}: row count mismatch")
    out={"scenario":meta["scenario"],"rows":len(rows),"groups":[],"checks_passed":True}
    for n in meta["sample_sizes"]:
        n=int(n); group=[r for r in rows if int(r["n"])==n]
        s=next(x for x in summaries if int(x["n"])==n)
        if len(group)!=int(meta["replicates_per_size"]): raise SystemExit(f"{d.name}, n={n}: attempt count mismatch")
        statuses={}
        cert_count=0; cert_math=0; cert_numeric=0; ratio_max=0.0; ratio_n=0
        for row in group:
            status=row["status"]
            statuses[status]=statuses.get(status,0)+1
            b=float(row["score_mean_norm"]); delta=float(row["hessian_dev_op"])
            L=float(row["sample_lipschitz_L"]); lam=float(row["lambda_min_A"])
            lhs=delta+4.1*L*b/lam
            expected=int(lhs<=lam/2.0)
            got=int(row["certificate_pass"])
            if expected!=got: raise SystemExit(f"{d.name}, n={n}: certificate flag mismatch")
            bound=2*delta*b/lam**2+4*L*b**2/lam**3
            if not np.isclose(bound,float(row["remainder_bound"]),rtol=1e-10,atol=1e-12):
                raise SystemExit(f"{d.name}, n={n}: remainder bound mismatch")
            if got:
                cert_count+=1
                if status in MATH_NONEXISTENCE: cert_math+=1
                elif status!="success": cert_numeric+=1
                else:
                    rem=float(row["remainder_norm"])
                    ratio=rem/max(bound,1e-300)
                    ratio_max=max(ratio_max,ratio);ratio_n+=1
                    if rem>bound+1e-9*(1+rem): raise SystemExit(f"{d.name}, n={n}: certified remainder bound violated")
        recorded=json.loads(s["failure_status_counts"])
        if statuses!=recorded: raise SystemExit(f"{d.name}, n={n}: status count mismatch")
        if cert_math: raise SystemExit(f"{d.name}, n={n}: certificate falsely certified mathematical non-existence")
        if cert_count!=int(s["certificate_pass_count"]): raise SystemExit(f"{d.name}, n={n}: certificate count mismatch")
        if cert_numeric!=int(s["certified_numerical_failure_count"]): raise SystemExit(f"{d.name}, n={n}: numerical count mismatch")
        if cert_count and int(s["certified_mathematical_nonexistence_count"])!=0: raise SystemExit("summary math failure count mismatch")
        out["groups"].append({
            "n":n,"attempted":len(group),"success":statuses.get("success",0),
            "failures":len(group)-statuses.get("success",0),
            "certificate_pass_count":cert_count,"certificate_pass_rate":cert_count/len(group),
            "certified_mathematical_nonexistence":cert_math,
            "certified_numerical_failures":cert_numeric,
            "certified_success_count":ratio_n,
            "max_certified_remainder_to_bound_ratio":ratio_max if ratio_n else None,
            "status_counts":statuses,
        })
    out["raw_sha256"]=digest(raw);out["summary_sha256"]=digest(summary)
    (d/"independent_certificate_audit.json").write_text(json.dumps(out,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_existence_certificate_2026-12-05"))
    a=p.parse_args()
    reports=[audit_scenario(d) for d in sorted(x for x in a.root.iterdir() if x.is_dir())]
    index={"checks_passed":True,"scenarios":len(reports),"groups":sum(len(x["groups"]) for x in reports),
           "raw_rows":sum(x["rows"] for x in reports),"reports":reports}
    (a.root/"certificate_audit_index.json").write_text(json.dumps(index,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(index,indent=2,sort_keys=True))

if __name__=="__main__": main()
