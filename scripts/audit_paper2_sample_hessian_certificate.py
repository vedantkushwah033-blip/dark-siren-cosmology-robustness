#!/usr/bin/env python3
"""Independent audit for Paper 2 sample-Hessian-whitened MLE certificate."""
from __future__ import annotations
import argparse,csv,hashlib,json,math
from pathlib import Path
import numpy as np

NONEXISTENCE={"all_zero","all_one","complete_separation"}

def sha(path:Path)->str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""): h.update(block)
    return h.hexdigest()

def read(path:Path):
    with path.open(newline="",encoding="utf-8") as f:
        return list(csv.DictReader(f))

def audit_scenario(d:Path)->dict:
    raw,summary,manifest=d/"replicate_estimates.csv",d/"design_summary.csv",d/"manifest.json"
    rows,summaries=read(raw),read(summary)
    meta=json.loads(manifest.read_text(encoding="utf-8"))
    if sha(raw)!=meta["raw_csv_sha256"] or sha(summary)!=meta["summary_csv_sha256"]:
        raise SystemExit(f"{d.name}: manifest checksum mismatch")
    if len(rows)!=meta["attempted_fits_total"]:
        raise SystemExit(f"{d.name}: raw row count mismatch")
    groups=[]
    for n in meta["sample_sizes"]:
        n=int(n)
        g=[r for r in rows if int(r["n"])==n]
        summ=next((s for s in summaries if int(s["n"])==n),None)
        if summ is None or len(g)!=int(meta["replicates_per_size"]):
            raise SystemExit(f"{d.name}, n={n}: group/attempt count mismatch")
        statuses={}; passes=0; certified_math=0; certified_numeric=0
        ratios=[]; successful=0; failed=0; singular_hessian=0
        for row in g:
            status=row["status"]
            statuses[status]=statuses.get(status,0)+1
            hmin=float(row["sample_hessian_min_eigenvalue"])
            a=float(row["sample_whitened_score_norm"])
            L=float(row["sample_whitened_lipschitz_L"])
            if not math.isfinite(hmin) or hmin<=0:
                singular_hessian+=1
                expected_pass=0
                bound=float("nan")
            else:
                lhs=4.1*L*a
                expected_pass=int(math.isfinite(lhs) and lhs<=0.5)
                bound=4.0*L*a*a
            actual_pass=int(row["sample_whitened_certificate_pass"])
            if expected_pass!=actual_pass:
                raise SystemExit(f"{d.name}, n={n}: certificate flag mismatch")
            if actual_pass:
                passes+=1
                if status in NONEXISTENCE:
                    certified_math+=1
                elif status!="success":
                    certified_numeric+=1
            if status=="success":
                successful+=1
                if actual_pass:
                    observed=float(row["sample_whitened_remainder_norm"])
                    recorded_bound=float(row["sample_whitened_remainder_bound"])
                    if not np.isclose(bound,recorded_bound,rtol=1e-10,atol=1e-12):
                        raise SystemExit(f"{d.name}, n={n}: remainder-bound formula mismatch")
                    if observed>bound+1e-9*(1+observed):
                        raise SystemExit(f"{d.name}, n={n}: certified remainder bound violated")
                    ratios.append(observed/max(bound,1e-300))
            else:
                failed+=1
        recorded_status=json.loads(summ["failure_status_counts"])
        if statuses!=recorded_status:
            raise SystemExit(f"{d.name}, n={n}: status counts mismatch")
        if successful!=int(summ["successful"]) or failed!=int(summ["failed"]):
            raise SystemExit(f"{d.name}, n={n}: fit counts mismatch")
        if passes!=int(summ["sample_whitened_certificate_pass_count"]):
            raise SystemExit(f"{d.name}, n={n}: pass count mismatch")
        if certified_math!=int(summ["sample_whitened_certified_mathematical_nonexistence_count"]):
            raise SystemExit(f"{d.name}, n={n}: certified non-existence count mismatch")
        if certified_numeric!=int(summ["sample_whitened_certified_numerical_failure_count"]):
            raise SystemExit(f"{d.name}, n={n}: certified numerical failure count mismatch")
        groups.append({
            "n":n,"attempted":len(g),"successful":successful,"failed":failed,
            "singular_sample_hessian":singular_hessian,
            "certificate_passes":passes,"certificate_pass_rate":passes/len(g),
            "certificate_sensitivity_among_successes":passes/successful if successful else None,
            "certified_mathematical_nonexistence":certified_math,
            "certified_numerical_failures":certified_numeric,
            "max_certified_remainder_to_bound_ratio":max(ratios) if ratios else None,
            "status_counts":statuses,
        })
    out={"scenario":meta["scenario"],"rows":len(rows),"groups":groups,
         "raw_sha256":sha(raw),"summary_sha256":sha(summary),"checks_passed":True}
    (d/"independent_sample_hessian_certificate_audit.json").write_text(
        json.dumps(out,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05"))
    args=p.parse_args()
    reports=[audit_scenario(d) for d in sorted(x for x in args.root.iterdir() if x.is_dir())]
    index={"checks_passed":all(x["checks_passed"] for x in reports),
           "scenarios":len(reports),"groups":sum(len(x["groups"]) for x in reports),
           "raw_rows":sum(x["rows"] for x in reports),"reports":reports}
    (args.root/"independent_sample_hessian_certificate_audit_index.json").write_text(
        json.dumps(index,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(index,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
