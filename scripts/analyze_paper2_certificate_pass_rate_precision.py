#!/usr/bin/env python3
"""Binomial precision diagnostics for Paper 2 finite-frame certificate outcomes."""
from __future__ import annotations
import argparse,csv,json,hashlib,math
from pathlib import Path
from statistics import NormalDist

Z=NormalDist().inv_cdf(0.975)

def sha(path:Path)->str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def wilson(k:int,n:int):
    if n<=0:return (None,None)
    p=k/n;z2=Z*Z;den=1+z2/n
    center=(p+z2/(2*n))/den
    half=Z*math.sqrt(p*(1-p)/n+z2/(4*n*n))/den
    return max(0.0,center-half),min(1.0,center+half)

def read(path:Path):
    with path.open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_second_seedset_rep10000"))
    a=p.parse_args()
    cells=[]
    for d in sorted(x for x in a.root.iterdir() if x.is_dir()):
        raw=d/"replicate_estimates.csv";summary=d/"design_summary.csv";manifest=d/"manifest.json"
        m=json.loads(manifest.read_text(encoding="utf-8"))
        if sha(raw)!=m["raw_csv_sha256"] or sha(summary)!=m["summary_csv_sha256"]:
            raise SystemExit(f"{d.name}: source checksum mismatch")
        for row in read(summary):
            n=int(row["n"]);attempted=int(row["attempted"]);success=int(row["successful"]);failed=int(row["failed"])
            passed=int(row["sample_whitened_certificate_pass_count"])
            math_fail=sum(v for k,v in json.loads(row["failure_status_counts"]).items() if k in {"all_zero","all_one","complete_separation"})
            numeric_fail=sum(v for k,v in json.loads(row["failure_status_counts"]).items() if k not in {"success","all_zero","all_one","complete_separation"})
            if passed>success or attempted!=success+failed or math_fail+numeric_fail!=failed:
                raise SystemExit(f"{d.name}, n={n}: inconsistent denominators")
            plo,phi=wilson(passed,attempted)
            slo,shi=wilson(passed,success)
            flo,fhi=wilson(failed,attempted)
            cells.append({
                "scenario":m["scenario"],"seed":m["seed"],"frame_prevalence":m["frame_event_fraction"],
                "M":m["M"],"n":n,"validation_fraction":n/m["M"],"attempted":attempted,
                "MLE_successful":success,"MLE_failed":failed,"MLE_failure_rate":failed/attempted,
                "MLE_failure_wilson95_low":flo,"MLE_failure_wilson95_high":fhi,
                "certificate_passes":passed,"certificate_pass_rate":passed/attempted,
                "certificate_pass_wilson95_low":plo,"certificate_pass_wilson95_high":phi,
                "certificate_passes_among_successes":passed/success if success else None,
                "certificate_sensitivity_wilson95_low":slo,"certificate_sensitivity_wilson95_high":shi,
                "mathematical_nonexistence_failures":math_fail,"numerical_fit_failures":numeric_fail,
                "raw_sha256":sha(raw),"summary_sha256":sha(summary)
            })
    aggregate=[]
    for n in sorted(set(x["n"] for x in cells)):
        rows=[x for x in cells if x["n"]==n]
        N=sum(x["attempted"] for x in rows);S=sum(x["MLE_successful"] for x in rows)
        F=sum(x["MLE_failed"] for x in rows);P=sum(x["certificate_passes"] for x in rows)
        lo,hi=wilson(P,N);slo,shi=wilson(P,S);flo,fhi=wilson(F,N)
        aggregate.append({
            "scope":"all six fixed frames pooled descriptively","n":n,"frame_count":len(rows),
            "attempted":N,"successful":S,"failed":F,"MLE_failure_rate":F/N,
            "MLE_failure_wilson95_low":flo,"MLE_failure_wilson95_high":fhi,
            "certificate_passes":P,"certificate_pass_rate":P/N,
            "certificate_pass_wilson95_low":lo,"certificate_pass_wilson95_high":hi,
            "certificate_sensitivity_among_successes":P/S,
            "certificate_sensitivity_wilson95_low":slo,"certificate_sensitivity_wilson95_high":shi,
            "interpretation":"Pooled across six different realized frames; descriptive weighted average, not an IID common-probability model."
        })
    raw_csv=a.root/"certificate_pass_rate_precision_by_frame.csv"
    agg_csv=a.root/"certificate_pass_rate_precision_by_n.csv"
    for out,rows in [(raw_csv,cells),(agg_csv,aggregate)]:
        with out.open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    payload={"method":"Wilson score 95% intervals for independent replicate outcomes within each fixed frame and n",
             "z_975":Z,"frame_design_cells":len(cells),"pooled_sample_sizes":aggregate,
             "per_frame_csv_sha256":sha(raw_csv),"pooled_csv_sha256":sha(agg_csv),
             "warning":"Intervals quantify Monte Carlo uncertainty conditional on each realized frame. Pooled across frames is descriptive and not a shared IID frame-level probability model."}
    (a.root/"certificate_pass_rate_precision.json").write_text(json.dumps(payload,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(payload,indent=2,sort_keys=True))

if __name__=="__main__":main()
