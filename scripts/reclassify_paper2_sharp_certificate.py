#!/usr/bin/env python3
"""Post-hoc analytic tightening of Paper 2 logistic MLE certificate.

Uses the exact global derivative supremum sqrt(3)/18 instead of the older
valid but loose 1/4 bound. It does not refit any MLE and does not tune a
threshold to simulation outcomes.
"""
from __future__ import annotations
import argparse,csv,hashlib,json,math
from pathlib import Path
from statistics import NormalDist
import numpy as np

C_SHARP=math.sqrt(3.0)/18.0
OLD_C=1.0/4.0
FACTOR=C_SHARP/OLD_C
Z=NormalDist().inv_cdf(0.975)

def sha(path:Path)->str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def read(path:Path):
    with path.open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))

def wilson(k,n):
    if n<=0:return (None,None)
    p=k/n;z2=Z*Z;den=1+z2/n
    c=(p+z2/(2*n))/den
    h=Z*math.sqrt(p*(1-p)/n+z2/(4*n*n))/den
    return max(0,c-h),min(1,c+h)

def audit_frame(d:Path):
    raw,summary,manifest=d/"replicate_estimates.csv",d/"design_summary.csv",d/"manifest.json"
    rows,summaries=read(raw),read(summary)
    m=json.loads(manifest.read_text(encoding="utf-8"))
    if sha(raw)!=m["raw_csv_sha256"] or sha(summary)!=m["summary_csv_sha256"]:
        raise SystemExit(f"{d.name}: source checksum mismatch")
    if len(rows)!=m["attempted_fits_total"]:
        raise SystemExit(f"{d.name}: raw row count mismatch")
    groups=[]
    for n in m["sample_sizes"]:
        n=int(n);g=[r for r in rows if int(r["n"])==n]
        s=next(x for x in summaries if int(x["n"])==n)
        if len(g)!=int(m["replicates_per_size"]):raise SystemExit(f"{d.name}, n={n}: wrong replicate count")
        pass_count=0;cert_math=0;cert_numeric=0;bound_violations=0;remainder_ratios=[]
        success=0;failed=0;old_passes=0;singular=0
        statuses={}
        for row in g:
            status=row["status"];statuses[status]=statuses.get(status,0)+1
            hmin=float(row["sample_hessian_min_eigenvalue"])
            a=float(row["sample_whitened_score_norm"])
            Lold=float(row["sample_whitened_lipschitz_L"])
            old_pass=int(row["sample_whitened_certificate_pass"])
            old_passes+=old_pass
            if not math.isfinite(hmin) or hmin<=0 or not math.isfinite(a) or not math.isfinite(Lold):
                singular+=1;new_pass=False;Lsharp=float("nan");bound=float("nan")
            else:
                Lsharp=FACTOR*Lold
                lhs=4.1*Lsharp*a
                new_pass=bool(lhs<=0.5)
                bound=4.0*Lsharp*a*a
            if new_pass:
                pass_count+=1
                if status in {"all_zero","all_one","complete_separation"}:cert_math+=1
                elif status!="success":cert_numeric+=1
                else:
                    observed=float(row["sample_whitened_remainder_norm"])
                    if observed>bound+1e-9*(1+observed):bound_violations+=1
                    remainder_ratios.append(observed/max(bound,1e-300))
            if status=="success":success+=1
            else:failed+=1
        if statuses!=json.loads(s["failure_status_counts"]):
            raise SystemExit(f"{d.name}, n={n}: status totals mismatch")
        if success!=int(s["successful"]) or failed!=int(s["failed"]):
            raise SystemExit(f"{d.name}, n={n}: success/failure totals mismatch")
        lo,hi=wilson(pass_count,len(g))
        slo,shi=wilson(pass_count,success)
        if cert_math or cert_numeric or bound_violations:
            raise SystemExit(f"{d.name}, n={n}: sharpened certificate validation failed")
        groups.append({
            "scenario":m["scenario"],"seed":m["seed"],"frame_prevalence":m["frame_event_fraction"],
            "M":m["M"],"n":n,"attempted":len(g),"successful":success,"failed":failed,
            "old_certificate_passes":old_passes,"sharp_certificate_passes":pass_count,
            "sharp_certificate_pass_rate":pass_count/len(g),
            "sharp_certificate_wilson95_low":lo,"sharp_certificate_wilson95_high":hi,
            "sharp_certificate_sensitivity_among_successes":pass_count/success if success else None,
            "sharp_sensitivity_wilson95_low":slo,"sharp_sensitivity_wilson95_high":shi,
            "certified_mathematical_nonexistence":cert_math,
            "certified_numerical_failures":cert_numeric,
            "remainder_bound_violations":bound_violations,
            "max_certified_remainder_to_bound_ratio":max(remainder_ratios) if remainder_ratios else None,
            "sharp_constant":C_SHARP,"old_constant":OLD_C,"L_sharp_over_L_old":FACTOR,
            "source_raw_sha256":sha(raw),"source_summary_sha256":sha(summary)
        })
    return groups

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_second_seedset_rep10000"))
    a=p.parse_args()
    dirs=sorted(x for x in a.root.iterdir() if x.is_dir())
    if len(dirs)!=6:raise SystemExit(f"Expected 6 frame folders, found {len(dirs)}")
    groups=[g for d in dirs for g in audit_frame(d)]
    if len(groups)!=36 or sum(g["attempted"] for g in groups)!=360000:
        raise SystemExit("Expected 36 groups and 360,000 attempts")
    by_n=[]
    for n in sorted(set(g["n"] for g in groups)):
        rows=[g for g in groups if g["n"]==n]
        N=sum(g["attempted"] for g in rows);S=sum(g["successful"] for g in rows)
        P=sum(g["sharp_certificate_passes"] for g in rows)
        lo,hi=wilson(P,N);slo,shi=wilson(P,S)
        by_n.append({
            "n":n,"validation_fraction":n/1500,"frame_count":len(rows),"attempted":N,
            "successful":S,"certificate_passes":P,"pass_rate":P/N,
            "wilson95_low":lo,"wilson95_high":hi,
            "sensitivity_among_successes":P/S,
            "sensitivity_wilson95_low":slo,"sensitivity_wilson95_high":shi,
            "frames_with_at_least_one_pass":sum(g["sharp_certificate_passes"]>0 for g in rows)
        })
    rawcsv=a.root/"sharp_certificate_reclassification_by_frame.csv"
    n_csv=a.root/"sharp_certificate_reclassification_by_n.csv"
    for path,rows in [(rawcsv,groups),(n_csv,by_n)]:
        with path.open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    total_pass=sum(g["sharp_certificate_passes"] for g in groups)
    payload={
      "status":"post_hoc_analytic_tightening_using_exact_logistic_derivative_supremum",
      "sharp_derivative_constant":C_SHARP,"old_derivative_bound":OLD_C,
      "sharp_to_old_lipschitz_ratio":FACTOR,
      "attempts":sum(g["attempted"] for g in groups),
      "successful_mles":sum(g["successful"] for g in groups),
      "failed_mles":sum(g["failed"] for g in groups),
      "sharp_certificate_passes":total_pass,
      "sharp_certificate_pass_rate":total_pass/360000,
      "sharp_certificate_sensitivity_among_successes":total_pass/sum(g["successful"] for g in groups),
      "certified_mathematical_nonexistence":sum(g["certified_mathematical_nonexistence"] for g in groups),
      "certified_numerical_failures":sum(g["certified_numerical_failures"] for g in groups),
      "remainder_bound_violations":sum(g["remainder_bound_violations"] for g in groups),
      "max_certified_remainder_to_bound_ratio":max((g["max_certified_remainder_to_bound_ratio"] or 0) for g in groups),
      "groups":len(groups),"checks_passed":True,"by_n":by_n,
      "by_frame_csv_sha256":sha(rawcsv),"by_n_csv_sha256":sha(n_csv),
      "warning":"The derivative constant is analytically sharp and not tuned to the data. This is a deterministic post-hoc reclassification of archived draws; independent validation requires a fresh pre-specified frame set."
    }
    (a.root/"sharp_certificate_reclassification.json").write_text(json.dumps(payload,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(payload,indent=2,sort_keys=True))

if __name__=="__main__":main()
