#!/usr/bin/env python3
"""Independent audit for the information-whitened Paper 2 MLE certificate."""
from __future__ import annotations
import argparse, csv, hashlib, json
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
    A_sqrt=np.asarray(meta["frame_information_A_sqrt"],dtype=float)
    beta_F=np.asarray(meta["frame_target_mle"],dtype=float)
    groups=[]
    for n in meta["sample_sizes"]:
        n=int(n)
        g=[r for r in rows if int(r["n"])==n]
        summ=next((s for s in summaries if int(s["n"])==n),None)
        if summ is None or len(g)!=int(meta["replicates_per_size"]):
            raise SystemExit(f"{d.name}, n={n}: group/attempt count mismatch")
        statuses={}; pass_count=0; cert_nonexist=0; cert_numeric=0
        ratios=[]; success_count=0; failures=len(g)
        for row in g:
            status=row["status"]
            statuses[status]=statuses.get(status,0)+1
            a=float(row["whitened_score_norm"])
            delta=float(row["whitened_hessian_deviation"])
            L=float(row["whitened_lipschitz_L"])
            lhs=delta+4.1*L*a
            expected_pass=int(lhs<=0.5)
            recorded_pass=int(row["whitened_certificate_pass"])
            if expected_pass!=recorded_pass:
                raise SystemExit(f"{d.name}, n={n}: certificate flag mismatch")
            bound=2.0*delta*a+4.0*L*a*a
            if not np.isclose(bound,float(row["whitened_remainder_bound"]),rtol=1e-10,atol=1e-12):
                raise SystemExit(f"{d.name}, n={n}: remainder bound mismatch")
            if recorded_pass:
                pass_count+=1
                if status in NONEXISTENCE:
                    cert_nonexist+=1
                elif status!="success":
                    cert_numeric+=1
            if status=="success":
                success_count+=1
                bhat=np.asarray([float(row["beta0_hat"]),float(row["beta1_hat"])])
                b_one=np.asarray([float(row["beta0_one_step"]),float(row["beta1_one_step"])])
                observed=float(np.linalg.norm(A_sqrt@(bhat-b_one)))
                recorded=float(row["whitened_remainder_norm"])
                if not np.isclose(observed,recorded,rtol=1e-10,atol=1e-12):
                    raise SystemExit(f"{d.name}, n={n}: standardized remainder mismatch")
                if recorded_pass:
                    if observed>bound+1e-9*(1+observed):
                        raise SystemExit(f"{d.name}, n={n}: certified remainder bound violated")
                    ratios.append(observed/max(bound,1e-300))
            else:
                failures-=1
        recorded_statuses=json.loads(summ["failure_status_counts"])
        if statuses!=recorded_statuses:
            raise SystemExit(f"{d.name}, n={n}: status count mismatch")
        if success_count!=int(summ["successful"]) or failures!=int(summ["failed"]):
            raise SystemExit(f"{d.name}, n={n}: success/failure count mismatch")
        if pass_count!=int(summ["whitened_certificate_pass_count"]):
            raise SystemExit(f"{d.name}, n={n}: certificate pass count mismatch")
        if cert_nonexist or cert_numeric:
            raise SystemExit(f"{d.name}, n={n}: a certified fit failure was detected")
        if int(summ["whitened_certified_mathematical_nonexistence_count"])!=0:
            raise SystemExit(f"{d.name}, n={n}: summary falsely records certified non-existence")
        if int(summ["whitened_certified_numerical_failure_count"])!=0:
            raise SystemExit(f"{d.name}, n={n}: summary falsely records certified numerical failure")
        groups.append({
            "n":n,"attempted":len(g),"successful":success_count,"failed":failures,
            "certificate_passes":pass_count,"certificate_pass_rate":pass_count/len(g),
            "certificate_sensitivity_among_successes":pass_count/success_count if success_count else None,
            "certified_mathematical_nonexistence":cert_nonexist,
            "certified_numeric_failure":cert_numeric,
            "max_observed_remainder_to_bound_ratio":max(ratios) if ratios else None,
            "status_counts":statuses,
        })
    out={"scenario":meta["scenario"],"rows":len(rows),"groups":groups,
         "raw_sha256":sha(raw),"summary_sha256":sha(summary),"checks_passed":True}
    (d/"independent_whitened_certificate_audit.json").write_text(
        json.dumps(out,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,
        default=Path("research/paper2/experiments/finite_frame_whitened_certificate_2026-12-05"))
    args=p.parse_args()
    dirs=sorted(x for x in args.root.iterdir() if x.is_dir())
    reports=[audit_scenario(d) for d in dirs]
    index={"checks_passed":all(x["checks_passed"] for x in reports),
           "scenarios":len(reports),"groups":sum(len(x["groups"]) for x in reports),
           "raw_rows":sum(x["rows"] for x in reports),"reports":reports}
    (args.root/"independent_whitened_certificate_audit_index.json").write_text(
        json.dumps(index,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(index,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
