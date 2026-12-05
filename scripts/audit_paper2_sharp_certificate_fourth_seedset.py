#!/usr/bin/env python3
"""Independent reconstruction audit for the second-seed Paper 2 sample-Hessian certificate."""
from __future__ import annotations
import argparse,csv,hashlib,json,math
from pathlib import Path
import numpy as np

NONEXISTENCE={"all_zero","all_one","complete_separation"}

def sha(path:Path)->str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""):h.update(block)
    return h.hexdigest()

def read(path:Path):
    with path.open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))

def audit_scenario(d:Path)->dict:
    raw,summary,manifest=d/"replicate_estimates.csv",d/"design_summary.csv",d/"manifest.json"
    rows,summaries=read(raw),read(summary)
    meta=json.loads(manifest.read_text(encoding="utf-8"))
    if sha(raw)!=meta["raw_csv_sha256"] or sha(summary)!=meta["summary_csv_sha256"]:
        raise SystemExit(f"{d.name}: manifest checksum mismatch")
    if len(rows)!=meta["attempted_fits_total"]:
        raise SystemExit(f"{d.name}: raw row count mismatch")
    frame_beta=np.asarray(meta["frame_target_mle"],dtype=float)
    groups=[]
    for n in meta["sample_sizes"]:
        n=int(n);g=[r for r in rows if int(r["n"])==n]
        summ=next((s for s in summaries if int(s["n"])==n),None)
        if summ is None or len(g)!=int(meta["replicates_per_size"]):
            raise SystemExit(f"{d.name}, n={n}: group or attempt count mismatch")
        statuses={};passes=0;certified_math=0;certified_numeric=0
        ratios=[];successful=0;failed=0;singular=0
        for row in g:
            status=row["status"];statuses[status]=statuses.get(status,0)+1
            # Verify the exact validation-sample membership fingerprint is present.
            member_hash=row["sample_membership_sha256"]
            if len(member_hash)!=64 or any(c not in "0123456789abcdef" for c in member_hash):
                raise SystemExit(f"{d.name}, n={n}: invalid sample membership SHA256")
            H=np.array([[float(row["sample_hessian_00"]),float(row["sample_hessian_01"])],
                        [float(row["sample_hessian_01"]),float(row["sample_hessian_11"])]])
            score=np.array([float(row["score_mean_0"]),float(row["score_mean_1"])])
            eig,Q=np.linalg.eigh(H)
            hmin=float(eig[0]);hmax=float(eig[-1])
            if not np.isclose(hmin,float(row["sample_hessian_min_eigenvalue"]),rtol=1e-9,atol=1e-12):
                raise SystemExit(f"{d.name}, n={n}: sample Hessian minimum eigenvalue mismatch")
            if hmin>0 and not np.isclose(hmax/hmin,float(row["sample_hessian_condition_number"]),rtol=1e-9,atol=1e-12):
                raise SystemExit(f"{d.name}, n={n}: Hessian condition number mismatch")
            if not math.isfinite(hmin) or hmin<=0:
                singular+=1
                expected_pass=0
                bound=float("nan")
            else:
                H_inv_sqrt=(Q*(1.0/np.sqrt(eig)))@Q.T
                H_sqrt=(Q*np.sqrt(eig))@Q.T
                v=H_inv_sqrt@score
                v_record=np.array([float(row["sample_whitened_score_0"]),float(row["sample_whitened_score_1"])])
                if not np.allclose(v,v_record,rtol=1e-9,atol=1e-11):
                    raise SystemExit(f"{d.name}, n={n}: whitened score vector mismatch")
                a=float(np.linalg.norm(v))
                if not np.isclose(a,float(row["sample_whitened_score_norm"]),rtol=1e-9,atol=1e-11):
                    raise SystemExit(f"{d.name}, n={n}: whitened score norm mismatch")
                L=float(row["sample_whitened_lipschitz_L"])
                L_old=float(row["sample_whitened_lipschitz_L_old"])
                sharp_factor=(math.sqrt(3.0)/18.0)/0.25
                if not np.isclose(L,sharp_factor*L_old,rtol=1e-10,atol=1e-12):
                    raise SystemExit(f"{d.name}, n={n}: exact sharp derivative constant ratio mismatch")
                lhs=4.1*L*a
                expected_pass=int(math.isfinite(lhs) and lhs<=0.5)
                bound=4.0*L*a*a
            actual_pass=int(row["sample_whitened_certificate_pass"])
            if expected_pass!=actual_pass:
                raise SystemExit(f"{d.name}, n={n}: certificate flag mismatch")
            if actual_pass:
                passes+=1
                if status in NONEXISTENCE:certified_math+=1
                elif status!="success":certified_numeric+=1
            if status=="success":
                successful+=1
                if hmin>0:
                    bhat=np.array([float(row["beta0_hat"]),float(row["beta1_hat"])])
                    vhat=H_sqrt@(bhat-frame_beta)-v
                    observed=float(np.linalg.norm(vhat))
                    recorded=float(row["sample_whitened_remainder_norm"])
                    if not np.isclose(observed,recorded,rtol=1e-8,atol=1e-10):
                        raise SystemExit(f"{d.name}, n={n}: remainder reconstruction mismatch")
                    if actual_pass:
                        recorded_bound=float(row["sample_whitened_remainder_bound"])
                        if not np.isclose(bound,recorded_bound,rtol=1e-9,atol=1e-11):
                            raise SystemExit(f"{d.name}, n={n}: remainder-bound formula mismatch")
                        if observed>bound+1e-9*(1+observed):
                            raise SystemExit(f"{d.name}, n={n}: certified remainder bound violated")
                        ratios.append(observed/max(bound,1e-300))
            else:
                failed+=1
        if statuses!=json.loads(summ["failure_status_counts"]):
            raise SystemExit(f"{d.name}, n={n}: status counts mismatch")
        if successful!=int(summ["successful"]) or failed!=int(summ["failed"]):
            raise SystemExit(f"{d.name}, n={n}: fit counts mismatch")
        if passes!=int(summ["sample_whitened_certificate_pass_count"]):
            raise SystemExit(f"{d.name}, n={n}: certificate pass count mismatch")
        if certified_math!=int(summ["sample_whitened_certified_mathematical_nonexistence_count"]):
            raise SystemExit(f"{d.name}, n={n}: certified non-existence mismatch")
        if certified_numeric!=int(summ["sample_whitened_certified_numerical_failure_count"]):
            raise SystemExit(f"{d.name}, n={n}: certified numerical failure mismatch")
        groups.append({"n":n,"attempted":len(g),"successful":successful,"failed":failed,
                       "singular_sample_hessian":singular,"certificate_passes":passes,
                       "certificate_pass_rate":passes/len(g),
                       "certificate_sensitivity_among_successes":passes/successful if successful else None,
                       "certified_mathematical_nonexistence":certified_math,
                       "certified_numerical_failures":certified_numeric,
                       "max_certified_remainder_to_bound_ratio":max(ratios) if ratios else None,
                       "status_counts":statuses})
    out={"scenario":meta["scenario"],"rows":len(rows),"groups":groups,
         "raw_sha256":sha(raw),"summary_sha256":sha(summary),"checks_passed":True}
    (d/"independent_sample_hessian_certificate_audit.json").write_text(json.dumps(out,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fourth_seedset_sharp_10000"))
    args=p.parse_args()
    scenario_dirs=sorted(x for x in args.root.iterdir() if x.is_dir())
    if len(scenario_dirs)!=6: raise SystemExit(f"Expected six frame folders, found {len(scenario_dirs)}")
    reports=[audit_scenario(d) for d in scenario_dirs]
    group_count=sum(len(x["groups"]) for x in reports)
    raw_count=sum(x["rows"] for x in reports)
    if group_count!=36 or raw_count!=360000: raise SystemExit(f"Expected 36 groups and 360000 rows, got {group_count} / {raw_count}")
    index={"checks_passed":all(x["checks_passed"] for x in reports),
           "scenarios":len(reports),"groups":group_count,
           "raw_rows":raw_count,"reports":reports}
    (args.root/"independent_sample_hessian_certificate_audit_index.json").write_text(json.dumps(index,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(index,indent=2,sort_keys=True))

if __name__=="__main__":main()
