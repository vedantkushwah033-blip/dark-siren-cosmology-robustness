#!/usr/bin/env python3
"""Independent audit for Paper 2 interval-sharp sample-Hessian certificate."""
from __future__ import annotations
import argparse,csv,hashlib,json,math
from pathlib import Path
import numpy as np

NONEXISTENCE={"all_zero","all_one","complete_separation"}
C_STAR=math.sqrt(3.0)/18.0

def sha(path:Path)->str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def read(path:Path):
    with path.open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))

def audit_scenario(d:Path)->dict:
    raw,summary,manifest=d/"replicate_estimates.csv",d/"design_summary.csv",d/"manifest.json"
    rows,summaries=read(raw),read(summary)
    meta=json.loads(manifest.read_text(encoding="utf-8"))
    if sha(raw)!=meta["raw_csv_sha256"] or sha(summary)!=meta["summary_csv_sha256"]:
        raise SystemExit(f"{d.name}: raw/summary checksum mismatch")
    if len(rows)!=meta["attempted_fits_total"]:
        raise SystemExit(f"{d.name}: raw row count mismatch")
    if not np.isclose(float(meta["hessian_lipschitz_derivative_constant"]),C_STAR,rtol=1e-14,atol=1e-15):
        raise SystemExit(f"{d.name}: manifest derivative constant mismatch")
    groups=[]
    for n in meta["sample_sizes"]:
        n=int(n);g=[r for r in rows if int(r["n"])==n]
        summ=next((s for s in summaries if int(s["n"])==n),None)
        if summ is None or len(g)!=int(meta["replicates_per_size"]):
            raise SystemExit(f"{d.name}, n={n}: group/attempt count mismatch")
        statuses={};passes=0;certified_math=0;certified_numeric=0
        ratios=[];successful=0;failed=0;singular=0
        matrix_passes=0;matrix_math=0;matrix_numeric=0;matrix_ratios=[]
        for row in g:
            status=row["status"];statuses[status]=statuses.get(status,0)+1
            member_hash=row["sample_membership_sha256"]
            if len(member_hash)!=64 or any(c not in "0123456789abcdef" for c in member_hash):
                raise SystemExit(f"{d.name}, n={n}: invalid sample membership fingerprint")
            H=np.array([[float(row["sample_hessian_00"]),float(row["sample_hessian_01"])],
                        [float(row["sample_hessian_01"]),float(row["sample_hessian_11"])]])
            score=np.array([float(row["score_mean_0"]),float(row["score_mean_1"])])
            eig,Q=np.linalg.eigh(H)
            hmin=float(eig[0]);hmax=float(eig[-1])
            if not np.isclose(hmin,float(row["sample_hessian_min_eigenvalue"]),rtol=1e-9,atol=1e-12):
                raise SystemExit(f"{d.name}, n={n}: sample Hessian eigenvalue mismatch")
            if hmin<=0 or not math.isfinite(hmin):
                singular+=1
                expected_pass=0
                Llocal=float("nan");bound=float("nan")
            else:
                H_inv_sqrt=(Q*(1.0/np.sqrt(eig)))@Q.T
                H_sqrt=(Q*np.sqrt(eig))@Q.T
                v=H_inv_sqrt@score
                a=float(np.linalg.norm(v))
                a_record=float(row["sample_whitened_score_norm"])
                if not np.isclose(a,a_record,rtol=1e-9,atol=1e-11):
                    raise SystemExit(f"{d.name}, n={n}: whitened score norm mismatch")
                r=float(row["interval_local_radius"])
                if not np.isclose(r,4.1*a,rtol=1e-10,atol=1e-12):
                    raise SystemExit(f"{d.name}, n={n}: interval radius mismatch")
                Llocal=float(row["interval_local_lipschitz_L"])
                Lglobal=float(row["sample_whitened_lipschitz_L"])
                cmean=float(row["interval_local_c_mean"])
                cweighted=float(row["interval_local_weighted_c_mean"])
                w3mean=float(row["interval_local_w3_mean"])
                peak_count=int(row["interval_local_critical_hit_count"])
                if not (0<=peak_count<=n):
                    raise SystemExit(f"{d.name}, n={n}: critical-hit count out of range")
                if cmean>C_STAR+1e-12:
                    raise SystemExit(f"{d.name}, n={n}: interval derivative supremum exceeds global sharp bound")
                if Llocal>Lglobal+1e-10*(1+Lglobal):
                    raise SystemExit(f"{d.name}, n={n}: local Lipschitz bound exceeds global sharp bound")
                if not (0<=cweighted<=C_STAR+1e-12):
                    raise SystemExit(f"{d.name}, n={n}: weighted interval derivative mean out of bounds")
                if not np.isclose(Llocal,cweighted*w3mean,rtol=1e-9,atol=1e-12):
                    raise SystemExit(f"{d.name}, n={n}: weighted interval Lipschitz arithmetic mismatch")
                if cmean>C_STAR+1e-12:
                    raise SystemExit(f"{d.name}, n={n}: unweighted interval derivative mean exceeds global bound")
                lhs=r*Llocal
                expected_pass=int(math.isfinite(lhs) and lhs<=0.5)
                bound=4.0*Llocal*a*a
                if not np.isclose(lhs,float(row["interval_local_certificate_lhs"]),rtol=1e-9,atol=1e-12):
                    raise SystemExit(f"{d.name}, n={n}: interval certificate lhs mismatch")
                if not np.isclose(bound,float(row["interval_local_remainder_bound"]),rtol=1e-9,atol=1e-12):
                    raise SystemExit(f"{d.name}, n={n}: interval remainder bound mismatch")
            actual_pass=int(row["interval_local_certificate_pass"])
            if expected_pass!=actual_pass:
                raise SystemExit(f"{d.name}, n={n}: scalar certificate flag mismatch")
            if hmin>0 and math.isfinite(hmin):
                Bmat=np.array([[float(row["matrix_interval_lipschitz_00"]),float(row["matrix_interval_lipschitz_01"])],
                               [float(row["matrix_interval_lipschitz_01"]),float(row["matrix_interval_lipschitz_11"])]])
                matrix_eigs=np.linalg.eigvalsh(Bmat)
                Lmat=float(matrix_eigs[-1])
                scalar_L=float(row["interval_local_lipschitz_L"])
                if not np.isclose(Lmat,float(row["matrix_interval_lipschitz_L"]),rtol=1e-9,atol=1e-12):
                    raise SystemExit(f"{d.name}, n={n}: matrix spectral norm mismatch")
                if Lmat>scalar_L+1e-10*(1+scalar_L):
                    raise SystemExit(f"{d.name}, n={n}: matrix bound exceeds scalar bound")
                mlhs=float(row["interval_local_radius"])*Lmat
                mpass=int(math.isfinite(mlhs) and mlhs<=0.5)
                mbound=4.0*Lmat*a*a
                if not np.isclose(mlhs,float(row["matrix_interval_certificate_lhs"]),rtol=1e-9,atol=1e-12):
                    raise SystemExit(f"{d.name}, n={n}: matrix certificate lhs mismatch")
                if not np.isclose(mbound,float(row["matrix_interval_remainder_bound"]),rtol=1e-9,atol=1e-12):
                    raise SystemExit(f"{d.name}, n={n}: matrix remainder bound mismatch")
            else:
                Lmat=float("nan");mpass=0;mbound=float("nan")
            if mpass!=int(row["matrix_interval_certificate_pass"]):
                raise SystemExit(f"{d.name}, n={n}: matrix certificate flag mismatch")
            if mpass:
                matrix_passes+=1
                if status in NONEXISTENCE:matrix_math+=1
                elif status!="success":matrix_numeric+=1
            if actual_pass:
                passes+=1
                if status in NONEXISTENCE:certified_math+=1
                elif status!="success":certified_numeric+=1
            if status=="success":
                successful+=1
                if hmin>0:
                    bhat=np.array([float(row["beta0_hat"]),float(row["beta1_hat"])])
                    observed=float(np.linalg.norm(H_sqrt@(bhat-np.asarray(meta["frame_target_mle"]))-v))
                    if not np.isclose(observed,float(row["sample_whitened_remainder_norm"]),rtol=1e-8,atol=1e-10):
                        raise SystemExit(f"{d.name}, n={n}: observed remainder reconstruction mismatch")
                    if actual_pass:
                        if observed>bound+1e-9*(1+observed):
                            raise SystemExit(f"{d.name}, n={n}: interval certificate remainder bound violated")
                        ratios.append(observed/max(bound,1e-300))
            else:
                failed+=1
        if statuses!=json.loads(summ["failure_status_counts"]):
            raise SystemExit(f"{d.name}, n={n}: status totals mismatch")
        if successful!=int(summ["successful"]) or failed!=int(summ["failed"]):
            raise SystemExit(f"{d.name}, n={n}: MLE attempt totals mismatch")
        if passes!=int(summ["interval_local_certificate_pass_count"]):
            raise SystemExit(f"{d.name}, n={n}: certificate pass total mismatch")
        if certified_math!=int(summ["interval_local_certified_mathematical_nonexistence_count"]):
            raise SystemExit(f"{d.name}, n={n}: certified non-existence mismatch")
        if certified_numeric!=int(summ["interval_local_certified_numerical_failure_count"]):
            raise SystemExit(f"{d.name}, n={n}: certified numerical failure mismatch")
        groups.append({
          "n":n,"attempted":len(g),"successful":successful,"failed":failed,
          "singular_sample_hessian":singular,"certificate_passes":passes,
          "certificate_pass_rate":passes/len(g),
          "certificate_sensitivity_among_successes":passes/successful if successful else None,
          "certified_mathematical_nonexistence":certified_math,
          "certified_numerical_failures":certified_numeric,
          "max_certified_remainder_to_bound_ratio":max(ratios) if ratios else None,
          "matrix_certificate_passes":matrix_passes,
          "matrix_certificate_pass_rate":matrix_passes/len(g),
          "matrix_certificate_sensitivity_among_successes":matrix_passes/successful if successful else None,
          "matrix_certified_mathematical_nonexistence":matrix_math,
          "matrix_certified_numerical_failures":matrix_numeric,
          "max_matrix_certified_remainder_to_bound_ratio":max(matrix_ratios) if matrix_ratios else None,
          "status_counts":statuses
        })
    out={"scenario":meta["scenario"],"rows":len(rows),"groups":groups,
         "raw_sha256":sha(raw),"summary_sha256":sha(summary),"checks_passed":True}
    (d/"independent_matrix_interval_sharp_certificate_audit.json").write_text(
        json.dumps(out,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_seventh_seedset_matrix_interval_sharp_2000"))
    a=p.parse_args()
    dirs=sorted(x for x in a.root.iterdir() if x.is_dir())
    if len(dirs)!=6:raise SystemExit(f"Expected 6 frame folders, found {len(dirs)}")
    reports=[audit_scenario(d) for d in dirs]
    groups=sum(len(r["groups"]) for r in reports);rows=sum(r["rows"] for r in reports)
    if groups!=36 or rows!=72000:raise SystemExit(f"Expected 36 groups/72k rows, got {groups}/{rows}")
    index={"checks_passed":True,"scenarios":len(reports),"groups":groups,"raw_rows":rows,"reports":reports}
    (a.root/"independent_matrix_interval_sharp_certificate_audit_index.json").write_text(
        json.dumps(index,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(index,indent=2,sort_keys=True))

if __name__=="__main__":main()
