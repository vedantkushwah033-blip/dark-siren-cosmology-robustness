#!/usr/bin/env python3
"""Independent raw-ledger covariance reconstruction for Paper 2."""
from __future__ import annotations
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np

def sha(path:Path)->str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def load(path:Path):
    with path.open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))

def close(a,b):
    return bool(np.isclose(a,b,rtol=1e-9,atol=1e-12))

def audit_scenario(d:Path):
    raw,summary,manifest=d/"replicate_estimates.csv",d/"design_summary.csv",d/"manifest.json"
    rows,summaries=load(raw),load(summary)
    meta=json.loads(manifest.read_text(encoding="utf-8"))
    if sha(raw)!=meta["raw_csv_sha256"] or sha(summary)!=meta["summary_csv_sha256"]:
        raise SystemExit(f"{d.name}: raw/summary checksum mismatch")
    if len(rows)!=meta["attempted_fits_total"]:
        raise SystemExit(f"{d.name}: manifest attempt count mismatch")
    target=np.asarray(meta["frame_target_mle"],float)
    group_results=[]
    for n in meta["sample_sizes"]:
        n=int(n);g=[r for r in rows if int(r["n"])==n]
        s=next(x for x in summaries if int(x["n"])==n)
        if len(g)!=int(meta["replicates_per_size"]):
            raise SystemExit(f"{d.name}, n={n}: raw row count mismatch")
        one=np.asarray([[float(r["beta0_one_step"]),float(r["beta1_one_step"])] for r in g])
        one_mean=one.mean(axis=0)-target
        one_cov=np.cov(one,rowvar=False,ddof=1)
        lin=np.array([[float(s["lin_cov_00"]),float(s["lin_cov_01"])],
                      [float(s["lin_cov_01"]),float(s["lin_cov_11"])]])
        mles=[r for r in g if r["status"]=="success"]
        if len(mles)<2:raise SystemExit(f"{d.name}, n={n}: fewer than two successful MLEs")
        mle=np.asarray([[float(r["beta0_hat"]),float(r["beta1_hat"])] for r in mles])
        one_success=np.asarray([[float(r["beta0_one_step"]),float(r["beta1_one_step"])] for r in mles])
        mle_cov=np.cov(mle,rowvar=False,ddof=1)
        one_success_cov=np.cov(one_success,rowvar=False,ddof=1)
        mle_mean=mle.mean(axis=0)-target
        checks={
            "one_step_cov_00":close(one_cov[0,0],float(s["one_step_emp_cov_00_all_draws"])),
            "one_step_cov_01":close(one_cov[0,1],float(s["one_step_emp_cov_01_all_draws"])),
            "one_step_cov_11":close(one_cov[1,1],float(s["one_step_emp_cov_11_all_draws"])),
            "one_step_mean_0":close(one_mean[0],float(s["one_step_mean_error0_all_draws"])),
            "one_step_mean_1":close(one_mean[1],float(s["one_step_mean_error1_all_draws"])),
            "mle_cov_00_success":close(mle_cov[0,0],float(s["emp_cov_00_success_only"])),
            "mle_cov_01_success":close(mle_cov[0,1],float(s["emp_cov_01_success_only"])),
            "mle_cov_11_success":close(mle_cov[1,1],float(s["emp_cov_11_success_only"])),
            "mle_mean_0_success":close(mle_mean[0],float(s["beta0_mean_error_success_only"])),
            "mle_mean_1_success":close(mle_mean[1],float(s["beta1_mean_error_success_only"])),
        }
        if not all(checks.values()):raise SystemExit(f"{d.name}, n={n}: raw reconstruction failed {checks}")
        status={}
        for r in g:status[r["status"]]=status.get(r["status"],0)+1
        if status!=json.loads(s["failure_status_counts"]):
            raise SystemExit(f"{d.name}, n={n}: status-count reconstruction mismatch")
        out={
            "scenario":meta["scenario"],"seed":meta["seed"],"M":meta["M"],"n":n,
            "attempted":len(g),"successful":len(mles),"failed":len(g)-len(mles),
            "failure_rate":1-len(mles)/len(g),
            "one_step_cov_trace_ratio_to_linearized":float(np.trace(one_cov)/np.trace(lin)),
            "one_step_cov_trace_ratio_recorded":float(s["one_step_empirical_to_exact_linearized_trace_ratio"]),
            "one_step_mean_error_norm":float(np.linalg.norm(one_mean)),
            "mle_to_one_step_paired_success_trace_ratio":float(np.trace(mle_cov)/np.trace(one_success_cov)),
            "one_step_success_to_all_draws_trace_ratio":float(np.trace(one_success_cov)/np.trace(one_cov)),
            "MLE_success_mean_error_norm":float(np.linalg.norm(mle_mean)),
            "status_counts":status,"checks":checks,
        }
        group_results.append(out)
    return {"scenario":meta["scenario"],"groups":group_results,"raw_sha256":sha(raw),"summary_sha256":sha(summary)}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_second_seedset_rep10000"))
    args=p.parse_args()
    scenario_dirs=sorted(x for x in args.root.iterdir() if x.is_dir())
    if len(scenario_dirs)!=6:
        raise SystemExit(f"Expected six completed scenario directories; found {len(scenario_dirs)} in {args.root}")
    reports=[audit_scenario(d) for d in scenario_dirs]
    flat=[g for r in reports for g in r["groups"]]
    if len(flat)!=36 or sum(len(r["groups"]) for r in reports)!=36:
        raise SystemExit(f"Expected 36 frame-by-size groups; found {len(flat)}")
    if sum(g["attempted"] for g in flat)!=360000:
        raise SystemExit("Expected exactly 360,000 raw replicate attempts before passing audit")
    checks=all(all(x["checks"].values()) for x in flat)
    payload={
      "audit":"independent_reconstruction_from_raw_replicate_ledgers",
      "checks_passed":checks,"scenarios":len(reports),"design_groups":len(flat),
      "raw_rows":sum(x["attempted"] for x in flat),
      "total_successful":sum(x["successful"] for x in flat),
      "total_failed":sum(x["failed"] for x in flat),
      "reports":reports,
    }
    out=args.root/"independent_raw_covariance_audit.json"
    out.write_text(json.dumps(payload,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(payload,indent=2,sort_keys=True))
    if not checks:raise SystemExit("Covariance audit failed")

if __name__=="__main__":main()
