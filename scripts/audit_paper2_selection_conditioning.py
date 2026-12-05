#!/usr/bin/env python3
"""Post-hoc paired success-selection audit for Paper 2 rare-event ledgers.

Compares the nonlinear sample MLE and one-step estimator on the exact same
successful-fit validation draws, and separately quantifies how conditioning
the one-step estimator on MLE success changes its covariance relative to the
unconditional SRSWOR one-step covariance.
"""
from __future__ import annotations
import argparse, csv, json, hashlib
from pathlib import Path
import numpy as np


def rows(path: Path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def digest(path: Path) -> str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""):
            h.update(block)
    return h.hexdigest()


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("research/paper2/experiments/rare_event_srswor_2026-12-05_multiframe5seed"))
    args=p.parse_args()
    result=[]
    for d in sorted(x for x in args.root.iterdir() if x.is_dir()):
        raw_path=d/"replicate_estimates.csv"
        summary_path=d/"design_summary.csv"
        manifest_path=d/"manifest.json"
        if not (raw_path.exists() and summary_path.exists() and manifest_path.exists()):
            continue
        raw=rows(raw_path)
        summaries=rows(summary_path)
        manifest=json.loads(manifest_path.read_text(encoding="utf-8"))
        for n in manifest["sample_sizes"]:
            n=int(n)
            g=[r for r in raw if int(r["n"])==n]
            good=[r for r in g if r["status"]=="success"]
            if len(g)!=int(manifest["replicates_per_size"]) or len(good)<2:
                raise SystemExit(f"{d.name}, n={n}: invalid attempt or success count")
            b=np.asarray([[float(r["beta0_hat"]),float(r["beta1_hat"])] for r in good])
            t=np.asarray([[float(r["beta0_one_step"]),float(r["beta1_one_step"])] for r in good])
            all_t=np.asarray([[float(r["beta0_one_step"]),float(r["beta1_one_step"])] for r in g])
            cov_b=np.cov(b,rowvar=False,ddof=1)
            cov_t=np.cov(t,rowvar=False,ddof=1)
            cov_all_t=np.cov(all_t,rowvar=False,ddof=1)
            s=next(x for x in summaries if int(x["n"])==n)
            cov_lin=np.array([[float(s["lin_cov_00"]),float(s["lin_cov_01"])],
                              [float(s["lin_cov_01"]),float(s["lin_cov_11"])]])
            # All three distributions are now matched explicitly:
            # nonlinear-vs-one-step on successful draws, and selection effect
            # comparing one-step success-only with one-step on all draws.
            trace_b=float(np.trace(cov_b))
            trace_t=float(np.trace(cov_t))
            trace_all_t=float(np.trace(cov_all_t))
            trace_lin=float(np.trace(cov_lin))
            record={
                "scenario":manifest["scenario"],"seed":manifest["seed"],"M":manifest["M"],
                "n":n,"validation_fraction":n/manifest["M"],
                "attempted":len(g),"successful":len(good),"failed":len(g)-len(good),
                "failure_rate":1-len(good)/len(g),
                "mle_success_cov_trace":trace_b,
                "one_step_success_cov_trace":trace_t,
                "mle_vs_one_step_success_trace_ratio":trace_b/trace_t,
                "one_step_success_vs_all_draws_trace_ratio":trace_t/trace_all_t,
                "one_step_all_draws_vs_exact_linearized_trace_ratio":trace_all_t/trace_lin,
                "mle_success_vs_unconditional_linearized_trace_ratio":trace_b/trace_lin,
                "mle_one_step_success_cov_frobenius_difference":float(np.linalg.norm(cov_b-cov_t,ord="fro")),
                "mle_one_step_success_cov_relative_frobenius_difference":float(np.linalg.norm(cov_b-cov_t,ord="fro")/np.linalg.norm(cov_t,ord="fro")),
                "mle_mean_error0_success":float(b.mean(axis=0)[0]-float(s["beta0_frame_target"])),
                "mle_mean_error1_success":float(b.mean(axis=0)[1]-float(s["beta1_frame_target"])),
                "one_step_mean_error0_success":float(t.mean(axis=0)[0]-float(s["beta0_frame_target"])),
                "one_step_mean_error1_success":float(t.mean(axis=0)[1]-float(s["beta1_frame_target"])),
                "raw_sha256":digest(raw_path),"summary_sha256":digest(summary_path),
            }
            result.append(record)
    if not result:
        raise SystemExit("No valid scenario folders found.")
    out_csv=args.root/"selection_conditioning_audit.csv"
    out_json=args.root/"selection_conditioning_audit.json"
    with out_csv.open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=list(result[0]))
        writer.writeheader();writer.writerows(result)
    payload={
        "audit":"paired_success_conditioning_comparison",
        "status":"post_hoc_reconstruction_from_archived_raw_data",
        "scenarios":len(set(r["scenario"] for r in result)),
        "design_groups":len(result),
        "total_attempted_draws":sum(r["attempted"] for r in result),
        "all_summaries_reconstructed_from_same_successful_draws":True,
        "interpretation":"The ratio mle_vs_one_step_success_trace_ratio compares nonlinear and one-step estimates on exactly the same successful MLE draws. one_step_success_vs_all_draws_trace_ratio quantifies selection induced by conditioning the linearized estimator on MLE success. Neither is the unconditional variance of a nonexistent MLE.",
        "records":result,
        "csv_sha256":digest(out_csv),
    }
    out_json.write_text(json.dumps(payload,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps({k:v for k,v in payload.items() if k!="records"},indent=2,sort_keys=True))
    for r in result: print(json.dumps(r,sort_keys=True))


if __name__=="__main__":
    main()
