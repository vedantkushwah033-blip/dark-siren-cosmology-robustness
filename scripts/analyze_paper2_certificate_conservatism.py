#!/usr/bin/env python3
"""Quantify conservatism of Paper 2's deterministic MLE-existence certificate."""
from __future__ import annotations
import argparse,csv,json,hashlib
from pathlib import Path
import numpy as np

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def read(path):
    with path.open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))

def quant(x):
    a=np.asarray(x,dtype=float)
    return {f"q{int(q*100):02d}":float(np.quantile(a,q)) for q in (0,.01,.05,.25,.5,.75,.95,.99,1)}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_existence_certificate_2026-12-05"))
    args=ap.parse_args()
    records=[]
    for d in sorted(x for x in args.root.iterdir() if x.is_dir()):
        p=d/"replicate_estimates.csv"
        if not p.exists():continue
        rows=read(p)
        groups=sorted(set(int(r["n"]) for r in rows))
        for n in groups:
            g=[r for r in rows if int(r["n"])==n]
            ratio=[]; delta_ratio=[]; curvature_ratio=[]; success_ratio=[]; fail_ratio=[]
            for r in g:
                lam=float(r["lambda_min_A"])
                dterm=float(r["hessian_dev_op"])
                cterm=4.1*float(r["sample_lipschitz_L"])*float(r["score_mean_norm"])/lam
                den=lam/2
                ratio.append((dterm+cterm)/den)
                delta_ratio.append(dterm/den)
                curvature_ratio.append(cterm/den)
                (success_ratio if r["status"]=="success" else fail_ratio).append((dterm+cterm)/den)
            passes=sum(int(r["certificate_pass"]) for r in g)
            records.append({
                "scenario":d.name,"n":n,"attempted":len(g),"certificate_passes":passes,
                "certificate_pass_rate":passes/len(g),
                "certificate_lhs_over_threshold_all":json.dumps(quant(ratio),sort_keys=True),
                "hessian_deviation_over_threshold_all":json.dumps(quant(delta_ratio),sort_keys=True),
                "curvature_term_over_threshold_all":json.dumps(quant(curvature_ratio),sort_keys=True),
                "certificate_lhs_over_threshold_success":json.dumps(quant(success_ratio),sort_keys=True) if success_ratio else "{}",
                "certificate_lhs_over_threshold_failure":json.dumps(quant(fail_ratio),sort_keys=True) if fail_ratio else "{}",
                "raw_sha256":sha(p),
            })
    out=args.root/"certificate_conservatism_diagnostics.csv"
    with out.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
    index={"groups":len(records),"attempts":sum(r["attempted"] for r in records),
           "certificate_passes":sum(r["certificate_passes"] for r in records),
           "all_certificate_pass_rates_zero":all(r["certificate_passes"]==0 for r in records),
           "csv_sha256":sha(out),"records":records}
    (args.root/"certificate_conservatism_diagnostics.json").write_text(json.dumps(index,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(index,indent=2,sort_keys=True))

if __name__=="__main__":main()
