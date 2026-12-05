#!/usr/bin/env python3
"""Monte Carlo precision intervals for Paper 2 interval-sharp certificates."""
from __future__ import annotations
import argparse,csv,hashlib,json,math
from pathlib import Path
from statistics import NormalDist

Z=NormalDist().inv_cdf(0.975)

def sha(path:Path)->str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def read(path:Path):
    with path.open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))

def wilson(k:int,n:int):
    if n<=0:return None,None
    p=k/n;z2=Z*Z;den=1+z2/n
    center=(p+z2/(2*n))/den
    half=Z*math.sqrt(p*(1-p)/n+z2/(4*n*n))/den
    return max(0.0,center-half),min(1.0,center+half)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fifth_seedset_interval_sharp_2000"))
    args=ap.parse_args()
    dirs=sorted(x for x in args.root.iterdir() if x.is_dir())
    if len(dirs)!=6:raise SystemExit(f"Expected six frame directories, found {len(dirs)}")
    cells=[]
    for d in dirs:
        raw=d/"replicate_estimates.csv";summ=d/"design_summary.csv";manifest=d/"manifest.json"
        meta=json.loads(manifest.read_text(encoding="utf-8"))
        if sha(raw)!=meta["raw_csv_sha256"] or sha(summ)!=meta["summary_csv_sha256"]:
            raise SystemExit(f"{d.name}: source CSV checksum mismatch")
        for row in read(summ):
            n=int(row["n"]);N=int(row["attempted"]);S=int(row["successful"]);F=int(row["failed"])
            statuses=json.loads(row["failure_status_counts"])
            P=int(row["interval_local_certificate_pass_count"])
            mathfail=sum(v for k,v in statuses.items() if k in {"all_zero","all_one","complete_separation"})
            numfail=sum(v for k,v in statuses.items() if k not in {"success","all_zero","all_one","complete_separation"})
            if N!=S+F or sum(statuses.values())!=N or mathfail+numfail!=F or P>S:
                raise SystemExit(f"{d.name}, n={n}: inconsistent denominators")
            plo,phi=wilson(P,N);slo,shi=wilson(P,S);flo,fhi=wilson(F,N)
            cells.append({
              "scenario":meta["scenario"],"seed":meta["seed"],
              "frame_events":meta["frame_event_count"],"frame_prevalence":meta["frame_event_fraction"],
              "M":meta["M"],"n":n,"validation_fraction":n/meta["M"],
              "attempted":N,"MLE_successful":S,"MLE_failed":F,
              "MLE_failure_rate":F/N,"MLE_failure_wilson95_low":flo,"MLE_failure_wilson95_high":fhi,
              "certificate_passes":P,"certificate_pass_rate":P/N,
              "certificate_pass_wilson95_low":plo,"certificate_pass_wilson95_high":phi,
              "certificate_sensitivity_among_successes":P/S if S else None,
              "certificate_sensitivity_wilson95_low":slo,"certificate_sensitivity_wilson95_high":shi,
              "all_zero_failures":statuses.get("all_zero",0),
              "all_one_failures":statuses.get("all_one",0),
              "complete_separation_failures":statuses.get("complete_separation",0),
              "numerical_failures":numfail,
              "raw_sha256":sha(raw),"summary_sha256":sha(summ)
            })
    pooled=[]
    for n in sorted(set(x["n"] for x in cells)):
        g=[x for x in cells if x["n"]==n]
        N=sum(x["attempted"] for x in g);S=sum(x["MLE_successful"] for x in g)
        F=sum(x["MLE_failed"] for x in g);P=sum(x["certificate_passes"] for x in g)
        plo,phi=wilson(P,N);slo,shi=wilson(P,S);flo,fhi=wilson(F,N)
        pooled.append({
          "interpretation":"Descriptive pooled weighted rate across six realized fixed frames; not a common frame-level probability model.",
          "frame_count":len(g),"n":n,"validation_fraction":n/g[0]["M"],
          "attempted":N,"MLE_successful":S,"MLE_failed":F,
          "MLE_failure_rate":F/N,"MLE_failure_wilson95_low":flo,"MLE_failure_wilson95_high":fhi,
          "certificate_passes":P,"certificate_pass_rate":P/N,
          "certificate_pass_wilson95_low":plo,"certificate_pass_wilson95_high":phi,
          "certificate_sensitivity_among_successes":P/S,
          "certificate_sensitivity_wilson95_low":slo,"certificate_sensitivity_wilson95_high":shi,
          "frame_pass_rate_min":min(x["certificate_pass_rate"] for x in g),
          "frame_pass_rate_max":max(x["certificate_pass_rate"] for x in g),
        })
    by_frame=args.root/"interval_sharp_mc_precision_by_frame.csv"
    by_n=args.root/"interval_sharp_mc_precision_by_n.csv"
    for path,records in ((by_frame,cells),(by_n,pooled)):
        with path.open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
    payload={
      "method":"Wilson score 95% Monte Carlo intervals, conditional on each realized parent frame and validation design",
      "z_975":Z,"frame_design_cells":len(cells),"pooled_validation_sizes":pooled,
      "frame_csv_sha256":sha(by_frame),"validation_size_csv_sha256":sha(by_n),
      "source":"six committed scenario raw/summary CSV pairs with manifest SHA256 verification",
      "warning":"Pooled rows are descriptive weighted averages across frames with different realized prevalences and geometries; they do not define a common probability law."
    }
    (args.root/"interval_sharp_mc_precision.json").write_text(json.dumps(payload,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(payload,indent=2,sort_keys=True))

if __name__=="__main__":main()
