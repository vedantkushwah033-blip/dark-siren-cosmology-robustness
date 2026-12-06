#!/usr/bin/env python3
"""Exact fixed-frame SRSWOR probability of 1-D logistic-MLE non-existence."""
from __future__ import annotations
import argparse, csv, hashlib, itertools, json, math, platform, time
from pathlib import Path
import numpy as np

SCENARIOS = {
    "rare_6pct": {"seed":20261206, "beta":[-3.0,0.9]},
    "rare_1_5pct": {"seed":20261207, "beta":[-4.5,0.9]},
    "rare_1_5pct_seed2": {"seed":20261208, "beta":[-4.5,0.9]},
    "rare_1_5pct_seed3": {"seed":20261209, "beta":[-4.5,0.9]},
    "rare_1_5pct_seed4": {"seed":20261210, "beta":[-4.5,0.9]},
    "rare_1_5pct_seed5": {"seed":20261211, "beta":[-4.5,0.9]},
}
SIZES=(100,300,600,1000,1200,1350)
M=1500
REPS=10000
BASE=Path("research/paper2/experiments")

def expit(x):
    x=np.asarray(x,dtype=float); out=np.empty_like(x); pos=x>=0
    out[pos]=1/(1+np.exp(-x[pos]))
    ex=np.exp(x[~pos]); out[~pos]=ex/(1+ex)
    return out

def sha256(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for b in iter(lambda:f.read(1<<20),b""): h.update(b)
    return h.hexdigest()

def exact_counts(z,y,n):
    """Exact integer count using unique selected cross-class extremes."""
    z=np.asarray(z,float); y=np.asarray(y,int); m=len(z)
    if y.shape!=(m,) or not np.isin(y,[0,1]).all(): raise ValueError("Invalid frame")
    order=np.argsort(z,kind="mergesort"); zs=z[order]; ys=y[order]
    if np.unique(zs).size!=m: raise ValueError("Tied z values are unsupported")
    if not 2<=n<=m: raise ValueError("Require 2 <= n <= M")
    p=int(ys.sum()); q=m-p
    zero=math.comb(q,n) if q>=n else 0
    one=math.comb(p,n) if p>=n else 0
    pp=np.cumsum(ys)-ys
    pn=np.arange(m)-pp
    sp=p-np.cumsum(ys)
    sn=q-np.cumsum(1-ys)
    ip=np.flatnonzero(ys==1); iz=np.flatnonzero(ys==0)
    pleftz=0
    for i in ip:
        before=int(pp[i])
        for j in iz[iz>i]:
            a=before+int(sn[j])
            if a>=n-2: pleftz+=math.comb(a,n-2)
    zleftp=0
    for i in iz:
        before=int(pn[i])
        for j in ip[ip>i]:
            a=before+int(sp[j])
            if a>=n-2: zleftp+=math.comb(a,n-2)
    total=math.comb(m,n)
    fail=zero+one+pleftz+zleftp
    if fail>total: raise AssertionError("Invalid subset count")
    return {
        "M":m,"P":p,"N":q,"n":n,"all_zero_subsets":zero,"all_one_subsets":one,
        "positive_left_negative_subsets":pleftz,"negative_left_positive_subsets":zleftp,
        "failure_subsets":fail,"total_subsets":total,
        "all_zero_probability":zero/total,"all_one_probability":one/total,
        "positive_left_negative_probability":pleftz/total,
        "negative_left_positive_probability":zleftp/total,
        "failure_probability":fail/total,"existence_probability":1-fail/total
    }

def brute(z,y,n):
    bad=0
    for s in itertools.combinations(range(len(z)),n):
        yy=np.asarray(y)[list(s)]; zz=np.asarray(z)[list(s)]
        fail=bool(np.all(yy==0) or np.all(yy==1))
        if not fail:
            z0=zz[yy==0]; z1=zz[yy==1]
            fail=bool(z0.max()<z1.min() or z1.max()<z0.min())
        bad+=int(fail)
    return bad

def brute_tests():
    rng=np.random.default_rng(20261206); count=0
    for m in range(5,11):
        for t in range(20):
            z=rng.permutation(np.arange(m)).astype(float)
            y=rng.binomial(1,.4,size=m)
            for n in range(2,m):
                a=exact_counts(z,y,n)["failure_subsets"]; b=brute(z,y,n)
                if a!=b: raise AssertionError((m,t,n,a,b))
                count+=1
    try: exact_counts(np.array([0.,0.,1.]),np.array([0,1,0]),2)
    except ValueError: tie_test=True
    else: tie_test=False
    if not tie_test: raise AssertionError("Tied covariates must be rejected")
    return {"checks_passed":True,"brute_force_comparisons":count,"tied_covariate_rejection":True}

def wilson(k,n):
    z=1.959963984540054; p=k/n; d=1+z*z/n
    c=(p+z*z/(2*n))/d
    h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return max(0,c-h),min(1,c+h)

def source_path(s,n):
    folder="rare_event_srswor_2026-12-05_multiframe5seed" if n in (100,300,600) else f"rare_event_srswor_2026-12-05_multiframe5seed_n{n}"
    return f"research/paper2/experiments/{folder}/{s}/design_summary.csv"

def read_observed(path):
    d={}
    with open(path,newline="",encoding="utf-8") as f:
        for r in csv.DictReader(f):
            k=(r["scenario"],int(r["n"]))
            if k in d: raise ValueError(f"Duplicate status group {k}")
            if r["source_design_summary_path"]!=source_path(*k): raise ValueError(f"Wrong source path {k}")
            vals={x:int(r[x]) for x in ("all_zero","all_one","complete_separation","line_search_failed","success")}
            if sum(vals.values())!=int(r["attempted"]) or int(r["attempted"])!=REPS:
                raise ValueError(f"Status totals do not reconcile {k}")
            vals["source_path"]=r["source_design_summary_path"]; d[k]=vals
    expected={(s,n) for s in SCENARIOS for n in SIZES}
    if set(d)!=expected: raise ValueError(f"Missing or extra groups: {expected-set(d)}")
    return d

def verify_sources(root,observed):
    paths=sorted({root/v["source_path"] for v in observed.values()})
    checked=0; manifests=[]
    for path in paths:
        if not path.exists(): raise FileNotFoundError(path)
        rel=str(path.relative_to(root))
        with path.open(newline="",encoding="utf-8") as f: rows=list(csv.DictReader(f))
        for r in rows:
            k=(r["scenario"],int(r["n"]))
            if k not in observed or observed[k]["source_path"]!=rel: continue
            counts=json.loads(r["failure_status_counts"]); got=observed[k]
            for label in ("all_zero","all_one","complete_separation","line_search_failed","success"):
                if int(counts.get(label,0))!=got[label]: raise AssertionError(f"Source mismatch {k}/{label}")
            if int(r["attempted"])!=REPS or sum(map(int,counts.values()))!=REPS:
                raise AssertionError(f"Source attempt mismatch {k}")
            checked+=1
    if checked!=len(observed): raise AssertionError(f"Only reconciled {checked}/{len(observed)} source groups")
    base=root/BASE/"rare_event_srswor_2026-12-05_multiframe5seed"
    for s,cfg in SCENARIOS.items():
        meta=json.loads((base/s/"manifest.json").read_text(encoding="utf-8"))
        if int(meta["seed"])!=cfg["seed"] or int(meta["M"])!=M: raise AssertionError(f"Manifest seed/M mismatch {s}")
    return {"passed":True,"source_files_checked":len(paths),"source_group_rows_checked":checked}

def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--output-root",type=Path,default=Path("research/paper2/experiments/exact_srswor_1d_separation_2026-12-06"))
    ap.add_argument("--repo-root",type=Path,default=Path("."))
    ap.add_argument("--skip-source-reconciliation",action="store_true")
    a=ap.parse_args(); a.output_root.mkdir(parents=True,exist_ok=True)
    start=time.perf_counter()
    status_file=a.output_root/"observed_status_counts.csv"
    observed=read_observed(status_file)
    source_audit={"skipped":True} if a.skip_source_reconciliation else verify_sources(a.repo_root,observed)
    brute_audit=brute_tests()
    frames={}; frows=[]
    for s,cfg in SCENARIOS.items():
        rng=np.random.default_rng(cfg["seed"]); z=rng.normal(size=M)
        y=rng.binomial(1,expit(cfg["beta"][0]+cfg["beta"][1]*z)).astype(int)
        if np.unique(z).size!=M: raise AssertionError(f"Unexpected ties {s}")
        if int(y.sum())==0 or int(y.sum())==M: raise AssertionError(f"Invalid frame {s}")
        frames[s]=(z,y)
        frows.append({"scenario":s,"seed":cfg["seed"],"M":M,"beta0":cfg["beta"][0],"beta1":cfg["beta"][1],
          "frame_events":int(y.sum()),"frame_prevalence":float(y.mean()),"unique_z":int(np.unique(z).size),
          "z_sha256":hashlib.sha256(np.asarray(z,dtype="<f8").tobytes()).hexdigest(),
          "R_sha256":hashlib.sha256(np.asarray(y,dtype="u1").tobytes()).hexdigest()})
    manifest_checks=[]
    if not a.skip_source_reconciliation:
        base=a.repo_root/BASE/"rare_event_srswor_2026-12-05_multiframe5seed"
        for fr in frows:
            meta=json.loads((base/fr["scenario"]/"manifest.json").read_text(encoding="utf-8"))
            if int(meta["frame_event_count"])!=fr["frame_events"]: raise AssertionError(f"Frame event count mismatch {fr['scenario']}")
            manifest_checks.append({"scenario":fr["scenario"],"frame_events_match":True,"seed_match":True,"M_match":True})
    frames_path=a.output_root/"finite_frames.csv"
    with frames_path.open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f); w.writerow(["scenario","seed","frame_index","z","R"])
        for s,(z,y) in frames.items():
            for i,(zi,yi) in enumerate(zip(z,y)): w.writerow([s,SCENARIOS[s]["seed"],i,format(float(zi),".17g"),int(yi)])
    exact_rows=[]; mc_rows=[]
    for s,(z,y) in frames.items():
        for n in SIZES:
            e=exact_counts(z,y,n); o=observed[(s,n)]
            k=o["all_zero"]+o["all_one"]+o["complete_separation"]
            lo,hi=wilson(k,REPS); expected=REPS*e["failure_probability"]
            se=math.sqrt(REPS*e["failure_probability"]*(1-e["failure_probability"]))
            exact_rows.append({"scenario":s,"seed":SCENARIOS[s]["seed"],"M":M,"frame_events":e["P"],
              "frame_prevalence":e["P"]/M,"n":n,"validation_fraction":n/M,
              "total_subsets":str(e["total_subsets"]),"all_zero_subsets":str(e["all_zero_subsets"]),
              "all_one_subsets":str(e["all_one_subsets"]),"positive_left_negative_subsets":str(e["positive_left_negative_subsets"]),
              "negative_left_positive_subsets":str(e["negative_left_positive_subsets"]),
              "failure_subsets":str(e["failure_subsets"]),"p_all_zero":e["all_zero_probability"],
              "p_all_one":e["all_one_probability"],"p_positive_left_negative":e["positive_left_negative_probability"],
              "p_negative_left_positive":e["negative_left_positive_probability"],
              "p_mle_nonexistence_exact":e["failure_probability"],"p_finite_unique_mle_exact":e["existence_probability"]})
            mc_rows.append({"scenario":s,"n":n,"source_design_summary_path":o["source_path"],"mc_attempts":REPS,
              "mc_all_zero":o["all_zero"],"mc_all_one":o["all_one"],"mc_complete_separation":o["complete_separation"],
              "mc_math_nonexistence":k,"mc_numerical_only_failure":o["line_search_failed"],
              "mc_math_nonexistence_rate":k/REPS,"wilson95_low":lo,"wilson95_high":hi,
              "exact_probability":e["failure_probability"],"expected_mc_failure_count":expected,
              "standardized_mc_deviation":(k-expected)/se if se>0 else 0.0,
              "exact_inside_pointwise_wilson95":lo<=e["failure_probability"]<=hi,
              "status_total":sum(o[x] for x in ("all_zero","all_one","complete_separation","line_search_failed","success"))})
    write_csv(a.output_root/"frame_summary.csv",frows)
    write_csv(a.output_root/"exact_mle_failure_probabilities.csv",exact_rows)
    write_csv(a.output_root/"monte_carlo_crosscheck.csv",mc_rows)
    checks={
      "experiment":"paper2_exact_conditional_srswor_1d_logistic_mle_nonexistence","date":"2026-12-06",
      "status":"completed","M":M,"scenarios":list(SCENARIOS),"sample_sizes":list(SIZES),
      "exact_probability_groups":len(exact_rows),"mc_groups":len(mc_rows),"mc_attempts_reviewed":len(mc_rows)*REPS,
      "small_frame_brute_force":brute_audit,"source_reconciliation":source_audit,"frame_manifest_checks":manifest_checks,
      "all_mc_pointwise_wilson95_include_exact":all(r["exact_inside_pointwise_wilson95"] for r in mc_rows),
      "all_status_totals_reconcile":all(r["status_total"]==REPS for r in mc_rows),
      "frame_event_counts":{r["scenario"]:r["frame_events"] for r in frows},
      "runtime_seconds":time.perf_counter()-start,"python":platform.python_version(),"numpy":np.__version__,
      "sha256":{x.name:sha256(x) for x in [status_file,frames_path,a.output_root/"frame_summary.csv",
        a.output_root/"exact_mle_failure_probabilities.csv",a.output_root/"monte_carlo_crosscheck.csv"]}}
    (a.output_root/"verification.json").write_text(json.dumps(checks,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    run={**checks,"script":"scripts/exact_paper2_srswor_separation_probabilities.py",
      "scope":"Exact conditional SRSWOR design probability for an intercept-plus-one-continuous-covariate finite frame with distinct covariates.",
      "limitations":"Not a multivariate result; ties are rejected; does not make nonlinear MLE covariance exact or establish unconditional regenerated-frame inference.",
      "counting_identity":"For each separated sample, count its unique selected maximum of one class and minimum of the other; the other n-2 units can only be same-class units beyond those extremes. Sum binomial counts over the extreme pair, both orientations, plus one-class samples."}
    (a.output_root/"run_manifest.json").write_text(json.dumps(run,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(checks,indent=2,sort_keys=True))

if __name__=="__main__": main()

# Reproducibility trigger: exact 1-D fixed-frame SRSWOR audit committed on 2026-12-06.
