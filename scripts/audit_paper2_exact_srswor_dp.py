#!/usr/bin/env python3
"""Independent DP audit of exact 1-D logistic-MLE non-existence for every n."""
from __future__ import annotations
import argparse, csv, hashlib, itertools, json, math, random, time
from pathlib import Path

DEFAULT_ROOT = Path("research/paper2/experiments/exact_srswor_1d_separation_2026-12-06")
SCENARIOS = ("rare_6pct","rare_1_5pct","rare_1_5pct_seed2","rare_1_5pct_seed3","rare_1_5pct_seed4","rare_1_5pct_seed5")
THRESHOLDS = (0.1,0.01,0.001,1e-4,1e-6,1e-9,1e-12)

def sha256(path: Path) -> str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""): h.update(block)
    return h.hexdigest()

def read_frames(path: Path):
    frames={}
    with path.open(newline="",encoding="utf-8") as f:
        for row in csv.DictReader(f):
            name=row["scenario"]
            if name not in SCENARIOS: raise ValueError(f"Unexpected scenario {name}")
            frames.setdefault(name,[]).append((float(row["z"]),int(row["R"]),int(row["frame_index"])))
    if set(frames)!=set(SCENARIOS): raise ValueError("Frame set mismatch")
    for name,records in frames.items():
        if len(records)!=1500: raise ValueError(f"{name}: expected 1500 records")
        records.sort(key=lambda x:x[0])
        if len({x[0] for x in records})!=len(records): raise ValueError(f"{name}: tied z unsupported")
        if sorted(x[2] for x in records)!=list(range(1500)): raise ValueError(f"{name}: incomplete frame index")
    return frames

def ordered_mixed_subsequence_counts(labels, first_label):
    """Count subsequences first_label+ then opposite_label+, by length."""
    m=len(labels); first_only=[0]*(m+1); mixed=[0]*(m+1); seen=0
    for label in labels:
        seen+=1
        if label==first_label:
            for k in range(seen,0,-1): first_only[k]+=first_only[k-1]
            first_only[1]+=1
        else:
            for k in range(seen,0,-1): mixed[k]+=mixed[k-1]+first_only[k-1]
    return mixed

def exact_curve(records):
    labels=[x[1] for x in records]; m=len(labels); positives=sum(labels); negatives=m-positives
    pos_neg=ordered_mixed_subsequence_counts(labels,1)
    neg_pos=ordered_mixed_subsequence_counts(labels,0)
    rows=[]
    for n in range(2,m+1):
        zero=math.comb(negatives,n) if negatives>=n else 0
        one=math.comb(positives,n) if positives>=n else 0
        p_then_n=pos_neg[n]; n_then_p=neg_pos[n]
        failure=zero+one+p_then_n+n_then_p; total=math.comb(m,n)
        if failure>total: raise AssertionError(f"Invalid subset count n={n}")
        probability=failure/total
        rows.append({"n":n,"validation_fraction":n/m,"all_zero_subsets":zero,
          "all_one_subsets":one,"positive_then_negative_subsets":p_then_n,
          "negative_then_positive_subsets":n_then_p,"failure_subsets":failure,
          "total_subsets":total,"p_mle_nonexistence_exact":probability,
          "p_finite_unique_mle_exact":1.0-probability})
    return rows

def pattern_is_ordered(labels,first_label):
    seen_second=False; second_label=1-first_label
    for label in labels:
        if label==second_label: seen_second=True
        elif label==first_label and seen_second: return False
    return True

def small_frame_tests():
    rng=random.Random(20261206); comparisons=0; monotonicity_sequences=0
    for m in range(5,11):
        for _ in range(20):
            z=list(range(m)); rng.shuffle(z); y=[rng.randrange(2) for _ in range(m)]
            order=sorted(range(m),key=lambda i:z[i]); labels=[y[i] for i in order]
            dp10=ordered_mixed_subsequence_counts(labels,1); dp01=ordered_mixed_subsequence_counts(labels,0)
            p=sum(labels); q=m-p
            previous_probability=1.0
            for n in range(2,m+1):
                dp=(math.comb(p,n) if p>=n else 0)+(math.comb(q,n) if q>=n else 0)+dp10[n]+dp01[n]
                brute=0
                for subset in itertools.combinations(range(m),n):
                    sample=[labels[i] for i in subset]
                    pure=all(x==0 for x in sample) or all(x==1 for x in sample)
                    separated=pattern_is_ordered(sample,1) or pattern_is_ordered(sample,0)
                    brute+=int(pure or separated)
                if dp!=brute: raise AssertionError((m,n,dp,brute,labels))
                probability=dp/math.comb(m,n)
                if probability>previous_probability+1e-14:
                    raise AssertionError(("non-monotone finite-frame failure probability",m,n,previous_probability,probability))
                previous_probability=probability
                comparisons+=1
            monotonicity_sequences+=1
    return {"checks_passed":True,"brute_force_comparisons":comparisons,
      "monotonicity_sequences_checked":monotonicity_sequences,"monotonicity_checks_passed":True}

def verify_selected(curves,root):
    path=root/"exact_mle_failure_probabilities.csv"; expected={}
    with path.open(newline="",encoding="utf-8") as f:
        for row in csv.DictReader(f): expected[(row["scenario"],int(row["n"]))]=row
    checked=0
    mapping={"positive_left_negative_subsets":"positive_then_negative_subsets",
      "negative_left_positive_subsets":"negative_then_positive_subsets"}
    fields=("all_zero_subsets","all_one_subsets","positive_left_negative_subsets",
      "negative_left_positive_subsets","failure_subsets","total_subsets")
    for name,rows in curves.items():
        for row in rows:
            key=(name,row["n"])
            if key not in expected: continue
            source=expected[key]
            for col in fields:
                dpcol=mapping.get(col,col)
                if int(source[col])!=int(row[dpcol]): raise AssertionError(f"DP count mismatch {key}/{col}")
            if not math.isclose(float(source["p_mle_nonexistence_exact"]),row["p_mle_nonexistence_exact"],rel_tol=1e-13,abs_tol=0.0):
                raise AssertionError(f"DP probability mismatch {key}")
            checked+=1
    if checked!=36: raise AssertionError(f"Expected 36 selected-size checks, found {checked}")
    return {"checks_passed":True,"selected_size_groups_compared":checked}

def write_csv(path,rows):
    if not rows: raise ValueError("Refusing to write empty table")
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--root",type=Path,default=DEFAULT_ROOT); args=ap.parse_args()
    start=time.perf_counter(); root=args.root
    frames_path=root/"finite_frames.csv"; summary_path=root/"frame_summary.csv"
    frames=read_frames(frames_path); summaries={}
    with summary_path.open(newline="",encoding="utf-8") as f:
        for row in csv.DictReader(f): summaries[row["scenario"]]=row
    curves={}; out_rows=[]; frame_audits=[]
    for name in SCENARIOS:
        records=frames[name]; rows=exact_curve(records); curves[name]=rows
        events=sum(x[1] for x in records); summary=summaries.get(name)
        if summary is None or int(summary["frame_events"])!=events: raise AssertionError(f"Frame event-count mismatch {name}")
        if len(rows)!=1499 or rows[-1]["n"]!=1500: raise AssertionError(f"Incomplete curve {name}")
        upward=0; previous=1.0
        for row in rows:
            if row["p_mle_nonexistence_exact"]>previous+1e-14: upward+=1
            previous=row["p_mle_nonexistence_exact"]
            out_rows.append({"scenario":name,"seed":summary["seed"],"M":1500,"frame_events":events,**row})
        thresholds={}
        threshold_columns={0.1:"0_1",0.01:"0_01",0.001:"0_001",1e-4:"1e_04",1e-6:"1e_06",1e-9:"1e_09",1e-12:"1e_12"}
        for eps in THRESHOLDS:
            thresholds[f"n_at_or_below_{threshold_columns[eps]}"]=next((r["n"] for r in rows if r["p_mle_nonexistence_exact"]<=eps),None)
        frame_audits.append({"scenario":name,"seed":int(summary["seed"]),"M":1500,
          "frame_events":events,"frame_prevalence":events/1500,"sample_sizes_evaluated":len(rows),
          "monotone_nonincreasing_on_all_n":upward==0,"upward_steps":upward,
          **thresholds,"first_n_at_or_below_threshold":thresholds})
    small=small_frame_tests(); selected=verify_selected(curves,root)
    curve_path=root/"exact_all_n_probability_curve.csv"; threshold_path=root/"threshold_summary.csv"
    audit_path=root/"dp_audit.json"
    write_csv(curve_path,out_rows)
    write_csv(threshold_path,[{k:v for k,v in row.items() if k!="first_n_at_or_below_threshold"} for row in frame_audits])
    audit={"status":"completed","method":"independent dynamic programming over sorted binary outcome sequences",
      "scope":"Exact conditional SRSWOR non-existence probability for an intercept and one continuous covariate with distinct z values.",
      "monotonicity_result":"For a fixed scalar frame with distinct covariates, finite-MLE existence is hereditary under sample inclusion because both outcome-class covariate intervals can only expand. Coupling SRSWOR samples as prefixes of a random permutation therefore makes the non-existence probability nonincreasing in n.",
      "scenarios":len(SCENARIOS),"M":1500,"n_range":[2,1500],"exact_probability_rows":len(out_rows),
      "brute_force_validation":small,"selected_size_pair_formula_comparison":selected,
      "all_six_curves_monotone_nonincreasing":all(x["monotone_nonincreasing_on_all_n"] for x in frame_audits),
      "per_frame_thresholds":frame_audits,"runtime_seconds":time.perf_counter()-start,
      "sha256":{"finite_frames.csv":sha256(frames_path),"frame_summary.csv":sha256(summary_path),
        "exact_mle_failure_probabilities.csv":sha256(root/"exact_mle_failure_probabilities.csv"),
        "exact_all_n_probability_curve.csv":sha256(curve_path),"threshold_summary.csv":sha256(threshold_path)}}
    audit["checks_passed"]=small["checks_passed"] and selected["checks_passed"] and len(out_rows)==6*1499 and audit["all_six_curves_monotone_nonincreasing"]
    if not audit["checks_passed"]: raise AssertionError("Independent all-n DP verification failed")
    audit_path.write_text(json.dumps(audit,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(audit,indent=2,sort_keys=True))

if __name__=="__main__": main()
