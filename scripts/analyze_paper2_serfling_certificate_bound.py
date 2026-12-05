#!/usr/bin/env python3
"""Evaluate a Serfling-based pass-probability lower bound for Paper 2.

This is a deterministic, frame-conditional theorem diagnostic. It regenerates
each frame from its declared seed, computes the information-whitened covariate
envelope K_F, evaluates the bound over a predeclared delta grid, and compares
its informativeness with the observed interval-sharp certificate rate.
"""
from __future__ import annotations
import argparse,csv,hashlib,json,math
from pathlib import Path
import numpy as np

CSTAR=math.sqrt(3.0)/18.0
DELTA_GRID=np.round(np.linspace(0.001,0.999,999),3)

def expit(x):
    x=np.asarray(x,dtype=float)
    out=np.empty_like(x)
    pos=x>=0
    out[pos]=1.0/(1.0+np.exp(-x[pos]))
    ex=np.exp(x[~pos])
    out[~pos]=ex/(1.0+ex)
    return out

def fit_logistic(X,y,max_iter=150,tol=1e-9):
    beta=np.zeros(X.shape[1],dtype=float)
    for iteration in range(1,max_iter+1):
        p=expit(X@beta)
        score=X.T@(y-p)
        info=X.T@(X*(p*(1-p))[:,None])
        if not np.all(np.isfinite(info)):raise RuntimeError("non-finite frame information")
        step=np.linalg.solve(info,score)
        old_ll=float(np.sum(y*(X@beta)-np.logaddexp(0,X@beta)))
        scale=1.0;accepted=False
        while scale>=2.0**-25:
            cand=beta+scale*step
            if np.max(np.abs(cand))>30:
                scale*=.5;continue
            eta=X@cand
            ll=float(np.sum(y*eta-np.logaddexp(0,eta)))
            if ll>=old_ll-1e-12:
                beta=cand;accepted=True;break
            scale*=.5
        if not accepted:raise RuntimeError("frame full-population logistic MLE line search failed")
        pnew=expit(X@beta);snew=X.T@(y-pnew)
        if np.linalg.norm(snew,np.inf)<=tol*(1+len(y)):return beta
        if np.linalg.norm(scale*step,np.inf)<=tol*(1+np.linalg.norm(beta,np.inf)):
            if np.linalg.norm(snew,np.inf)<=1e-6*(1+len(y)):return beta
    raise RuntimeError("frame full-population MLE max iterations")

def sha(path:Path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fifth_seedset_interval_sharp_2000"))
    a=ap.parse_args()
    dirs=sorted(x for x in a.root.iterdir() if x.is_dir())
    if len(dirs)!=6:raise SystemExit(f"Expected exactly six finite-frame manifests; found {len(dirs)}")
    grid_rows=[];frame_rows=[];by_n=[]
    for d in dirs:
        m=json.loads((d/"manifest.json").read_text(encoding="utf-8"))
        M=int(m["M"]);seed=int(m["seed"]);beta_gen=np.asarray(m["generator_coefficients"],float)
        rng=np.random.default_rng(seed)
        z=rng.normal(size=M);X=np.column_stack((np.ones(M),z))
        y=rng.binomial(1,expit(X@beta_gen)).astype(float)
        if int(y.sum())!=int(m["frame_event_count"]):raise SystemExit(f"{d.name}: frame events do not regenerate")
        beta_F=fit_logistic(X,y)
        if not np.allclose(beta_F,np.asarray(m["frame_target_mle"],float),rtol=2e-7,atol=2e-8):
            raise SystemExit(f"{d.name}: frame MLE does not regenerate")
        pF=expit(X@beta_F)
        A=X.T@(X*(pF*(1-pF))[:,None])/M
        if not np.allclose(A,np.asarray(m["frame_information_A"],float),rtol=1e-8,atol=1e-11):
            raise SystemExit(f"{d.name}: full-frame information does not regenerate")
        ev,Q=np.linalg.eigh(A)
        if ev[0]<=0:raise SystemExit(f"{d.name}: full-frame information not positive definite")
        Ainvhalf=(Q*(1/np.sqrt(ev)))@Q.T
        Z=X@Ainvhalf
        K=float(np.max(np.linalg.norm(Z,axis=1)))
        scenariosum={"scenario":m["scenario"],"seed":seed,"M":M,
                     "frame_events":int(y.sum()),"frame_prevalence":float(y.mean()),
                     "K_information_whitened_max_norm":K,
                     "A_min_eigenvalue":float(ev[0]),"A_max_eigenvalue":float(ev[-1]),
                     "sample_sizes":m["sample_sizes"]}
        frame_rows.append(scenariosum)
        for n0 in m["sample_sizes"]:
            n=int(n0);rho=1-(n-1)/M
            best=None
            observed_passes=None
            summary_path=d/"design_summary.csv"
            with summary_path.open(newline="",encoding="utf-8") as f:
                summaries=list(csv.DictReader(f))
            sm=next(x for x in summaries if int(x["n"])==n)
            observed_passes=int(sm["interval_local_certificate_pass_count"])
            for delta in DELTA_GRID:
                t=(1-delta)**2/(8.2*CSTAR*K**3)
                htail=2*MATH_DIMENSION**2*math.exp(
                    -8*n*delta**2/(MATH_DIMENSION**2*K**4*rho)
                )
                stail=2*MATH_DIMENSION*math.exp(
                    -n*t*t/(2*MATH_DIMENSION*K*K*rho)
                )
                tail=htail+stail
                raw_lower=1-tail
                row={"scenario":m["scenario"],"seed":seed,"M":M,"n":n,
                     "validation_fraction":n/M,"K":K,"delta":float(delta),
                     "rho_serfling":rho,"score_threshold_t_delta":t,
                     "hessian_tail_bound":htail,"score_tail_bound":stail,
                     "union_tail_bound":tail,"raw_lower_bound":raw_lower,
                     "clipped_probability_lower_bound":max(0.0,raw_lower),
                     "observed_certificate_passes":observed_passes,
                     "observed_certificate_pass_rate":observed_passes/int(sm["attempted"])}
                grid_rows.append(row)
                if best is None or raw_lower>best["raw_lower_bound"]:best=row
            by_n.append({k:best[k] for k in [
                "scenario","seed","M","n","validation_fraction","K","delta",
                "rho_serfling","score_threshold_t_delta","hessian_tail_bound",
                "score_tail_bound","union_tail_bound","raw_lower_bound",
                "clipped_probability_lower_bound","observed_certificate_passes",
                "observed_certificate_pass_rate"]})
    grid_path=a.root/"serfling_certificate_bound_delta_grid.csv"
    best_path=a.root/"serfling_certificate_bound_best_by_frame_n.csv"
    frames_path=a.root/"serfling_certificate_frame_envelopes.csv"
    for path,records in [(grid_path,grid_rows),(best_path,by_n),(frames_path,frame_rows)]:
        with path.open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
    payload={
      "method":"Hoeffding-Serfling coordinate bounds plus union bounds for score vector and whitened sample Hessian",
      "source":"Bardenet & Maillard (2015), Bernoulli 21(3), DOI 10.3150/14-BEJ605, Proposition 2.2",
      "dimension":MATH_DIMENSION,
      "c_star":CSTAR,
      "delta_grid_points":len(DELTA_GRID),
      "frames":len(frame_rows),
      "frame_design_cells":len(by_n),
      "grid_rows":len(grid_rows),
      "all_clipped_lower_bounds_zero":all(x["clipped_probability_lower_bound"]==0 for x in by_n),
      "max_best_raw_lower_bound":max(x["raw_lower_bound"] for x in by_n),
      "minimum_K":min(x["K_information_whitened_max_norm"] for x in frame_rows),
      "maximum_K":max(x["K_information_whitened_max_norm"] for x in frame_rows),
      "grid_csv_sha256":sha(grid_path),"best_csv_sha256":sha(best_path),
      "frames_csv_sha256":sha(frames_path),
      "interpretation":"The theorem is valid but this coordinatewise worst-case bound is numerically vacuous on the current finite frames. The observed certificate pass rate is nonzero; a zero lower bound is not evidence of zero actual probability.",
      "records":by_n
    }
    (a.root/"serfling_certificate_probability_bound.json").write_text(
       json.dumps(payload,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(payload,indent=2,sort_keys=True))

MATH_DIMENSION=2

if __name__=="__main__":main()
