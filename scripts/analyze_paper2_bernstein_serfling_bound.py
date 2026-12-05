#!/usr/bin/env python3
"""Variance-sensitive Bernstein-Serfling bound for Paper 2 certificate passage."""
from __future__ import annotations
import argparse,csv,json,hashlib,math
from pathlib import Path
import numpy as np

CSTAR=math.sqrt(3.0)/18.0
ALPHAS=(0.01,0.025,0.05,0.10,0.20,0.30,0.50,0.75,0.90,0.99)
D=2

def expit(x):
    x=np.asarray(x,float);o=np.empty_like(x);p=x>=0
    o[p]=1/(1+np.exp(-x[p]));e=np.exp(x[~p]);o[~p]=e/(1+e)
    return o

def fit_frame(X,y):
    b=np.zeros(X.shape[1])
    for _ in range(200):
        p=expit(X@b);score=X.T@(y-p);info=X.T@(X*(p*(1-p))[:,None])
        step=np.linalg.solve(info,score)
        eta=X@b;ll=float(np.sum(y*eta-np.logaddexp(0,eta)))
        scale=1.0
        while scale>=2**-25:
            cand=b+scale*step
            if np.max(np.abs(cand))<=30:
                eta2=X@cand;ll2=float(np.sum(y*eta2-np.logaddexp(0,eta2)))
                if ll2>=ll-1e-12:b=cand;break
            scale*=.5
        else: raise RuntimeError("frame MLE line search failed")
        s2=X.T@(y-expit(X@b))
        if np.linalg.norm(s2,np.inf)<=1e-9*(1+len(y)):return b
    raise RuntimeError("frame MLE convergence failure")

def radius(x,n,M,q):
    x=np.asarray(x,float);mu=float(x.mean());v=float(np.mean((x-mu)**2))
    sig=math.sqrt(max(0,v));B=float(x.max()-x.min());aux=q/4;L=math.log(4/q)
    if B==0:return {"mean":mu,"variance":v,"range":B,"aux_delta":aux,"gamma2":0.0,"radius":0.0,"branch":"constant"}
    if n<=M/2:
        f=(n-1)/M;c=sig*B*math.sqrt(2*math.log(1/aux)/(n-1))
        gamma=(1-f)*v+f*c;branch="n_le_M_over_2"
    else:
        m=M-n-1
        if m<=0:raise ValueError("M-n-1 must be positive")
        f=n/M;c=sig*B*math.sqrt(2*math.log(1/aux)/m)
        gamma=(1-f)*(((n+1)/n)*v+(m/n)*c);branch="n_gt_M_over_2"
    lin=(4/3)*L*B
    eps=(lin+math.sqrt(lin*lin+8*n*L*gamma))/(2*n)
    return {"mean":mu,"variance":v,"range":B,"aux_delta":aux,"gamma2":gamma,"radius":eps,"branch":branch}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fifth_seedset_interval_sharp_2000"))
    args=ap.parse_args();root=args.root
    dirs=sorted(x for x in root.iterdir() if x.is_dir())
    if len(dirs)!=6:raise SystemExit("Expected six frame directories")
    frame_rows=[];coord_rows=[];cell_rows=[]
    for d in dirs:
        m=json.loads((d/"manifest.json").read_text(encoding="utf-8"));M=int(m["M"])
        rng=np.random.default_rng(int(m["seed"]))
        z=rng.normal(size=M);X=np.column_stack((np.ones(M),z))
        y=rng.binomial(1,expit(X@np.asarray(m["generator_coefficients"],float))).astype(float)
        if int(y.sum())!=int(m["frame_event_count"]):raise SystemExit(f"{d.name}: frame event mismatch")
        b=fit_frame(X,y);p=expit(X@b);A=X.T@(X*(p*(1-p))[:,None])/M
        ev,Q=np.linalg.eigh(A)
        if ev[0]<=0:raise SystemExit(f"{d.name}: A not positive definite")
        Z=X@((Q*(1/np.sqrt(ev)))@Q.T)
        scores=Z*(y-p)[:,None]
        G=(p*(1-p))[:,None,None]*Z[:,:,None]*Z[:,None,:]
        if not np.allclose(scores.mean(0),0,atol=2e-8):raise SystemExit("score mean check failed")
        if not np.allclose(G.mean(0),np.eye(D),atol=1e-8):raise SystemExit("Hessian mean check failed")
        K=float(np.max(np.linalg.norm(Z,axis=1)))
        frame_rows.append({"scenario":m["scenario"],"seed":m["seed"],"M":M,
          "frame_events":int(y.sum()),"frame_prevalence":float(y.mean()),
          "K_information_whitened_max_norm":K,"A_min_eigenvalue":float(ev[0])})
        summaries={}
        with (d/"design_summary.csv").open(newline="",encoding="utf-8") as f:
            summaries={int(x["n"]):x for x in csv.DictReader(f)}
        for n0 in m["sample_sizes"]:
            n=int(n0);results=[]
            for alpha in ALPHAS:
                qs=alpha/(2*D);qh=alpha/(2*D*D)
                sr=[radius(scores[:,j],n,M,qs) for j in range(D)]
                hr=[[radius(G[:,j,k],n,M,qh) for k in range(D)] for j in range(D)]
                sb=math.sqrt(sum(x["radius"]**2 for x in sr))
                hb=math.sqrt(sum(hr[j][k]["radius"]**2 for j in range(D) for k in range(D)))
                threshold=(1-hb)**2/(8.2*CSTAR*K**3) if hb<1 else 0.0
                holds=bool(hb<1 and sb<=threshold)
                result={"scenario":m["scenario"],"seed":m["seed"],"M":M,"n":n,
                  "alpha":alpha,"validation_fraction":n/M,
                  "score_radius":sb,"hessian_frobenius_radius":hb,
                  "K":K,"sufficient_score_threshold":threshold,
                  "condition_holds":holds,
                  "guaranteed_lower_probability":1-alpha if holds else 0.0,
                  "observed_certificate_passes":int(summaries[n]["interval_local_certificate_pass_count"])}
                results.append(result);cell_rows.append(result)
                for j,x in enumerate(sr):
                    coord_rows.append({"scenario":m["scenario"],"seed":m["seed"],"n":n,
                      "alpha":alpha,"kind":"score","row":j,"column":"","population_mean":x["mean"],
                      "population_variance":x["variance"],"range":x["range"],"aux_delta":x["aux_delta"],
                      "gamma2":x["gamma2"],"radius":x["radius"],"branch":x["branch"]})
                for j in range(D):
                    for k in range(D):
                        x=hr[j][k]
                        coord_rows.append({"scenario":m["scenario"],"seed":m["seed"],"n":n,
                          "alpha":alpha,"kind":"hessian","row":j,"column":k,"population_mean":x["mean"],
                          "population_variance":x["variance"],"range":x["range"],"aux_delta":x["aux_delta"],
                          "gamma2":x["gamma2"],"radius":x["radius"],"branch":x["branch"]})
            passing=[x for x in results if x["condition_holds"]]
            chosen=max(passing,key=lambda x:x["guaranteed_lower_probability"]) if passing else results[-1]
            cell_rows.append({**chosen,"record_type":"best_guarantee"})
    grid=root/"bernstein_serfling_alpha_grid.csv"
    coords=root/"bernstein_serfling_coordinate_radii.csv"
    frames=root/"bernstein_serfling_frame_envelopes.csv"
    best=root/"bernstein_serfling_best_guarantee_by_frame_n.csv"
    with grid.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(cell_rows[0]));w.writeheader();w.writerows(cell_rows)
    with coords.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(coord_rows[0]));w.writeheader();w.writerows(coord_rows)
    with frames.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(frame_rows[0]));w.writeheader();w.writerows(frame_rows)
    # Keep one best row per frame/design, and re-evaluate all fixed alpha values.
    best_rows=[]
    for fr in frame_rows:
        for n in map(int,dirs[0].joinpath("manifest.json").read_text(encoding="utf-8") and json.loads((next(d for d in dirs if json.loads((d/"manifest.json").read_text())["scenario"]==fr["scenario"])/"manifest.json").read_text())["sample_sizes"]):
            rows=[x for x in cell_rows if x.get("record_type")!="best_guarantee" and x["scenario"]==fr["scenario"] and x["n"]==n]
            passing=[x for x in rows if x["condition_holds"]]
            best_rows.append(max(passing,key=lambda x:x["guaranteed_lower_probability"]) if passing else rows[-1])
    with best.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(best_rows[0]));w.writeheader();w.writerows(best_rows)
    payload={"source":"Bardenet & Maillard (2015), Theorem 3.5, DOI 10.3150/14-BEJ605",
      "allocation":"two-sided component q=alpha/(2d) for score and alpha/(2d^2) for Hessian; theorem auxiliary delta=q/4; exponential term <=q/4",
      "alpha_grid":list(ALPHAS),"frames":6,"design_cells":36,"evaluations":360,
      "positive_guarantee_cells":sum(x["guaranteed_lower_probability"]>0 for x in best_rows),
      "maximum_guaranteed_lower_probability":max(x["guaranteed_lower_probability"] for x in best_rows),
      "best_rows":best_rows}
    (root/"bernstein_serfling_probability_summary.json").write_text(json.dumps(payload,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(payload,indent=2,sort_keys=True))

if __name__=="__main__":main()
