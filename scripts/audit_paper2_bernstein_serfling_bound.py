#!/usr/bin/env python3
"""Independent replay/audit of Paper 2 Bernstein-Serfling certificate bounds."""
from __future__ import annotations
import argparse,csv,hashlib,json,math
from pathlib import Path
import numpy as np

CSTAR=math.sqrt(3.0)/18.0
D=2

def expit(x):
 x=np.asarray(x,float);o=np.empty_like(x);p=x>=0
 o[p]=1/(1+np.exp(-x[p]));e=np.exp(x[~p]);o[~p]=e/(1+e);return o

def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for b in iter(lambda:f.read(1<<20),b""):h.update(b)
 return h.hexdigest()

def read(p):
 with p.open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))

def radius(x,n,M,q):
 x=np.asarray(x,float);mu=float(x.mean());v=float(np.mean((x-mu)**2))
 sig=math.sqrt(max(0,v));B=float(x.max()-x.min());aux=q/4;L=math.log(4/q)
 if B==0:return {"mean":mu,"variance":v,"range":B,"aux_delta":aux,"gamma2":0.0,"radius":0.0,"branch":"constant"}
 if n<=M/2:
  f=(n-1)/M;c=sig*B*math.sqrt(2*math.log(1/aux)/(n-1))
  gamma=(1-f)*v+f*c;branch="n_le_M_over_2"
 else:
  m=M-n-1
  if m<=0:raise ValueError("high-fraction branch needs M-n-1 positive")
  f=n/M;c=sig*B*math.sqrt(2*math.log(1/aux)/m)
  gamma=(1-f)*(((n+1)/n)*v+(m/n)*c);branch="n_gt_M_over_2"
 linear=(4/3)*L*B;eps=(linear+math.sqrt(linear*linear+8*n*L*gamma))/(2*n)
 return {"mean":mu,"variance":v,"range":B,"aux_delta":aux,"gamma2":gamma,"radius":eps,"branch":branch}

def frame(d):
 m=json.loads((d/"manifest.json").read_text(encoding="utf-8"));M=int(m["M"])
 rng=np.random.default_rng(int(m["seed"]));z=rng.normal(size=M)
 X=np.column_stack((np.ones(M),z))
 y=rng.binomial(1,expit(X@np.asarray(m["generator_coefficients"],float))).astype(float)
 if int(y.sum())!=int(m["frame_event_count"]):raise SystemExit(f"{d.name}: parent-frame count mismatch")
 beta=np.asarray(m["frame_target_mle"],float);p=expit(X@beta)
 A=X.T@(X*(p*(1-p))[:,None])/M
 ev,Q=np.linalg.eigh(A)
 if ev[0]<=0:raise SystemExit(f"{d.name}: frame information not SPD")
 Z=X@((Q*(1/np.sqrt(ev)))@Q.T)
 score=Z*(y-p)[:,None]
 H=(p*(1-p))[:,None,None]*Z[:,:,None]*Z[:,None,:]
 return m,M,Z,score,H

def close(a,b):
 return bool(np.isclose(float(a),float(b),rtol=1e-9,atol=1e-12))

def main():
 ap=argparse.ArgumentParser()
 ap.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fifth_seedset_interval_sharp_2000"))
 a=ap.parse_args();root=a.root
 dirs=sorted(x for x in root.iterdir() if x.is_dir())
 if len(dirs)!=6:raise SystemExit("Expected six finite-frame directories")
 gridpath=root/"bernstein_serfling_alpha_grid.csv"
 coordpath=root/"bernstein_serfling_coordinate_radii.csv"
 framepath=root/"bernstein_serfling_frame_envelopes.csv"
 bestpath=root/"bernstein_serfling_best_guarantee_by_frame_n.csv"
 sumpath=root/"bernstein_serfling_probability_summary.json"
 grid=read(gridpath);coords=read(coordpath);frames=read(framepath);best=read(bestpath)
 summary=json.loads(sumpath.read_text(encoding="utf-8"))
 if len(grid)!=360 or len(coords)!=2160 or len(frames)!=6 or len(best)!=36:
  raise SystemExit(f"Unexpected output rows: grid={len(grid)} coords={len(coords)} frames={len(frames)} best={len(best)}")
 if len(summary["alpha_grid"])!=10:raise SystemExit("alpha-grid size mismatch")
 frame_map={r["scenario"]:r for r in frames}
 coord_keys={(r["scenario"],int(r["n"]),float(r["alpha"]),r["kind"],int(r["row"]),None if r["column"]=="" else int(r["column"])):r for r in coords}
 grid_keys={(r["scenario"],int(r["n"]),float(r["alpha"])):r for r in grid}
 checked=0
 recomputed_best=[]
 for d in dirs:
  m,M,Z,S,G=frame(d)
  K=float(np.max(np.linalg.norm(Z,axis=1)))
  if not close(K,frame_map[m["scenario"]]["K_information_whitened_max_norm"]):
   raise SystemExit(f"{d.name}: K_F mismatch")
  with (d/"design_summary.csv").open(newline="",encoding="utf-8") as f:
   sums={int(x["n"]):x for x in csv.DictReader(f)}
  for n in map(int,m["sample_sizes"]):
   results=[]
   for alpha in summary["alpha_grid"]:
    qs=float(alpha)/(2*D);qh=float(alpha)/(2*D*D)
    sr=[radius(S[:,j],n,M,qs) for j in range(D)]
    hr=[[radius(G[:,j,k],n,M,qh) for k in range(D)] for j in range(D)]
    sb=math.sqrt(sum(x["radius"]**2 for x in sr))
    hb=math.sqrt(sum(hr[j][k]["radius"]**2 for j in range(D) for k in range(D)))
    threshold=(1-hb)**2/(8.2*CSTAR*K**3) if hb<1 else 0.0
    holds=bool(hb<1 and sb<=threshold)
    row=grid_keys[(m["scenario"],n,float(alpha))]
    checks=[close(sb,row["score_radius"]),close(hb,row["hessian_frobenius_radius"]),
            close(threshold,row["sufficient_score_threshold"]),
            bool(holds)==(str(row["condition_holds"]).strip().lower() in ("true","1"))]
    if not all(checks):raise SystemExit(f"{d.name}, n={n}, alpha={alpha}: grid formula mismatch")
    observed=int(sums[n]["interval_local_certificate_pass_count"])
    if int(row["observed_certificate_passes"])!=observed:
     raise SystemExit(f"{d.name}, n={n}: observed pass count mismatch")
    for j,x in enumerate(sr):
     c=coord_keys[(m["scenario"],n,float(alpha),"score",j,None)]
     for key,v in [("population_mean",x["mean"]),("population_variance",x["variance"]),
                   ("range",x["range"]),("aux_delta",x["aux_delta"]),("gamma2",x["gamma2"]),("radius",x["radius"])]:
      if not close(c[key],v):raise SystemExit(f"{d.name}: score coordinate table mismatch {key}")
    for j in range(D):
     for k in range(D):
      x=hr[j][k];c=coord_keys[(m["scenario"],n,float(alpha),"hessian",j,k)]
      for key,v in [("population_mean",x["mean"]),("population_variance",x["variance"]),
                    ("range",x["range"]),("aux_delta",x["aux_delta"]),("gamma2",x["gamma2"]),("radius",x["radius"])]:
       if not close(c[key],v):raise SystemExit(f"{d.name}: Hessian coordinate table mismatch {key}")
    results.append({"scenario":m["scenario"],"seed":m["seed"],"M":M,"n":n,
      "alpha":float(alpha),"validation_fraction":n/M,"score_radius":sb,
      "hessian_frobenius_radius":hb,"K":K,"sufficient_score_threshold":threshold,
      "condition_holds":holds,"guaranteed_lower_probability":1-float(alpha) if holds else 0.0,
      "observed_certificate_passes":observed})
    checked+=1
   passing=[x for x in results if x["condition_holds"]]
   chosen=max(passing,key=lambda x:x["guaranteed_lower_probability"]) if passing else results[-1]
   recomputed_best.append(chosen)
 if len(recomputed_best)!=36:raise SystemExit("Best-cell reconstruction count mismatch")
 for r,b in zip(sorted(recomputed_best,key=lambda x:(x["scenario"],x["n"])),
                sorted(best,key=lambda x:(x["scenario"],int(x["n"])))):
  for k in ["scenario","seed","M","n","alpha","condition_holds","guaranteed_lower_probability"]:
   if str(r[k])!=str(b[k]):raise SystemExit(f"Best-cell selection mismatch: {k}")
 if sha(gridpath)!=summary["grid_sha256"] if "grid_sha256" in summary else False:
  raise SystemExit("Grid SHA mismatch")
 print(json.dumps({"checks_passed":True,"frames":6,"frame_design_cells":36,
   "alpha_evaluations":checked,"component_rows":len(coords),
   "grid_sha256":sha(gridpath),"coordinate_sha256":sha(coordpath),
   "frame_sha256":sha(framepath),"best_sha256":sha(bestpath),
   "maximum_guaranteed_lower_probability":max(float(x["guaranteed_lower_probability"]) for x in best)},indent=2))

if __name__=="__main__":main()
