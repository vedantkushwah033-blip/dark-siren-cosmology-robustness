#!/usr/bin/env python3
"""Independent formula/hash audit for Paper 2 Serfling certificate bound tables."""
from __future__ import annotations
import argparse,csv,hashlib,json,math
from pathlib import Path
import numpy as np

CSTAR=math.sqrt(3.0)/18.0
D=2

def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for b in iter(lambda:f.read(1<<20),b""):h.update(b)
 return h.hexdigest()

def read(p):
 with p.open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))

def main():
 ap=argparse.ArgumentParser()
 ap.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fifth_seedset_interval_sharp_2000"))
 a=ap.parse_args();root=a.root
 gp=root/"serfling_certificate_bound_delta_grid.csv"
 bp=root/"serfling_certificate_bound_best_by_frame_n.csv"
 fp=root/"serfling_certificate_frame_envelopes.csv"
 payload=json.loads((root/"serfling_certificate_probability_bound.json").read_text(encoding="utf-8"))
 for p,k in [(gp,"grid_csv_sha256"),(bp,"best_csv_sha256"),(fp,"frames_csv_sha256")]:
  if sha(p)!=payload[k]:raise SystemExit(f"{p.name}: checksum mismatch")
 grid=read(gp);best=read(bp);frames=read(fp)
 if len(frames)!=6 or len(best)!=36 or len(grid)!=36*999:
  raise SystemExit("Incorrect frame/design/delta grid counts")
 by_key={}
 for r in grid:
  n=int(r["n"]);M=int(r["M"]);rho=1-(n-1)/M
  K=float(r["K"]);delta=float(r["delta"]);t=(1-delta)**2/(8.2*CSTAR*K**3)
  h=2*D**2*math.exp(-8*n*delta**2/(D**2*K**4*rho))
  s=2*D*math.exp(-n*t*t/(2*D*K*K*rho))
  if not np.isclose(t,float(r["score_threshold_t_delta"]),rtol=1e-10,atol=1e-14):raise SystemExit("t_delta mismatch")
  if not np.isclose(h,float(r["hessian_tail_bound"]),rtol=1e-10,atol=1e-14):raise SystemExit("Hessian tail mismatch")
  if not np.isclose(s,float(r["score_tail_bound"]),rtol=1e-10,atol=1e-14):raise SystemExit("score tail mismatch")
  if not np.isclose(1-h-s,float(r["raw_lower_bound"]),rtol=1e-10,atol=1e-14):raise SystemExit("lower bound mismatch")
  by_key.setdefault((r["scenario"],n),[]).append(float(r["raw_lower_bound"]))
 for b in best:
  vals=by_key[(b["scenario"],int(b["n"]))]
  mx=max(vals)
  if not np.isclose(mx,float(b["raw_lower_bound"]),rtol=1e-10,atol=1e-14):raise SystemExit("best-delta reconstruction mismatch")
 if any(float(r["clipped_probability_lower_bound"])!=0 for r in best):
  raise SystemExit("Expected all clipped lower bounds to be zero for this declared design")
 print(json.dumps({"checks_passed":True,"frames":len(frames),"design_cells":len(best),
                   "delta_grid_rows":len(grid),"grid_sha256":sha(gp),
                   "best_sha256":sha(bp),"frame_sha256":sha(fp),
                   "all_probability_lower_bounds_zero":True},indent=2))

if __name__=="__main__":main()
