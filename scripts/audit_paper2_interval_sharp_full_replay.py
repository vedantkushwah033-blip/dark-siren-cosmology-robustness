#!/usr/bin/env python3
"""Regenerate and independently reconstruct Paper 2 interval-sharp experiment.
# 2026-12-05: re-run now that the committed raw ledger includes weighted local-L summaries.

This audit replays each RNG stream from the scenario seed, recreates the
finite frame and every SRSWOR validation set, verifies membership fingerprints,
recomputes the interval-restricted Lipschitz certificate and Newton MLE, and
checks all stored attempt-level rows and summary counts.
"""
from __future__ import annotations
import argparse,csv,hashlib,json,math
from pathlib import Path
import numpy as np

C_STAR=math.sqrt(3.0)/18.0
T_STAR=math.log((3.0+math.sqrt(3.0))/(3.0-math.sqrt(3.0)))
NONEXISTENCE={"all_zero","all_one","complete_separation"}

def expit(x):
    x=np.asarray(x,dtype=float)
    out=np.empty_like(x)
    pos=x>=0
    out[pos]=1.0/(1.0+np.exp(-x[pos]))
    ex=np.exp(x[~pos])
    out[~pos]=ex/(1.0+ex)
    return out

def loglik(beta,X,y):
    eta=X@beta
    return float(np.sum(y*eta-np.logaddexp(0.0,eta)))

def detect_separation(z,y):
    if np.all(y==0):return "all_zero"
    if np.all(y==1):return "all_one"
    z1,z0=z[y==1],z[y==0]
    if float(np.max(z0))<float(np.min(z1)) or float(np.max(z1))<float(np.min(z0)):
        return "complete_separation"
    return None

def fit_logistic_mle(X,y,max_iter=150,tol=1e-9):
    beta=np.zeros(X.shape[1],dtype=float)
    for iteration in range(1,max_iter+1):
        p=expit(X@beta)
        score=X.T@(y-p)
        information=X.T@(X*(p*(1.0-p))[:,None])
        if not np.all(np.isfinite(information)):
            return None,"nonfinite_information",iteration,float(np.linalg.norm(score))
        try:step=np.linalg.solve(information,score)
        except np.linalg.LinAlgError:
            return None,"singular_information",iteration,float(np.linalg.norm(score))
        old_ll=loglik(beta,X,y);scale=1.0;accepted=False
        while scale>=2.0**-25:
            candidate=beta+scale*step
            if np.max(np.abs(candidate))>30:
                scale*=0.5;continue
            if loglik(candidate,X,y)>=old_ll-1e-12:
                beta=candidate;accepted=True;break
            scale*=0.5
        if not accepted:
            return None,"line_search_failed",iteration,float(np.linalg.norm(score))
        p_new=expit(X@beta);score_new=X.T@(y-p_new)
        if np.linalg.norm(score_new,ord=np.inf)<=tol*(1.0+len(y)):
            return beta,"success",iteration,float(np.linalg.norm(score_new))
        if np.linalg.norm(scale*step,ord=np.inf)<=tol*(1.0+np.linalg.norm(beta,ord=np.inf)):
            if np.linalg.norm(score_new,ord=np.inf)<=1e-6*(1.0+len(y)):
                return beta,"success",iteration,float(np.linalg.norm(score_new))
    return None,"max_iter",max_iter,float(np.linalg.norm(X.T@(y-expit(X@beta))))

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def sample_hash(idx):
    return hashlib.sha256(np.sort(idx).astype("<i8").tobytes()).hexdigest()

def close(a,b,rtol=2e-9,atol=2e-11):
    return bool(np.isclose(float(a),float(b),rtol=rtol,atol=atol))

def rows(path):
    with path.open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))

def reconstruct_frame(d):
    raw_path,summary_path,manifest_path=d/"replicate_estimates.csv",d/"design_summary.csv",d/"manifest.json"
    raw,summary=rows(raw_path),rows(summary_path)
    meta=json.loads(manifest_path.read_text(encoding="utf-8"))
    if sha(raw_path)!=meta["raw_csv_sha256"] or sha(summary_path)!=meta["summary_csv_sha256"]:
        raise SystemExit(f"{d.name}: raw/summary SHA256 mismatch")
    M=int(meta["M"]);seed=int(meta["seed"]);replicates=int(meta["replicates_per_size"])
    beta_gen=np.asarray(meta["generator_coefficients"],dtype=float)
    beta_F=np.asarray(meta["frame_target_mle"],dtype=float)
    rng=np.random.default_rng(seed)
    z=rng.normal(size=M)
    X=np.column_stack((np.ones(M),z))
    y=rng.binomial(1,expit(X@beta_gen)).astype(float)
    if int(y.sum())!=int(meta["frame_event_count"]):
        raise SystemExit(f"{d.name}: parent-frame event count does not regenerate")
    if not close(float(y.mean()),meta["frame_event_fraction"],rtol=0,atol=1e-15):
        raise SystemExit(f"{d.name}: parent-frame prevalence does not regenerate")
    p_F=expit(X@beta_F)
    frame_score=X.T@(y-p_F)
    if not np.allclose(frame_score,0.0,rtol=0,atol=2e-5):
        raise SystemExit(f"{d.name}: stored finite-frame target is not a score root")
    u=X*(y-p_F)[:,None]
    A=X.T@(X*(p_F*(1.0-p_F))[:,None])/M
    if not np.allclose(A,np.asarray(meta["frame_information_A"]),rtol=1e-8,atol=1e-11):
        raise SystemExit(f"{d.name}: frame information matrix does not regenerate")

    group_records=[]
    for n in meta["sample_sizes"]:
        n=int(n)
        g=[r for r in raw if int(r["n"])==n]
        if len(g)!=replicates:raise SystemExit(f"{d.name}, n={n}: wrong raw attempt count")
        summary_row=next((s for s in summary if int(s["n"])==n),None)
        if summary_row is None:raise SystemExit(f"{d.name}, n={n}: missing summary")
        status_counts={};pass_count=0;success_count=0;fail_count=0
        math_fail=0;numeric_fail=0;remainder_ratios=[]
        max_sample_hessian_error=0.0;max_score_error=0.0;max_L_error=0.0
        for j,row in enumerate(g):
            idx=rng.choice(M,size=n,replace=False)
            if sample_hash(idx)!=row["sample_membership_sha256"]:
                raise SystemExit(f"{d.name}, n={n}, rep={j}: SRSWOR membership hash mismatch")
            ys=y[idx];zs=z[idx];X_s=X[idx]
            event_count=int(ys.sum())
            if event_count!=int(row["sample_event_count"]):
                raise SystemExit(f"{d.name}, n={n}, rep={j}: event count mismatch")
            u_bar=np.mean(u[idx],axis=0)
            H=X_s.T@(X_s*(p_F[idx]*(1.0-p_F[idx]))[:,None])/n
            eig,Q=np.linalg.eigh(H);hmin=float(eig[0]);hmax=float(eig[-1])
            if hmin<=0 or not np.all(np.isfinite(eig)):
                raise SystemExit(f"{d.name}, n={n}, rep={j}: unexpected non-positive sample Hessian")
            H_inv_sqrt=(Q*(1.0/np.sqrt(eig)))@Q.T
            H_sqrt=(Q*np.sqrt(eig))@Q.T
            W=X_s@H_inv_sqrt
            w_norm=np.linalg.norm(W,axis=1)
            v=H_inv_sqrt@u_bar
            a=float(np.linalg.norm(v))
            r=4.1*a
            eta=X_s@beta_F
            half=r*w_norm
            lo=eta-half;hi=eta+half
            plo=expit(lo);phi=expit(hi)
            c_lo=np.abs(plo*(1-plo)*(1-2*plo))
            c_hi=np.abs(phi*(1-phi)*(1-2*phi))
            c=np.maximum(c_lo,c_hi)
            hits=((lo<=T_STAR)&(hi>=T_STAR))|((lo<=-T_STAR)&(hi>=-T_STAR))
            c[hits]=np.maximum(c[hits],C_STAR)
            c_mean=float(np.mean(c))
            w3_mean=float(np.mean(w_norm**3))
            L_local=float(np.mean(c*w_norm**3))
            c_weighted=L_local/w3_mean if w3_mean>0 else 0.0
            lhs=r*L_local
            passed=int(lhs<=0.5)
            bound=4.0*L_local*a*a

            H_record=np.array([[float(row["sample_hessian_00"]),float(row["sample_hessian_01"])],
                               [float(row["sample_hessian_01"]),float(row["sample_hessian_11"])]])
            max_sample_hessian_error=max(max_sample_hessian_error,float(np.max(np.abs(H-H_record))))
            score_record=np.array([float(row["score_mean_0"]),float(row["score_mean_1"])])
            max_score_error=max(max_score_error,float(np.max(np.abs(u_bar-score_record))))
            if not np.allclose(H,H_record,rtol=1e-9,atol=1e-12):
                raise SystemExit(f"{d.name}, n={n}, rep={j}: sample Hessian entry mismatch")
            if not np.allclose(u_bar,score_record,rtol=1e-9,atol=1e-12):
                raise SystemExit(f"{d.name}, n={n}, rep={j}: sample score mean mismatch")
            # Some ledgers predate the expanded interval-diagnostic columns.
            # Reconstruct every quantity regardless; compare each field that
            # exists in the immutable raw CSV header.
            matrix_checks={
              "whitened_score0":close(v[0],row["sample_whitened_score_0"]),
              "whitened_score1":close(v[1],row["sample_whitened_score_1"]),
              "whitened_score_norm":close(a,row["sample_whitened_score_norm"]),
              "sample_hessian_min_eigenvalue":close(hmin,row["sample_hessian_min_eigenvalue"]),
              "sample_hessian_condition":close(hmax/hmin,row["sample_hessian_condition_number"]),
              "interval_certificate_lhs":close(lhs,row["interval_local_certificate_lhs"]),
              "interval_certificate_pass":passed==int(row["interval_local_certificate_pass"])
            }
            optional_checks={
              "interval_radius":("interval_local_radius",r),
              "interval_c_mean":("interval_local_c_mean",c_mean),
              "interval_weighted_c_mean":("interval_local_weighted_c_mean",c_weighted),
              "interval_w3_mean":("interval_local_w3_mean",w3_mean),
              "interval_local_L":("interval_local_lipschitz_L",L_local),
              "interval_remainder_bound":("interval_local_remainder_bound",bound),
              "interval_peak_count":("interval_local_critical_hit_count",int(np.count_nonzero(hits)))
            }
            for label,(column,reconstructed) in optional_checks.items():
                if column in row:
                    matrix_checks[label]=(
                        int(reconstructed)==int(row[column])
                        if label=="interval_peak_count"
                        else close(reconstructed,row[column])
                    )
            if not all(matrix_checks.values()):
                raise SystemExit(f"{d.name}, n={n}, rep={j}: interval reconstruction mismatch {matrix_checks}")
            old_L=float(np.mean(w_norm**3)/4.0)
            sharp_global_L=float(np.mean(w_norm**3)*C_STAR)
            if not close(old_L,row["sample_whitened_lipschitz_L_old"]) or not close(sharp_global_L,row["sample_whitened_lipschitz_L"]):
                raise SystemExit(f"{d.name}, n={n}, rep={j}: global Lipschitz constants mismatch")
            if L_local>sharp_global_L+1e-10*(1+sharp_global_L):
                raise SystemExit(f"{d.name}, n={n}, rep={j}: local L exceeds global sharp bound")

            separation=detect_separation(zs,ys)
            if separation is not None:
                fit=None;fit_status=separation;iterations=0
            else:
                fit,fit_status,iterations,_=fit_logistic_mle(np.column_stack((np.ones(n),zs)),ys)
            stored_status=row["status"]
            if fit_status!=stored_status:
                raise SystemExit(f"{d.name}, n={n}, rep={j}: MLE status mismatch, regenerated={fit_status}, stored={stored_status}")
            status_counts[stored_status]=status_counts.get(stored_status,0)+1
            if passed:
                pass_count+=1
                if stored_status in NONEXISTENCE:math_fail+=1
                elif stored_status!="success":numeric_fail+=1
            if fit_status=="success":
                success_count+=1
                if not np.allclose(fit,[float(row["beta0_hat"]),float(row["beta1_hat"])],rtol=2e-7,atol=2e-8):
                    raise SystemExit(f"{d.name}, n={n}, rep={j}: re-fit coefficients mismatch")
                theta=H_sqrt@(fit-beta_F)
                observed=float(np.linalg.norm(theta-v))
                if not close(observed,row["sample_whitened_remainder_norm"],rtol=2e-7,atol=2e-9):
                    raise SystemExit(f"{d.name}, n={n}, rep={j}: re-fit remainder mismatch")
                if passed:
                    if observed>bound+1e-9*(1+observed):
                        raise SystemExit(f"{d.name}, n={n}, rep={j}: certified bound violation")
                    remainder_ratios.append(observed/max(bound,1e-300))
            else:
                fail_count+=1

        if status_counts!=json.loads(summary_row["failure_status_counts"]):
            raise SystemExit(f"{d.name}, n={n}: summary status counts fail regeneration")
        if success_count!=int(summary_row["successful"]) or fail_count!=int(summary_row["failed"]):
            raise SystemExit(f"{d.name}, n={n}: summary MLE totals fail regeneration")
        if pass_count!=int(summary_row["interval_local_certificate_pass_count"]):
            raise SystemExit(f"{d.name}, n={n}: summary certificate pass count mismatch")
        if math_fail or numeric_fail:
            raise SystemExit(f"{d.name}, n={n}: certified fit failure")
        group_records.append({
          "n":n,"attempted":len(g),"successful":success_count,"failed":fail_count,
          "certificate_passes":pass_count,"certificate_pass_rate":pass_count/len(g),
          "certificate_sensitivity_among_successes":pass_count/success_count,
          "certified_mle_failures":math_fail+numeric_fail,
          "max_certified_remainder_to_bound_ratio":max(remainder_ratios) if remainder_ratios else None,
          "max_sample_hessian_abs_error":max_sample_hessian_error,
          "max_score_mean_abs_error":max_score_error,
          "status_counts":status_counts
        })

    return {
      "scenario":meta["scenario"],"seed":seed,"M":M,
      "frame_event_count":int(y.sum()),"frame_event_fraction":float(y.mean()),
      "raw_rows":len(raw),"groups":group_records,
      "raw_sha256":sha(raw_path),"summary_sha256":sha(summary_path),
      "independent_rng_replay":"passed"
    }

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("research/paper2/experiments/finite_frame_sample_hessian_certificate_2026-12-05_fifth_seedset_interval_sharp_2000"))
    a=p.parse_args()
    dirs=sorted(x for x in a.root.iterdir() if x.is_dir())
    if len(dirs)!=6:raise SystemExit(f"Expected six frame dirs, found {len(dirs)}")
    reports=[reconstruct_frame(d) for d in dirs]
    groups=[g for r in reports for g in r["groups"]]
    total_attempts=sum(g["attempted"] for g in groups)
    total_pass=sum(g["certificate_passes"] for g in groups)
    total_success=sum(g["successful"] for g in groups)
    if len(groups)!=36 or total_attempts!=72000:raise SystemExit(f"Expected 36 groups/72000 attempts, got {len(groups)}/{total_attempts}")
    out={
      "checks_passed":True,"audit_type":"full_rng_replay_and_independent_estimator_refit",
      "scenarios":len(reports),"groups":len(groups),"raw_rows":total_attempts,
      "successful_mle_fits":total_success,"failed_mle_fits":total_attempts-total_success,
      "certificate_passes":total_pass,"certificate_pass_rate":total_pass/total_attempts,
      "certificate_sensitivity_among_successes":total_pass/total_success,
      "maximum_certified_remainder_to_bound_ratio":max(
         g["max_certified_remainder_to_bound_ratio"] or 0 for g in groups),
      "reports":reports
    }
    (a.root/"full_rng_replay_and_refit_audit.json").write_text(json.dumps(out,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=="__main__":main()
