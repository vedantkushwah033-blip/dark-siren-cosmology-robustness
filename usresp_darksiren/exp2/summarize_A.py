"""Summarise Experiment A (full): bootstrap-detection power, false-positive rate, joint (not covered & not detected) probability, MC SEs, and
comparison with the previous oracle-calibrated KS rule (95th percentile of KS in the f=0 replicates at the same noise and n; this uses knowledge of the truth).
usage: summarize_A.py  -> results/expA_full/summary.json"""
import json,numpy as np
NL=[5,10,30,100]; out={}
def se(p,n): return float(np.sqrt(p*(1-p)/n))
for nf in ('0.05','0.1','0.2'):
    A=np.load(f'results/expA_full/full_nf{nf}_f0.3.npz'); N=np.load(f'results/expA_full/full_nf{nf}_f0.0.npz')
    for n in NL:
        cov=A[f'cov_{n}'].astype(bool); covN=N[f'cov_{n}'].astype(bool); R=len(cov); RN=len(covN); o={}
        for st in ('ks','cvm'):
            rej=A[f'{st}_p_{n}']<0.05; rejN=N[f'{st}_p_{n}']<0.05
            thr=np.quantile(N[f'{st}_{n}'],0.95); orc=A[f'{st}_{n}']>thr
            nd=(~cov)&(~rej); nd_o=(~cov)&(~orc)
            o[st]=dict(power_boot=float(rej.mean()),power_boot_se=se(rej.mean(),R),fpr_boot=float(rejN.mean()),fpr_boot_se=se(rejN.mean(),RN),
                power_oraclecal=float(orc.mean()),power_oraclecal_se=se(orc.mean(),R),oracle_threshold=float(thr),
                p_notcov_notdet_boot=float(nd.mean()),p_notcov_notdet_boot_se=se(nd.mean(),R),p_notcov_notdet_oraclecal=float(nd_o.mean()),
                p_notdet_given_notcov_boot=float(nd.sum()/max((~cov).sum(),1)),p_cov_det=float((cov&rej).mean()))
        o['cov95']=float(cov.mean()); o['cov95_se']=se(cov.mean(),R); o['cov95_f0']=float(covN.mean()); o['cov95_f0_se']=se(covN.mean(),RN)
        out[f'nf{nf}|n{n}']=o
json.dump(out,open('results/expA_full/summary.json','w'),indent=1)
for k,o in out.items():
    b=o['ks']; print(k,'cov %.3f | KS boot power %.3f(%.3f) fpr %.3f(%.3f) | oracal power %.3f | notcov&notdet %.3f(%.3f) | CvM boot power %.3f'%(o['cov95'],b['power_boot'],b['power_boot_se'],b['fpr_boot'],b['fpr_boot_se'],b['power_oraclecal'],b['p_notcov_notdet_boot'],b['p_notcov_notdet_boot_se'],o['cvm']['power_boot']))
