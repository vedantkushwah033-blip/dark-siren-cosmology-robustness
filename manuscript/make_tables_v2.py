"""Builds manuscript/tables_auto2.tex and figures/fig5_detection_vs_coverage.pdf from result files of Experiments A, B, C, D (run from repo root)."""
import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
R='usresp_darksiren/results/'; M=[]
try: fm.findfont('Liberation Sans',fallback_to_default=False); plt.rcParams['font.family']='Liberation Sans'
except Exception: pass
def mac(name,body): M.append('\\newcommand{\\%s}{%s}'%(name,body))
pct=lambda x:f'{100*x:.0f}\\%'
NF={'0.05':'5\\%','0.1':'10\\%','0.2':'20\\%'}
# C: prior-averaged (fixed sigma, f=0.3), prior [50,90]; D prior [40,100]
rows=[]
for nf in ('0.05','0.1','0.2'):
    c=json.load(open(R+f'expC/pa_nf{nf}_f0.3_fixed.json')); d=json.load(open(R+f'expD/pa_nf{nf}_f0.3_fixed.json'))
    for lab,src,arm in (('omitted',c,'omit'),('oracle',c,'oracle'),('omitted, prior [40,100]',d,'omit')):
        rows.append(f"{NF[nf]} & {lab} & "+' & '.join(f"{src[f'{arm}|{n}']['avg95']:.3f}" for n in (1,5,10,30,100))+' \\\\')
mac('tabPriorAvg','\n'.join(rows)+'\n')
ctrl=[json.load(open(R+f'expC/pa_nf{nf}_f0.0_fixed.json')) for nf in ('0.05','0.1','0.2')]
allc=[c[f'omit|{n}']['avg95'] for c in ctrl for n in (1,5,10,30,100)]
mac('priorAvgCtrlMin',f'{min(allc):.3f}'); mac('priorAvgCtrlMax',f'{max(allc):.3f}')
orc=[json.load(open(R+f'expC/pa_nf{nf}_f0.3_fixed.json'))[f'oracle|{n}']['avg95'] for nf in ('0.05','0.1','0.2') for n in (1,5,10,30,100)]
mac('priorAvgOrcMin',f'{min(orc):.3f}'); mac('priorAvgOrcMax',f'{max(orc):.3f}')
# binned oracle coverage at n>=10 (prior [40,100] and [50,90], fixed sigma, f=.3)
b=[]; 
for e in 'CD':
  for nf in ('0.05','0.1','0.2'):
    d=json.load(open(R+f'exp{e}/pa_nf{nf}_f0.3_fixed.json'))
    for n in (10,100): b+=d[f'oracle|{n}']['bin_c95']
mac('oracleBinMin',f'{min(b):.2f}'); mac('oracleBinMax',f'{max(b):.2f}')
e1=[]
for e in 'CD':
  for nf in ('0.05','0.1'):
    d=json.load(open(R+f'exp{e}/pa_nf{nf}_f0.3_fixed.json'))['oracle|1']['bin_c95']; e1+=[d[0],d[-1]]
mac('oracleEdgeOneMin',f'{min(e1):.2f}'); mac('oracleEdgeOneMax',f'{max(e1):.2f}')
# B generality
rows=[]
ps={ (x['truth'],x['nf'],x['f'],round(x['zh'],4)):x['numeric'] for x in json.load(open('usresp_darksiren/pseudotrue.json'))}
for nf in ('0.05','0.1'):
    for t,zh in ((70,0.035),(60,0.035),(80,0.035),(70,0.025)):
        if t==70 and zh==0.035: d=json.load(open(R+f'primary_nf{nf}_f0.3.json')); k='base'
        else: d=json.load(open(R+f'expB/gen_t{t}_nf{nf}_f0.3_zh{zh}.json')); k='omit'
        hd=ps[(t,float(nf),0.3,zh)]
        rows.append(f"{NF[nf]} & {t} & {zh} & "+' & '.join(f"{d[f'{k}|{n}']['cov95']:.3f}" for n in (5,10,30,100))+f" & {d[f'{k}|100']['bias']:+.2f} & {hd-t:+.2f} \\\\")
mac('tabGen','\n'.join(rows)+'\n')
gc=[json.load(open(R+f'expB/gen_t{t}_nf{nf}_f0.0_zh0.035.json'))[f'omit|{n}']['cov95'] for t in (60,80) for nf in ('0.05','0.1') for n in (5,10,30,100)]
mac('genCtrlMin',f'{min(gc):.3f}'); mac('genCtrlMax',f'{max(gc):.3f}')
# A detection
S=json.load(open(R+'expA_full/summary.json')); rows=[]
for nf in ('0.05','0.1','0.2'):
    for n in (5,10,30,100):
        o=S[f'nf{nf}|n{n}']; k=o['ks']
        rows.append(f"{NF[nf]} & {n} & {o['cov95']:.3f} & {k['power_boot']:.3f} & {k['fpr_boot']:.3f} & {k['power_oraclecal']:.3f} & {k['p_notcov_notdet_boot']:.3f} \\\\")
mac('tabDetA','\n'.join(rows)+'\n')
fp=[S[k]['ks']['fpr_boot'] for k in S]; mac('fprMin',f'{min(fp):.3f}'); mac('fprMax',f'{max(fp):.3f}')
dp=max(abs(S[k]['ks']['power_boot']-S[k]['ks']['power_oraclecal']) for k in S); mac('powGapMax',f'{dp:.3f}')
mx={nf:max(S[f'nf{nf}|n{n}']['ks']['p_notcov_notdet_boot'] for n in (5,10,30,100)) for nf in ('0.05','0.1','0.2')}
for nf,v in mx.items(): mac('jointMax'+{'0.05':'Five','0.1':'Ten','0.2':'Twenty'}[nf],f'{v:.2f}')
open('manuscript/tables_auto2.tex','w').write('\n'.join(M)+'\n')
# Figure 5
fig,ax=plt.subplots(1,3,figsize=(10,3.3),sharey=True); N=[5,10,30,100]
for a,nf in zip(ax,('0.05','0.1','0.2')):
    y=lambda f:[f(S[f'nf{nf}|n{n}']) for n in N]
    a.plot(N,y(lambda o:o['cov95']),'s-',color='#1b6ca8',label='95% interval covers truth')
    a.plot(N,y(lambda o:o['ks']['power_boot']),'o--',color='#c0392b',label='bootstrap KS detects omission')
    a.plot(N,y(lambda o:o['ks']['p_notcov_notdet_boot']),'^-',color='#222222',label='misses truth and not detected')
    a.set_xscale('log'); a.set_xticks(N); a.set_xticklabels(N); a.set_title(f'{int(float(nf)*100)}% distance noise',fontsize=10); a.set_xlabel('number of events n'); a.set_ylim(-0.02,1.02); a.grid(alpha=.25)
ax[0].set_ylabel('probability (2,000 replicates)'); h,l=ax[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=3,frameon=False,fontsize=9); fig.tight_layout(rect=(0,0.1,1,1))
fig.savefig('manuscript/figures/fig5_detection_vs_coverage.pdf'); fig.savefig('manuscript/figures/fig5_detection_vs_coverage.png',dpi=150); print('ok',len(M))
