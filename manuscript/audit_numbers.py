"""Independent audit of hand-typed numbers and Wilson CIs in the manuscript against raw result files. Run from repo root. Exits nonzero on any mismatch.
Wilson intervals are recomputed with scipy.stats.binomtest(...).proportion_ci(method='wilson'), not the formula used by make_tables_v2.py."""
import json,re,sys,numpy as np
from scipy.stats import binomtest
R='usresp_darksiren/results/'; bad=0; n_ok=0
def chk(name,claimed,actual,tol):
    global bad,n_ok
    ok=abs(claimed-actual)<=tol
    n_ok+=ok; bad+=(not ok)
    if not ok: print('MISMATCH',name,'claimed',claimed,'actual',actual)
J=lambda p:json.load(open(R+p))
# --- exact quadrature (n=1,2,3) used in abstract/results
ex=J('exact_multi.json'); g=lambda nf,f,arm,n:[x['c95'] for x in ex if x['nf']==nf and x['f']==f and x['arm']==arm and x['n']==n]
chk('exact n=1 5% omitted',0.69,g(0.05,0.3,'base',1)[0],0.005)
chk('exact n=2 5%',0.55,np.mean(g(0.05,0.3,'base',2)),0.006); chk('exact n=3 5%',0.46,np.mean(g(0.05,0.3,'base',3)),0.006)
chk('10% n=1 omitted',0.994,g(0.1,0.3,'base',1)[0],0.0006)
# --- primary MC
P5=J('primary_nf0.05_f0.3.json'); P10=J('primary_nf0.1_f0.3.json')
for n,v in zip((5,10,30,100),(0.34,0.14,0.005,0.000)): chk(f'primary 5% n={n}',v,P5[f'base|{n}']['cov95'],0.006)
chk('bias 5% n=100',4.4,P5['base|100']['bias'],0.05); chk('bias 10% n=100',4.2,P10['base|100']['bias'],0.05)
chk('width 5%',1.5,P5['base|100']['w95'],0.05); chk('width 10%',3.1,P10['base|100']['w95'],0.05)
orc=[P[f'oracle|{n}']['cov95'] for P in (P5,P10) for n in (5,10,30,100)]; chk('oracle min',0.941,min(orc),0.0006); chk('oracle max',0.958,max(orc),0.0006)
# --- statdev: collapse, remedies
S5=J('statdev_nf0.05_f0.3.json'); S10=J('statdev_nf0.1_f0.3.json'); A=J('asymptotic_coverage.json')
chk('sim 10% n=30',0.199,S10['post|30']['c95'],0.0006); chk('formula 10% n=30',0.230,A['0.1_0.3']['cov95']['30'],0.0006)
gaps=[abs(S[f'post|{n}']['c95']-A[k]['cov95'][str(n)]) for S,k in ((S5,'0.05_0.3'),(S10,'0.1_0.3')) for n in (5,10,30,100)]; chk('max collapse gap',0.031,max(gaps),0.0006)
chk('H† coverage std 5%',0.71,S5['post|100']['p95'],0.005); chk('H† coverage std 10%',0.88,S10['post|100']['p95'],0.005)
for S in (S5,S10):
    for k in ('sand','temp'): chk('H† cov '+k,0.945,S[f'{k}|100']['p95'],0.003)
tc=[S[f'{k}|100']['c95'] for S in (S5,S10) for k in ('post','sand','temp')]; chk('true cov max remedies',0.013,max(tc),0.0006)
# --- Experiment B typed numbers
b=lambda t,nf,zh,n,key='cov95':J(f'expB/gen_t{t}_nf{nf}_f0.3_zh{zh}.json')[f'omit|{n}'][key]
for n,v in zip((5,10,30,100),(0.561,0.385,0.076,0.001)): chk(f'B zh.025 5% n={n}',v,b(70,0.05,0.025,n),0.0006)
chk('B zh.025 10% n=100',0.140,b(70,0.1,0.025,100),0.0006)
for t,v in ((60,3.8),(80,5.07)): chk(f'B bias {t}',v,b(t,0.05,0.035,100,'bias'),0.01)
chk('B bias zh.025',-3.1,b(70,0.05,0.025,100,'bias'),0.05)
ctrl=[J(f'expB/gen_t{t}_nf{nf}_f0.0_zh0.035.json')[f'omit|{n}']['cov95'] for t in (60,80) for nf in (0.05,0.1) for n in (5,10,30,100)]
chk('B ctrl min',0.936,min(ctrl),0.0006); chk('B ctrl max',0.963,max(ctrl),0.0006)
# --- Experiments C, D typed numbers
c=lambda e,nf,f,sm,a,n:J(f'exp{e}/pa_nf{nf}_f{f}_{sm}.json')[f'{a}|{n}']['avg95']
chk('C5 n=1',0.751,c('C',0.05,0.3,'fixed','omit',1),0.0006); chk('C5 n=100',0.005,c('C',0.05,0.3,'fixed','omit',100),0.0006)
chk('C10 n=100',0.054,c('C',0.1,0.3,'fixed','omit',100),0.0006)
for n,v in zip((1,5,10),(0.949,0.938,0.928)): chk(f'C20 n={n}',v,c('C',0.2,0.3,'fixed','omit',n),0.0006)
chk('C20 n=100',0.819,c('C',0.2,0.3,'fixed','omit',100),0.0006); chk('D5 n=1',0.821,c('D',0.05,0.3,'fixed','omit',1),0.0006)
chk('D5 n=100',0.005,c('D',0.05,0.3,'fixed','omit',100),0.0006); chk('D10 n=100',0.077,c('D',0.1,0.3,'fixed','omit',100),0.0006)
tied=[c(e,0.2,0.3,'tied','omit',n) for e in 'CD' for n in (1,5,10,30,100)]; chk('tied min',0.948,min(tied),0.0006); chk('tied max',0.957,max(tied),0.0006)
chk('C oracle n=1 5%',0.954,c('C',0.05,0.3,'fixed','oracle',1),0.0006)
# --- Experiment A: recompute everything from raw npz independently
def counts(prefix,nf,n):
    A_=np.load(R+f'{prefix}_nf{nf}_f0.3.npz'); N_=np.load(R+f'{prefix}_nf{nf}_f0.0.npz')
    cov=A_[f'cov_{n}'].astype(bool); rej=A_[f'ks_p_{n}']<0.05; rejN=N_[f'ks_p_{n}']<0.05
    cm=A_[f'cvm_p_{n}']<0.05
    return dict(R=len(cov),cov=int(cov.sum()),joint=int(((~cov)&(~rej)).sum()),pow=int(rej.sum()),fp=int(rejN.sum()),RN=len(rejN),cvm=int(cm.sum()))
tex=open('manuscript/tables_auto2.tex').read(); blk=tex[tex.index('\\newcommand{\\tabDetA}'):]; rows=[r for r in blk.split('\n')[:14] if '&' in r]
rep={}
for r in rows:
    f=[x.strip().rstrip('\\').strip() for x in r.replace('\\newcommand{\\tabDetA}{','').split('&')]
    nf={'5\\%':'0.05','10\\%':'0.1','20\\%':'0.2'}[f[0]]; n=int(f[1]); k=counts('expA_full/full',nf,n)
    m=re.search(r'(\d+) \(([\d.]+)\) \[([\d.]+), ([\d.]+)\]',f[6]); cnt=int(m.group(1)); lo,hi=float(m.group(3)),float(m.group(4))
    chk(f'joint count {nf} {n}',cnt,k['joint'],0)
    ci=binomtest(k['joint'],k['R']).proportion_ci(confidence_level=0.95,method='wilson'); chk(f'wilson lo {nf} {n}',lo,ci.low,0.0006); chk(f'wilson hi {nf} {n}',hi,ci.high,0.0006)
    m2=re.search(r'([\d.]+) \[([\d.]+), ([\d.]+)\]',f[3]); ci2=binomtest(k['pow'],k['R']).proportion_ci(confidence_level=0.95,method='wilson')
    chk(f'power {nf} {n}',float(m2.group(1)),k['pow']/k['R'],0.0006); chk('power lo',float(m2.group(2)),ci2.low,0.0006); chk('power hi',float(m2.group(3)),ci2.high,0.0006)
    chk(f'fpr {nf} {n}',float(f[4]),k['fp']/k['RN'],0.0006)
    if nf!='0.2':
        kr=counts('expA_rep/rep',nf,n); rep[(nf,n)]=kr; chk(f'replicate joint {nf} {n}',float(f[7]),kr['joint']/kr['R'],0.0006)
chk('abstract: 32% joint',0.32,counts('expA_full/full','0.05',10)['joint']/2000,0.0006); chk('abstract: about half power',0.55,counts('expA_full/full','0.05',10)['pow']/2000,0.003)
chk("text: 17% coverage",0.17,counts('expA_full/full','0.05',10)['cov']/2000,0.005); chk('text: 37% n=5',0.37,counts('expA_full/full','0.05',5)['joint']/2000,0.005)
dj=max(abs(rep[k]['joint']/2000-counts('expA_full/full',*k)['joint']/2000) for k in rep); chk('rep joint gap',0.025,dj,0.0006)
dp=max(abs(rep[k]['pow']/2000-counts('expA_full/full',*k)['pow']/2000) for k in rep); chk('rep power gap',0.017,dp,0.0006)
fr=[rep[k]['fp']/rep[k]['RN'] for k in rep]; chk('rep fpr min',0.044,min(fr),0.0006); chk('rep fpr max',0.055,max(fr),0.0006)
cv=max(counts('expA_full/full',nf,n)['cvm']/2000-counts('expA_full/full',nf,n)['pow']/2000 for nf in ('0.05','0.1','0.2') for n in (5,10,30,100)); chk('CvM minus KS max ("about 0.06")',0.06,cv,0.01)
print('checks passed',n_ok,'failed',bad); sys.exit(1 if bad else 0)
