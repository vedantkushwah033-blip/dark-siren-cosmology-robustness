import sys,json; sys.path.insert(0,'.')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from hh_model import *
from exact_n1 import intervals, G
OI={'blue':'#0072B2','verm':'#D55E00','green':'#009E73','grey':'#666666'}
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':150})
def cfix(truth,s,f,zh,arm,sps=100):
    mus=[C*z/truth for z in (0.02,0.04,zh)]; d=np.arange(max(1e-6,min(mus)-8*s),max(mus)+8*s,s/sps)
    g=true_density(d,truth,s,f,zh); mass=np.trapezoid(g,d); I=intervals(loglik(d,G,s,arm,f,zh))
    return np.trapezoid(((I[:,2]<=truth)&(truth<=I[:,3]))*g,d)/mass
# Fig 1: fixed-truth 95% coverage vs truth, fixed sigma (the sigma of 10% noise at H0=70), f=0.3, zh=0.035
T=50.5+np.arange(80)*0.5; s=0.1*C*0.03/70; res={}
for arm in ('base','oracle'): res[arm]=np.array([cfix(t,s,0.3,0.035,arm) for t in T])
json.dump({k:v.tolist() for k,v in res.items()}|{'T':T.tolist()},open('results/fig1_data.json','w'))
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot(T,res['oracle'],color=OI['blue'],lw=1.6,label='Hidden host modelled (oracle)')
ax.plot(T,res['base'],color=OI['verm'],lw=1.6,ls='--',label='Hidden host omitted')
ax.axhline(.95,color=OI['grey'],lw=.8,ls=':'); 
for a,c,ls in (('oracle',OI['blue'],':'),('base',OI['verm'],':')): ax.axhline(res[a].mean(),color=c,lw=.8,ls=ls,alpha=.8)
ax.text(50.8,.07,f"prior-average: oracle {res['oracle'].mean():.3f}, omitted {res['base'].mean():.3f}",fontsize=8)
ax.set_xlabel(r'true $H_0$ (km s$^{-1}$ Mpc$^{-1}$)'); ax.set_ylabel('exact fixed-truth 95% coverage'); ax.set_ylim(0,1.02); ax.legend(frameon=False,fontsize=8,loc='lower right')
fig.tight_layout(); fig.savefig('figures/fig1_fixed_truth_vs_prior_average.png'); fig.savefig('figures/fig1_fixed_truth_vs_prior_average.pdf'); plt.close()
# Fig 2: coverage vs n
ex=json.load(open('results/exact_multi.json'))
fig,axs=plt.subplots(2,2,figsize=(6.4,4.6),sharex=True,sharey='row')
for j,nf in enumerate((0.05,0.1)):
  mc03=json.load(open(f'results/primary_nf{nf}_f0.3.json')); val=json.load(open(f'results/val_nf{nf}_f0.3.json')); mc0=json.load(open(f'results/primary_nf{nf}_f0.json'))
  for i,(lvl,key,sek) in enumerate(((68,'cov68','se68'),(95,'cov95','se95'))):
    ax=axs[i,j]
    for arm,col,mk,ls in (('base',OI['verm'],'s','--'),('oracle',OI['blue'],'o','-')):
        ns=[1,2,3]+[5,10,30,100]; vals=[val[f'{arm}|{n}'][key] for n in (1,2,3)]+[mc03[f'{arm}|{n}'][key] for n in (5,10,30,100)]
        se=[val[f'{arm}|{n}'][sek] for n in (1,2,3)]+[mc03[f'{arm}|{n}'][sek] for n in (5,10,30,100)]
        ax.errorbar(ns,vals,yerr=1.96*np.array(se),color=col,marker=mk,ms=4,ls=ls,lw=1.2,capsize=2,label={'base':'omitted (f=0.30)','oracle':'oracle (f=0.30)'}[arm])
    ns0=[1,2,3,5,10,30,100]; v0=[ (val if n<=3 else mc0)[f'base|{n}'][key] if n<=3 else mc0[f'base|{n}'][key] for n in ns0]
    v0=[json.load(open(f'results/val_nf{nf}_f0.json'))[f'base|{n}'][key] for n in (1,2,3)]+[mc0[f'base|{n}'][key] for n in (5,10,30,100)]
    ax.plot(ns0,v0,color=OI['green'],marker='^',ms=4,lw=1.2,ls='-.',label='no hidden host (f=0)')
    ax.axhline(lvl/100,color=OI['grey'],lw=.8,ls=':'); ax.set_xscale('log'); ax.set_ylim(0,1.03)
    if i==1: ax.set_xlabel('number of events $n$')
    if j==0: ax.set_ylabel(f'{lvl}% interval coverage')
    ax.set_title(f'{int(nf*100)}% distance noise' if i==0 else '',fontsize=9)
axs[0,0].legend(frameon=False,fontsize=7,loc='lower left')
fig.text(0.01,0.005,'n=1-3: 200,000 replicates; n=5-100: 2,000 replicates. Bars: 95% Monte Carlo intervals. truth H0=70.',fontsize=6.5)
fig.tight_layout(rect=(0,.02,1,1)); fig.savefig('figures/fig2_coverage_vs_events.png'); fig.savefig('figures/fig2_coverage_vs_events.pdf'); plt.close()
print('prior-average',res['oracle'].mean(),res['base'].mean())
