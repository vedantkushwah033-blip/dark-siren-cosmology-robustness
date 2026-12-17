"""Layout-corrected redraw of the coverage-versus-events figure (same data as usresp_darksiren/figures.py Fig. 2; legend moved below the panels, in-figure footnote removed). Run from repo root."""
import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OI={'blue':'#0072B2','verm':'#D55E00','green':'#009E73','grey':'#666666'}
plt.rcParams.update({'font.size':8,'font.family':'Liberation Sans','axes.spines.top':False,'axes.spines.right':False})
R='usresp_darksiren/results/'
fig,axs=plt.subplots(2,2,figsize=(6.4,4.9),sharex=True,sharey='row')
for j,nf in enumerate((0.05,0.1)):
  mc03=json.load(open(R+f'primary_nf{nf}_f0.3.json')); val=json.load(open(R+f'val_nf{nf}_f0.3.json')); mc0=json.load(open(R+f'primary_nf{nf}_f0.json')); val0=json.load(open(R+f'val_nf{nf}_f0.json'))
  for i,(lvl,key,sek) in enumerate(((68,'cov68','se68'),(95,'cov95','se95'))):
    ax=axs[i,j]
    for arm,col,mk,ls,lab in (('base',OI['verm'],'s','--','Hidden host omitted ($f=0.30$)'),('oracle',OI['blue'],'o','-','Hidden host modelled (oracle, $f=0.30$)')):
        ns=[1,2,3,5,10,30,100]; vals=[val[f'{arm}|{n}'][key] for n in (1,2,3)]+[mc03[f'{arm}|{n}'][key] for n in (5,10,30,100)]
        se=[val[f'{arm}|{n}'][sek] for n in (1,2,3)]+[mc03[f'{arm}|{n}'][sek] for n in (5,10,30,100)]
        ax.errorbar(ns,vals,yerr=1.96*np.array(se),color=col,marker=mk,ms=4,ls=ls,lw=1.2,capsize=2,label=lab)
    v0=[val0[f'base|{n}'][key] for n in (1,2,3)]+[mc0[f'base|{n}'][key] for n in (5,10,30,100)]
    ax.plot(ns,v0,color=OI['green'],marker='^',ms=4,lw=1.2,ls='-.',label='No hidden host ($f=0$)')
    ax.axhline(lvl/100,color=OI['grey'],lw=.8,ls=':'); ax.set_xscale('log'); ax.set_ylim(0,1.03)
    ax.set_xticks([1,2,3,5,10,30,100]); ax.set_xticklabels([1,2,3,5,10,30,100])
    if i==1: ax.set_xlabel('number of events $n$')
    if j==0: ax.set_ylabel(f'coverage of nominal {lvl}% interval')
    if i==0: ax.set_title(f'{int(nf*100)}% distance noise',fontsize=9)
h,l=axs[0,0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=3,frameon=False,fontsize=7.5)
fig.tight_layout(rect=(0,0.06,1,1)); fig.savefig('manuscript/figures/fig2_coverage_vs_events.pdf'); fig.savefig('/tmp/figs/fig2new.png',dpi=90)
