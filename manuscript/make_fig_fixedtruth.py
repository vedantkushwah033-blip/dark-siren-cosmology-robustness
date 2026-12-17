"""Layout-corrected redraw of the exact fixed-truth coverage figure from usresp_darksiren/results/fig1_data.json (same data as the original; legend no longer overlaps the annotation). Run from repo root."""
import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OI={'blue':'#0072B2','verm':'#D55E00','grey':'#666666'}
plt.rcParams.update({'font.size':9,'font.family':'Liberation Sans','axes.spines.top':False,'axes.spines.right':False})
d=json.load(open('usresp_darksiren/results/fig1_data.json')); T=np.array(d['T'])
fig,ax=plt.subplots(figsize=(5.4,3.5))
ax.plot(T,d['oracle'],color=OI['blue'],lw=1.6,label='Hidden host modelled (oracle)')
ax.plot(T,d['base'],color=OI['verm'],lw=1.6,ls='--',label='Hidden host omitted')
ax.axhline(.95,color=OI['grey'],lw=.8,ls=':')
for a,c in (('oracle',OI['blue']),('base',OI['verm'])): ax.axhline(np.mean(d[a]),color=c,lw=.8,ls=':',alpha=.8)
ax.set_xlabel(r'true $H_0$ (km s$^{-1}$ Mpc$^{-1}$)'); ax.set_ylabel('exact fixed-truth 95% coverage'); ax.set_ylim(0,1.02)
ax.legend(frameon=False,fontsize=8,loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=2)
ax.text(52,.08,f"prior averages (dotted): oracle {np.mean(d['oracle']):.3f}, omitted {np.mean(d['base']):.3f}",fontsize=8)
fig.tight_layout(); fig.savefig('manuscript/figures/fig1_fixed_truth_vs_prior_average.pdf'); fig.savefig('/tmp/figs/fixed_new.png',dpi=90)
