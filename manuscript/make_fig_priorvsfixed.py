"""Figure: fixed-truth versus prior-averaged 95% coverage against event count (omitted host f=0.30, and oracle). Reads existing result files only (no new simulation).
Fixed truth H0=70: n=1 exact (exact_multi.json, largest quadrature), n>=5 Experiment A (2,000 replicates). Prior-averaged: Experiments C (prior [50,90]) and D ([40,100]), sigma fixed at its H0=70 value. Run from repo root."""
import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':8,'font.family':'Liberation Sans','axes.spines.top':False,'axes.spines.right':False})
R='usresp_darksiren/results/'; NS=[1,5,10,30,100]
ex=json.load(open(R+'exact_multi.json'))
def fixed(nf):
    A=json.load(open(R+f'expA_full/full_nf{nf}_f0.3.json')); y=[]
    for n in NS:
        if n==1:
            c=[e for e in ex if e['nf']==float(nf) and e['f']==0.3 and e['arm']=='base' and e['n']==1]
            y.append(max(c,key=lambda e:e['nd'])['c95'] if c else np.nan)
        else: y.append(A[str(n)]['cov95'])
    return y
def pa(exp,nf,arm,f='0.3'):
    j=json.load(open(R+f'exp{exp}/pa_nf{nf}_f{f}_fixed.json')); return [j[f'{arm}|{n}']['avg95'] for n in NS]
fig,axs=plt.subplots(1,3,figsize=(7.2,2.7),sharey=True)
for ax,nf in zip(axs,('0.05','0.1','0.2')):
    ax.plot(NS,fixed(nf),color='#D55E00',marker='s',ms=4,lw=1.5,label='omitted: fixed truth ($H_0=70$)')
    ax.plot(NS,pa('C',nf,'omit'),color='#CC79A7',marker='D',ms=3.5,lw=1.3,ls='--',label='omitted: prior-averaged, prior [50,90]')
    ax.plot(NS,pa('D',nf,'omit'),color='#E69F00',marker='^',ms=3.5,lw=1.3,ls='-.',label='omitted: prior-averaged, prior [40,100]')
    ax.plot(NS,pa('C',nf,'oracle'),color='#0072B2',marker='o',ms=3.5,lw=1.3,label='oracle: prior-averaged')
    ax.axhline(.95,color='#666666',lw=.8,ls=':'); ax.set_xscale('log'); ax.set_xticks(NS); ax.set_xticklabels(NS); ax.set_ylim(0,1.03)
    ax.set_title(f'{int(float(nf)*100)}% distance noise',fontsize=8.5); ax.set_xlabel('number of events $n$')
axs[0].set_ylabel('95% interval coverage of the true $H_0$')
h,l=axs[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=2,frameon=False,fontsize=7.5,bbox_to_anchor=(0.5,-0.005))
fig.tight_layout(rect=(0,0.14,1,1)); fig.savefig('manuscript/figures/fig6_prior_averaged_vs_fixed_truth.pdf'); fig.savefig('/tmp/figs/fig6.png',dpi=90)
print({nf:(fixed(nf),pa('C',nf,'omit')) for nf in ('0.05','0.1','0.2')})
