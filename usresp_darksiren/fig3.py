import json,numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OI={'blue':'#0072B2','verm':'#D55E00','green':'#009E73','purple':'#CC79A7','grey':'#666666'}
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
NL=[5,10,30,100]; asy=json.load(open('results/asymptotic_coverage.json'))
fig,axs=plt.subplots(1,2,figsize=(6.6,3.1),sharey=True)
for ax,nf in zip(axs,(0.05,0.1)):
    s=json.load(open(f'results/statdev_nf{nf}_f0.3.json')); ff=json.load(open(f'results/freef_nf{nf}_f0.3.json')); pr=json.load(open(f'results/primary_nf{nf}_f0.3.json'))
    ser=[('Omitted host, standard posterior',[s[f'post|{n}']['c95'] for n in NL],OI['verm'],'s','--'),
         ('Sandwich interval',[s[f'sand|{n}']['c95'] for n in NL],OI['purple'],'v',':'),
         ('Tempered posterior',[s[f'temp|{n}']['c95'] for n in NL],OI['grey'],'x','-.'),
         ('Free f, host location known',[ff[f'pt|{n}']['c95'] for n in NL],OI['green'],'^','-'),
         ('Free f, volume-uniform missing part',[ff[f'vol|{n}']['c95'] for n in NL],OI['blue'],'o','-')]
    for lab,v,c,m,ls in ser: ax.plot(NL,v,color=c,marker=m,ms=4,lw=1.2,ls=ls,label=lab)
    ax.plot(NL,[asy[f'{nf}_0.3']['cov95'][str(n)] for n in NL],color='k',lw=.8,ls=(0,(1,3)),label='Asymptotic formula (omitted)')
    ax.axhline(.95,color='k',lw=.5); ax.set_xscale('log'); ax.set_ylim(0,1.03); ax.set_title(f'{int(nf*100)}% distance noise, f=0.30',fontsize=9); ax.set_xlabel('number of events $n$')
axs[0].set_ylabel('95% coverage of the true $H_0$'); axs[0].legend(frameon=False,fontsize=6.5,loc='lower left')
fig.text(0.01,0.005,'2,000 replicates per point (se <= 0.011). Truth H0=70, hidden host z=0.035.',fontsize=6.5)
fig.tight_layout(rect=(0,.03,1,1)); fig.savefig('figures/fig3_remedies_coverage.png',dpi=150); fig.savefig('figures/fig3_remedies_coverage.pdf')
