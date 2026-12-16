"""Builds manuscript tables (tables_auto.tex) and Figures 3-4 from result files in usresp_darksiren/results.
Surface-archive rows are read from the verified archive CSV (path in ARCHIVE_SURFACE)."""
import json,sys,collections,numpy as np,pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R='usresp_darksiren/results/'; ARCHIVE_SURFACE=sys.argv[1] if len(sys.argv)>1 else 'per_run.csv'
OI={'blue':'#0072B2','verm':'#D55E00','green':'#009E73','purple':'#CC79A7','grey':'#555555'}
plt.rcParams.update({'font.size':9,'font.family':'Liberation Sans','axes.spines.top':False,'axes.spines.right':False})
NL=[5,10,30,100]; out=[]
def row(*c): return ' & '.join(str(x) for x in c)+r' \\'
# ---- exact n=1, equal-cell averages and 200-replicate simulation (from verified archive)
ex=json.load(open('usresp_darksiren/exact_n1_200.json')); E={(x['truth'],x['nf'],x['f'],x['zh'],x['arm']):(x['c68'],x['c95']) for x in ex}
pr=pd.read_csv(ARCHIVE_SURFACE); am={'base_weights':'base','hidden_host_modelled':'oracle'}
pr=pr[pr.inference_arm.isin(am)].copy(); pr['arm']=pr.inference_arm.map(am)
cell=pr.groupby(['true_H0','noise_fraction','hidden_fraction','hidden_redshift','arm'])[['covered_68','covered_95']].mean().reset_index()
lines=[]
for f in (0,0.15,0.3,0.45):
    ev={a:np.mean([v for k,v in E.items() if k[2]==f and k[4]==a],axis=0) for a in ('base','oracle')}
    sv={a:cell[(cell.hidden_fraction==f)&(cell.arm==a)][['covered_68','covered_95']].mean().values for a in ('base','oracle')}
    lines.append(row(f"{f:.2f}",f"{ev['base'][0]:.3f} / {ev['base'][1]:.3f}",f"{sv['base'][0]:.3f} / {sv['base'][1]:.3f}",f"{ev['oracle'][0]:.3f} / {ev['oracle'][1]:.3f}",f"{sv['oracle'][0]:.3f} / {sv['oracle'][1]:.3f}"))
out.append(r'\newcommand{\tabExactOne}{'+'\n'.join(lines)+'}')
# z-scores sim vs exact (base+oracle arms only, 216 cell-arms)
z=[]
for _,r in cell.iterrows():
    k=(r.true_H0,r.noise_fraction,r.hidden_fraction,r.hidden_redshift,r.arm); e68,e95=E[(int(k[0]),k[1],k[2],k[3],k[4])]
    z.append(((r.covered_68-e68)/np.sqrt(e68*(1-e68)/200),(r.covered_95-e95)/np.sqrt(max(e95*(1-e95),1e-4)/200)))
z=np.array(z); out.append(r'\newcommand{\zsdSixtyEight}{%.2f}\newcommand{\zsdNinetyFive}{%.2f}\newcommand{\nzOver}{%d}\newcommand{\ncellarm}{%d}'%(z[:,0].std(),z[:,1].std(),int((abs(z)>3).sum()),len(z)*2))
b=[(k,v) for k,v in E.items() if k[4]=='base']
out.append(r'\newcommand{\minBaseSixtyEight}{%.3f}\newcommand{\minBaseNinetyFive}{%.3f}\newcommand{\minOracleNinetyFive}{%.3f}\newcommand{\maxOracleNinetyFive}{%.3f}'%(min(v[0] for k,v in b),min(v[1] for k,v in b),min(v[1] for k,v in E.items() if k[4]=='oracle'),max(v[1] for k,v in E.items() if k[4]=='oracle')))
# ---- Figure 3: n=1 exact 95% coverage per cell
fig,axs=plt.subplots(1,3,figsize=(6.6,2.7),sharey=True); rng=np.random.default_rng(0)
for ax,nf in zip(axs,(0.05,0.1,0.2)):
    for arm,c,mk,dx in (('base',OI['verm'],'s',-0.012),('oracle',OI['blue'],'o',0.012)):
        for f in (0,.15,.3,.45):
            ys=[v[1] for k,v in E.items() if k[1]==nf and k[2]==f and k[4]==arm]
            ax.plot(f+dx+rng.uniform(-.006,.006,len(ys)),ys,mk,color=c,ms=3,alpha=.7,mfc='none',label=('Hidden host omitted' if arm=='base' else 'Hidden host modelled (oracle)') if f==0 else None)
    ax.axhline(.95,color='k',lw=.6); ax.set_title(f'{int(nf*100)}% noise',fontsize=9); ax.set_xlabel('hidden fraction $f$'); ax.set_xticks([0,.15,.3,.45])
axs[0].set_ylabel('exact 95% coverage, one event'); axs[0].set_ylim(.5,1.01)
h,l=axs[0].get_legend_handles_labels(); fig.legend(h[:2],l[:2],loc='lower center',ncol=2,frameon=False,fontsize=8)
fig.tight_layout(rect=(0,.08,1,1)); fig.savefig('manuscript/figures/fig3_exact_one_event_cells.pdf'); plt.close()
# ---- Figure 4: remedies / free-f coverage vs n (true H0)
asy=json.load(open(R+'asymptotic_coverage.json'))
fig,axs=plt.subplots(1,2,figsize=(6.6,3.3),sharey=True)
for ax,nf in zip(axs,(0.05,0.1)):
    s=json.load(open(R+f'statdev_nf{nf}_f0.3.json')); ff=json.load(open(R+f'freef_nf{nf}_f0.3.json'))
    ser=[('Omitted: standard posterior',[s[f'post|{n}']['c95'] for n in NL],OI['verm'],'s','--'),('Omitted: sandwich interval',[s[f'sand|{n}']['c95'] for n in NL],OI['purple'],'v',':'),
         ('Omitted: tempered posterior',[s[f'temp|{n}']['c95'] for n in NL],OI['grey'],'x','-.'),('Free $f$, host location known',[ff[f'pt|{n}']['c95'] for n in NL],OI['green'],'^','-'),
         ('Free $f$, volume-uniform missing part',[ff[f'vol|{n}']['c95'] for n in NL],OI['blue'],'o','-')]
    for lab,v,c,m,ls in ser: ax.plot(NL,v,color=c,marker=m,ms=4,lw=1.2,ls=ls,label=lab)
    ax.plot(NL,[asy[f'{nf}_0.3']['cov95'][str(n)] for n in NL],color='k',lw=.9,ls=(0,(1,3)),label='Asymptotic formula (omitted)')
    ax.axhline(.95,color='k',lw=.5); ax.set_xscale('log'); ax.set_ylim(0,1.03); ax.set_xticks(NL); ax.set_xticklabels(NL); ax.set_title(f'{int(nf*100)}% noise, $f=0.30$',fontsize=9); ax.set_xlabel('number of events $n$')
axs[0].set_ylabel('95% coverage of the true $H_0$')
h,l=axs[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=3,frameon=False,fontsize=7.5)
fig.tight_layout(rect=(0,.17,1,1)); fig.savefig('manuscript/figures/fig4_remedies_free_f.pdf'); plt.close()
# ---- multi-event table (95% coverage)
ex23=json.load(open(R+'exact_multi.json'))
def ex_val(nf,f,arm,n): return [r for r in ex23 if r['nf']==nf and r['f']==f and r['arm']==arm and r['n']==n][-1]['c95']
lines=[]
for nf in (0.05,0.1):
    for f,arm,lab in ((0.3,'base','omitted, $f=0.30$'),(0.3,'oracle','oracle, $f=0.30$'),(0.0,'base','omitted, $f=0$')):
        p=json.load(open(R+f'primary_nf{nf}_f{"0" if f==0 else f}.json'))
        vals=[ex_val(nf,f,arm,n) for n in (1,2,3)]+[p[f'{arm}|{n}']['cov95'] for n in NL]
        lines.append(row(f'{int(nf*100)}\\%',lab,*[f'{v:.3f}' for v in vals]))
out.append(r'\newcommand{\tabMulti}{'+'\n'.join(lines)+'}')
# ---- pseudo-true table
ps=json.load(open(R.replace('results/','')+'pseudotrue.json')); lines=[]
for nf in (0.05,0.1,0.2):
    for zh in (0.025,0.035,0.03):
        x=[q for q in ps if q['truth']==70 and q['nf']==nf and q['f']==0.3 and q['zh']==zh][0]
        lines.append(row(f'{int(nf*100)}\\%',f'{zh:.3f}','--' if zh==0.03 else f"{x['closed']:.2f}",f"{x['numeric']:.2f}"))
out.append(r'\newcommand{\tabPseudo}{'+'\n'.join(lines)+'}')
# ---- collapse table
lines=[]
for nf in (0.05,0.1):
    s=json.load(open(R+f'statdev_nf{nf}_f0.3.json')); a=asy[f'{nf}_0.3']
    for n in NL: lines.append(row(f'{int(nf*100)}\\%',n,f"{a['tau'][str(n)]:.2f}",f"{s[f'post|{n}']['c95']:.3f}",f"{a['cov95'][str(n)]:.3f}",f"{s[f'post|{n}']['c68']:.3f}",f"{a['cov68'][str(n)]:.3f}"))
out.append(r'\newcommand{\tabCollapse}{'+'\n'.join(lines)+'}')
out.append(r'\newcommand{\collI}{%.4f}\newcommand{\collJ}{%.4f}\newcommand{\collr}{%.2f}\newcommand{\collIb}{%.4f}\newcommand{\collJb}{%.4f}\newcommand{\collrb}{%.2f}'%(asy['0.05_0.3']['I'],asy['0.05_0.3']['J'],asy['0.05_0.3']['r'],asy['0.1_0.3']['I'],asy['0.1_0.3']['J'],asy['0.1_0.3']['r']))
# ---- remedies table
lines=[]
for nf in (0.05,0.1):
    s=json.load(open(R+f'statdev_nf{nf}_f0.3.json'))
    for k,lab in (('post','Standard'),('sand','Sandwich'),('temp','Tempered')):
        lines.append(row(f'{int(nf*100)}\\%',lab,*[f"{s[f'{k}|{n}']['c95']:.3f}" for n in (10,30,100)],f"{s[f'{k}|100']['p95']:.3f}",f"{s[f'{k}|100']['w95']:.2f}"))
out.append(r'\newcommand{\tabRemedies}{'+'\n'.join(lines)+'}')
lines=[]
for nf in (0.05,0.1):
    s=json.load(open(R+f'statdev_nf{nf}_f0.0.json'))
    for k,lab in (('post','Standard'),('sand','Sandwich'),('temp','Tempered')): lines.append(row(f'{int(nf*100)}\\%',lab,*[f"{s[f'{k}|{n}']['c95']:.3f}" for n in NL]))
out.append(r'\newcommand{\tabRemediesNull}{'+'\n'.join(lines)+'}')
# ---- free f
lines=[]
for f in (0.3,0.0):
    for nf in (0.05,0.1):
        d=json.load(open(R+f'freef_nf{nf}_f{f}.json'))
        for v,lab in (('pt','point host, location known'),('vol','volume-uniform')): lines.append(row(f'{f:.2f}',f'{int(nf*100)}\\%',lab,*[f"{d[f'{v}|{n}']['c95']:.3f}" for n in NL]))
out.append(r'\newcommand{\tabFreeF}{'+'\n'.join(lines)+'}')
# ---- detectability
lines=[]
for nf in (0.05,0.1):
    k0=np.load(R+f'statdev_ks_nf{nf}_f0.0.npz'); k1=np.load(R+f'statdev_ks_nf{nf}_f0.3.npz'); s=json.load(open(R+f'statdev_nf{nf}_f0.3.json'))
    lines.append(row(f'{int(nf*100)}\\%','power',*[f"{float(np.mean(k1[str(n)]>np.quantile(k0[str(n)],.95))):.2f}" for n in NL]))
    lines.append(row(f'{int(nf*100)}\\%','95\\% coverage',*[f"{s[f'post|{n}']['c95']:.2f}" for n in NL]))
out.append(r'\newcommand{\tabDetect}{'+'\n'.join(lines)+'}')
# ---- identity table
idj=json.load(open(R.replace('results/','')+'identity.json')) if False else json.load(open('usresp_darksiren/identity.json'))
lines=[]
for nf in ('0.05','0.1','0.2'):
    o=idj[f'{nf}_0.3_oracle']; b=idj[f'{nf}_0.3_base']
    lines.append(row(f'{int(float(nf)*100)}\\%',f"{o['marg68']:.3f} / {o['marg95']:.3f}",f"{b['marg68']:.3f} / {b['marg95']:.3f}",f"{o['min95']:.3f} -- {o['max95']:.3f}"))
out.append(r'\newcommand{\tabIdentity}{'+'\n'.join(lines)+'}')
f1=json.load(open(R+'fig1_data.json')); T=np.array(f1['T']); o=np.array(f1['oracle']); bb=np.array(f1['base']); inn=(T>=55)&(T<=85)
out.append(r'\newcommand{\oracleMargFig}{%.3f}\newcommand{\baseMargFig}{%.3f}\newcommand{\oracleMinInterior}{%.2f}\newcommand{\oracleMaxInterior}{%.3f}\newcommand{\oracleMinAll}{%.4f}'%(o.mean(),bb.mean(),o[inn].min(),o[inn].max(),o.min()))
open('manuscript/tables_auto.tex','w').write('\n'.join(out)+'\n'); print('ok',len(out))
