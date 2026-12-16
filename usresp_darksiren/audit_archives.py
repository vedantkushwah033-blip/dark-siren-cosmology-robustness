"""Audit of archived raw CSVs (read-only). usage: audit_archives.py DIR KIND   (KIND = ps | as)
1) row counts / uniqueness; 2) recompute summary.csv from per_run.csv; 3) recompute posterior summaries for a random row sample with the independent model."""
import sys,json; sys.path.insert(0,'/tmp/claude-0/-home-claude/528af2a1-7524-573b-9ff1-dd2b97925754/scratchpad/wt/usresp_darksiren')
import numpy as np, pandas as pd
from hh_model import *
d,kind=sys.argv[1],sys.argv[2]
pr=pd.read_csv(f'{d}/per_run.csv'); su=pd.read_csv(f'{d}/summary.csv')
fcol='hidden_fraction' if kind in('ps','sf') else 'true_hidden_fraction'; zcol='hidden_redshift' if kind in('ps','sf') else 'true_hidden_redshift'
keys=['true_H0','noise_fraction',fcol,zcol]+(['prior_min','prior_max'] if kind=='ps' else [])+['inference_arm']
print('per_run rows',len(pr),'arms',sorted(pr.inference_arm.unique()))
g=pr.groupby(keys).agg(replicates=('replicate','size'),mean_error=('median_error','mean'),rmse_error=('median_error',lambda x:np.sqrt((x**2).mean())),coverage_68=('covered_68','mean'),coverage_95=('covered_95','mean'),mean_width_68=('width_68','mean'),mean_width_95=('width_95','mean')).reset_index()
m=g.merge(su,on=keys,suffixes=('_re','_arch')); print('summary rows archived',len(su),'recomputed',len(g),'matched',len(m))
for c in ['replicates','mean_error','rmse_error','coverage_68','coverage_95','mean_width_68','mean_width_95']: print(' max abs diff',c,float(np.abs(m[c+'_re']-m[c+'_arch']).max()))
# observation-level consistency: sigma, distances
sig=sigma_of(pr.true_H0,pr.noise_fraction); print('max |sigma - expected|',float(np.abs(pr.sigma_mpc-sig).max()),' min observed distance',float(pr.observed_distance_mpc.min()))
print('unique observations (cell,replicate):',len(pr.drop_duplicates(['true_H0','noise_fraction',fcol,zcol,'replicate']+(['prior_min','prior_max'] if kind=='ps' else []))))
# posterior recomputation on a sample
rng=np.random.default_rng(5); idx=rng.choice(len(pr),3000,replace=False); G=np.linspace(25,125,4001); mx=dict(med=0,l68=0,u68=0,l95=0,u95=0,cov=0)
armv={'base_weights':[.7,.3],'reversed_weights':[.3,.7],'equal_weights':[.5,.5],'base_omitted':[.7,.3]}
bad=0
for i in idx:
    r=pr.iloc[i]; arm=r.inference_arm; f=r[fcol]; zh=r[zcol]; s=r.sigma_mpc
    lo,hi=(r.prior_min,r.prior_max) if kind=='ps' else (50.0,90.0)
    if arm in ('hidden_host_modelled','oracle_hidden'): a='oracle'
    elif arm in armv: a={'base_weights':'base','reversed_weights':'reversed','equal_weights':'equal','base_omitted':'base'}[arm]
    elif arm.startswith('assumed_f'):
        a='oracle'; f=float(arm.split('_f')[1].split('_')[0]); zh=float(arm.split('_z')[1])
    else: bad+=1; continue
    M=(G>=lo)&(G<=hi); Gm=G[M]; ll=loglik([r.observed_distance_mpc],Gm,s,a,f,zh)[0]; p=np.exp(ll-ll.max())
    cdf=np.concatenate([[0],np.cumsum((p[1:]+p[:-1])*np.diff(Gm)/2)]); cdf/=cdf[-1]; q=np.interp([.5,.16,.84,.025,.975],cdf,Gm)
    for k,v,a_ in zip(['med','l68','u68','l95','u95'],q,[r.posterior_median,r.lower_68,r.upper_68,r.lower_95,r.upper_95]): mx[k]=max(mx[k],abs(v-a_))
    mx['cov']=max(mx['cov'],abs(int(q[3]<=r.true_H0<=q[4])-int(r.covered_95)),abs(int(q[1]<=r.true_H0<=q[2])-int(r.covered_68)))
print('sample 3000 rows: max abs diff vs independent posterior (Mpc/km/s/Mpc):',{k:float(v) for k,v in mx.items()},'rows with unhandled arm',bad)
