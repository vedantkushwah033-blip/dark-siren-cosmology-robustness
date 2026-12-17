"""Independent reproduction runner (new file). Reads PARAMETERS and SEEDS from the original result files' _meta (provenance), re-runs with indep.py, compares with the original.
usage: python3 -I repro_indep/repro_run.py {B|C|D|A} [cell-substring ...]   (run from usresp_darksiren/; originals are only read)"""
import sys,os,json,glob,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, indep as I
RES='results'; OUT='results/repro_indep'
def run_B(m):
    truth,nf,f,zh,reps,seed=m['truth'],m['nf'],m['f'],m['zh'],m['reps'],m['seed']; s=I.sigma_for(truth,nf); rng=np.random.default_rng(seed); G=I.post_grid(50.,90.)
    D=I.draw_events(rng,(reps,100),truth,s,f,zh); NL=[1,2,3,5,10,30,100]
    acc={(a,n):dict(c68=[],c95=[],w=[],err=[]) for a in('omit','oracle') for n in NL}
    for r in range(reps):
        Lom=np.cumsum(I.loglik_omitted(D[r],G,s),axis=0); Lor=np.cumsum(I.loglik_oracle(D[r],G,s,f,zh),axis=0)
        for n in NL:
            for a,L in (('omit',Lom),('oracle',Lor)):
                q=I.quantiles_from_loglik(L[n-1],G,np.array([.16,.5,.84,.025,.975])); x=acc[(a,n)]
                x['c68'].append(q[0]<=truth<=q[2]); x['c95'].append(q[3]<=truth<=q[4]); x['w'].append(q[4]-q[3]); x['err'].append(q[1]-truth)
    out={}
    for (a,n),x in acc.items(): out[f'{a}|{n}']=dict(cov68=float(np.mean(x['c68'])),cov95=float(np.mean(x['c95'])),w95=float(np.mean(x['w'])),bias=float(np.mean(x['err'])))
    return out
def run_CD(m):
    nf,f,lo,hi,reps,seed,sig=m['nf'],m['f'],m['prior'][0],m['prior'][1],m['reps'],m['seed'],m['sigmode']; zh=0.035
    rng=np.random.default_rng(seed); G=I.post_grid(lo,hi)
    truths=lo+(hi-lo)*(np.arange(reps)+rng.random(reps))/reps; rng.shuffle(truths)
    s70=I.sigma_for(70.0,nf); NL=[1,5,10,30,100]; nb=int(round((hi-lo)/5.0)); bins=np.minimum(((truths-lo)/5.0).astype(int),nb-1)
    acc={(a,n):dict(c68=np.zeros(reps,bool),c95=np.zeros(reps,bool),w=np.zeros(reps),edge=np.zeros(reps,bool)) for a in('omit','oracle') for n in NL}
    for r in range(reps):
        s=s70 if sig=='fixed' else I.sigma_for(truths[r],nf)
        d=I.draw_events(rng,(100,),truths[r],s,f,zh)
        Lom=np.cumsum(I.loglik_omitted(d,G,s),axis=0); Lor=np.cumsum(I.loglik_oracle(d,G,s,f,zh),axis=0)
        for n in NL:
            for a,L in (('omit',Lom),('oracle',Lor)):
                q=I.quantiles_from_loglik(L[n-1],G,np.array([.16,.84,.025,.975])); x=acc[(a,n)]
                x['c68'][r]=q[0]<=truths[r]<=q[1]; x['c95'][r]=q[2]<=truths[r]<=q[3]; x['w'][r]=q[3]-q[2]; x['edge'][r]=(q[2]<=lo+0.05) or (q[3]>=hi-0.05)
    out={}
    for (a,n),x in acc.items():
        out[f'{a}|{n}']=dict(avg68=float(x['c68'].mean()),avg95=float(x['c95'].mean()),w95=float(x['w'].mean()),edge_frac=float(x['edge'].mean()),
            bin_c95=[float(x['c95'][bins==i].mean()) for i in range(nb)],bin_n=[int((bins==i).sum()) for i in range(nb)])
    return out
def boot_pit(Db,thb,s):
    u=0.0
    for w,z in zip(I.HOSTW,I.HOSTZ):
        mu=I.CLIGHT*z/thb[:,None]; u=u+w*(I.Phi((Db-mu)/s)-I.Phi(-mu/s))/I.Phi(mu/s)
    return u
def run_A(m):
    truth,nf,f,zh,reps,B,seed=m['truth'],m['nf'],m['f'],m['zh'],m['reps'],m['B'],m['seed']; lo,hi=m['prior']
    s=I.sigma_for(truth,nf); rng=np.random.default_rng(seed); Gc=I.coarse_grid(lo,hi); Gf=I.post_grid(lo,hi)
    NL=[5,10,30,100]; pool=I.draw_events(rng,(reps,100),truth,s,f,zh)
    rec={n:{k:np.zeros(reps) for k in ('cov','ks','cvm','th','ks_p','cvm_p')} for n in NL}
    K=int(os.environ.get('REPRO_A_FIRST',reps))
    for r in range(K):
        for n in NL:
            d=pool[r,:n]
            q=I.quantiles_from_loglik(I.loglik_omitted(d,Gf,s).sum(axis=0),Gf,np.array([.025,.975])); cov=q[0]<=truth<=q[1]
            th=Gc[np.argmax(I.loglik_omitted(d,Gc,s).sum(axis=0))]; u=I.pit_values(d,th,s); ks=I.ks_stat(u); cv=I.cvm_stat(u)
            Db=I.draw_null(rng,B,n,th,s); thb=I.refit_batch(Db,s,Gc); ub=boot_pit(Db,thb,s)
            kb=I.ks_stat(ub); cb=I.cvm_stat(ub); R=rec[n]
            R['cov'][r]=cov; R['ks'][r]=ks; R['cvm'][r]=cv; R['th'][r]=th; R['ks_p'][r]=(1+np.sum(kb>=ks))/(B+1); R['cvm_p'][r]=(1+np.sum(cb>=cv))/(B+1)
    return rec
def cmp_dict(a,b,path='',acc=None):
    acc=[] if acc is None else acc
    if isinstance(a,dict):
        for k in a:
            if k in b and not k.startswith('_') and k not in ('se95','sec_per_rep','reps'): cmp_dict(a[k],b[k],path+'/'+k,acc)
    elif isinstance(a,list): [acc.append((path,abs(x-y))) for x,y in zip(a,b)]
    elif isinstance(a,(int,float)): acc.append((path,abs(a-b)))
    return acc
if __name__=='__main__':
    kind=sys.argv[1]; subs=sys.argv[2:]
    pat={'B':'expB/gen_*.json','C':'expC/pa_*.json','D':'expD/pa_*.json','A':'expA_full/full_*.json'}[kind]
    for f in sorted(glob.glob(f'{RES}/{pat}')):
        if subs and not any(x in f for x in subs): continue
        if os.path.exists(f'{OUT}/{kind}_{os.path.basename(f)}'): continue
        orig=json.load(open(f)); m=orig['_meta']; t=time.time()
        if kind=='B': new=run_B(m)
        elif kind in('C','D'): new=run_CD(m)
        else:
            rec=run_A(m); npz=np.load(f.replace('.json','.npz')); new={}; K=int(os.environ.get('REPRO_A_FIRST',m['reps']))
            for n,R in rec.items():
                R={k:v[:K] for k,v in R.items()}
                for k,v in R.items():
                    o=npz[f'{k}_{n}'][:K]; diff=np.abs(o.astype(float)-v)
                    new[f'{n}|{k}']=dict(max_abs_diff=float(diff.max()),n_mismatch=int((diff>(1e-9 if k not in('cov',) else 0.5)).sum()),reps=len(v))
                new[f'{n}|summary']=dict(cov95=float(R['cov'].mean()),ks_power=float((R['ks_p']<0.05).mean()),cvm_power=float((R['cvm_p']<0.05).mean()),joint_ks=float(((R['cov']==0)&(R['ks_p']>=0.05)).mean()),K=K,orig_cov95_firstK=float(npz[f'cov_{n}'][:K].mean()),orig_ks_power_firstK=float((npz[f'ks_p_{n}'][:K]<0.05).mean()),orig_joint_ks_firstK=float(((npz[f'cov_{n}'][:K]==0)&(npz[f'ks_p_{n}'][:K]>=0.05)).mean()))
        sec=time.time()-t
        if kind=='A': d=None
        else: d=cmp_dict(orig,new); 
        res=dict(file=os.path.basename(f),meta=m,independent=new,seconds=sec)
        if d is not None: res['max_abs_diff']=max(x[1] for x in d); res['worst']=sorted(d,key=lambda x:-x[1])[:3]
        json.dump(res,open(f'{OUT}/{kind}_{os.path.basename(f)}','w'),indent=1)
        print(kind,os.path.basename(f),round(sec,1),'s', 'maxdiff',res.get('max_abs_diff'),flush=True)
