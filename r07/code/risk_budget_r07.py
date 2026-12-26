"""R07 prospective-within-revision allocation audit. No individual records exported.
Inputs: restored R06 root, person-disjoint anchor/target from independent intake.
All selection source-only plus anchor development subset, never target outcomes.
"""
import argparse, json, math, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import norm
from sklearn.tree import DecisionTreeRegressor
from official_audit import source_cohort
from experiment_r06 import chile, existing_hull
from nonlinear_audit import zbasis, gbasis
from certified_bands_r05 import leaf_structure, clean_leaf, FEATURES
from audit_r05 import build
from audit import bin_id
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp

ALLOC=[(.02,.08),(.04,.06),(.06,.04),(.08,.02)]
MODELS=['affine_fasting','tree_cqr']
SEEDS=list(range(20261001,20261101))
def rankq(x,level):
    x=np.asarray(x); k=math.ceil((len(x)+1)*level-1e-12)
    return float(np.partition(x,k-1)[k-1]) if 1<=k<=len(x) else np.inf

def split(src,seed):
    age=src.RIDAGEYR.to_numpy(); rng=np.random.default_rng(seed)
    out=[[],[],[]]
    for mask in (age<40,(age>=40)&(age<65),age>=65):
        ids=rng.permutation(np.flatnonzero(mask)); n=len(ids); a=int(.6*n); b=int(.8*n)
        for arr,rr in zip(out,(ids[:a],ids[a:b],ids[b:])): arr.extend(rr)
    ret=tuple(np.asarray(a,dtype=int) for a in out)
    assert len(np.unique(np.concatenate(ret)))==len(src)
    return ret

def fit(src,idx,model,seed):
    y=src.LBXGH.to_numpy(); x=src[FEATURES].to_numpy(float)
    if model=='tree_cqr':
        t=DecisionTreeRegressor(max_depth=5,min_samples_leaf=40,random_state=seed).fit(x[idx],y[idx])
        return leaf_structure(t,x[idx],y[idx])
    Z=zbasis(src,model); G=gbasis(x[:,2],model); X=np.column_stack([Z,G])
    c=np.linalg.lstsq(X[idx],y[idx],rcond=None)[0]
    return c[:Z.shape[1]],c[Z.shape[1]:]

def raw(d,fit,model):
    if model=='tree_cqr':
        ix=clean_leaf(fit,d[FEATURES].to_numpy(float)); leaves=fit
        return (np.array([l.qlo for l in leaves])[ix],np.array([l.qhi for l in leaves])[ix],np.array([l.median for l in leaves])[ix])
    z,g=fit; p=zbasis(d,model)@z+gbasis(d.LBXGLU.to_numpy(float),model)@g
    return p,p,p

def calibration(d,fit,model,alpha):
    l,u,_=raw(d,fit,model);y=d.LBXGH.to_numpy();r=np.maximum(l-y,y-u)
    j=bin_id(d.LBXGLU.to_numpy())
    q=np.maximum(0,[rankq(r[j==k],1-alpha) for k in range(3)])
    if not np.isfinite(q).all():return None
    return (fit,q) if model=='tree_cqr' else (*fit,q)

def bounds(d,model,params,v=None,rad=0.):
    if v is None:v=d.LBXGLU.to_numpy()
    a,b=existing_hull(d,model,params,v,rad,rad)
    d2=d.copy();d2.LBXGLU=v
    p=build(d2,model,params)[2]
    return a,b,p

def metric(y,l,u,p):
    c=(y>=l)&(y<=u);w=u-l;s=w+20*np.maximum(l-y,0)+20*np.maximum(y-u,0)
    return np.column_stack([c,w,s,np.abs(y-p),(y-p)**2])

def eval_one(d,model,params,rad):
    g=d.LBXGLU.to_numpy();v=d.alternative.to_numpy();y=d.LBXGH.to_numpy()
    base=bounds(d,model,params); alt=bounds(d,model,params,v)
    hul=bounds(d,model,params,v,rad);B=np.abs(v/g-1)<=rad+1e-12
    assert np.all(hul[0][B]<=base[0][B]+1e-9) and np.all(hul[1][B]>=base[1][B]-1e-9)
    A=(y>=base[0])&(y<=base[1]);H=(y>=hul[0])&(y<=hul[1])
    assert not np.any(A&B&~H)
    return base,alt,hul,np.column_stack([metric(y,*hul),B,~A,~(A&B),~H]),len(y)

CTX=None
def run_seed(seed):
    src,targets,anchor_dev,anchor_cal,anchor_hold=CTX
    fi,ti,ca=split(src,seed); tune=src.iloc[ti].copy(); cal=src.iloc[ca].copy()
    rng=np.random.default_rng(seed+991)
    st=tune.LBXGLU.to_numpy()*(1+rng.choice(anchor_dev,size=len(tune),replace=True))
    rows=[]; selections=[]; checks=0; person={}
    for model in MODELS:
        f=fit(src,fi,model,seed);pc90=calibration(cal,f,model,.10)
        if pc90 is None:raise RuntimeError('nominal rank infeasible')
        candidates=[]
        for a,d in ALLOC:
            p=calibration(tune,f,model,a)
            r=rankq(np.abs(anchor_dev),1-d)
            if p is None or r>=1:continue
            ll,uu,_=bounds(tune,model,p,st,r)
            candidates.append((float(np.mean(uu-ll)),a,d))
        if not candidates:raise RuntimeError('all allocations infeasible')
        best=min(candidates)
        chosen=(best[1],best[2])
        for a,d in ALLOC:
            p=calibration(cal,f,model,a);rad=rankq(np.abs(anchor_cal),1-d)
            if p is None or rad>=1:
                selections.append((seed,model,a,d,int((a,d)==chosen),np.nan,rad,'infeasible'))
                continue
            alt_t=bounds(tune,model,pc90,st)
            ht=bounds(tune,model,p,st,rad)
            pad=max(0.,float(np.mean(ht[1]-ht[0])-float(np.mean(alt_t[1]-alt_t[0])))/2)
            tune_w=next((w for w,aa,dd in candidates if (aa,dd)==(a,d)),np.nan)
            selections.append((seed,model,a,d,int((a,d)==chosen),tune_w,rad,'finite'))
            for cohort,x in targets.items():
                g=x.LBXGLU.to_numpy();v=x.alternative.to_numpy();y=x.LBXGH.to_numpy()
                base,alt,hul,vals,n=eval_one(x,model,p,rad);checks+=n
                naive=bounds(x,model,pc90,v);uniform=(naive[0]-pad,naive[1]+pad,naive[2])
                z=np.column_stack([vals,metric(y,*uniform),metric(y,*naive),metric(y,*base)])
                masks={'all':np.ones(n,bool),'20-39':x.RIDAGEYR.to_numpy()<40,'40-64':x.RIDAGEYR.between(40,65,inclusive='left').to_numpy(),'65+':x.RIDAGEYR.to_numpy()>=65}
                if 'RIAGENDR' in x and set(x.RIAGENDR.unique()).issubset({1,2}):masks.update({'male':x.RIAGENDR.to_numpy()==1,'female':x.RIAGENDR.to_numpy()==2})
                for label,m in masks.items():
                    if not m.any():continue
                    avg=z[m].mean(0);avg[[4,13,18,23]]=np.sqrt(avg[[4,13,18,23]])
                    rows.append((seed,model,cohort,label,int(m.sum()),a,d,int((a,d)==chosen),rad,pad,float(np.mean(np.abs(anchor_hold)<=rad)),*avg))
                if (a,d)==chosen:person[(model,cohort)]=z[:,[0,1,2,5,6,7,9,10,11,14,15,16,19,20,21]].astype(np.float32)
    return rows,selections,checks,person

def main(args):
    global CTX
    root=Path(args.root); out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    src=source_cohort(root/'R06_work/J');ch=chile(root);ch=ch[ch.alternative.gt(0)].reset_index(drop=True)
    # IDs were removed after person-disjoint verification by the intake parser.
    anchor=pd.read_csv(args.anchor); repeat=pd.read_csv(args.repeat)
    intake=json.loads((Path(args.anchor).parent/'intake_QA.json').read_text())
    assert intake['anchor_person_overlap']==0 and len(anchor)==intake['distinct_first_visit_anchor_n'] and len(repeat)==intake['same_visit_outcome_pairs']
    assert np.allclose(anchor.ratio,anchor.v_alternative/anchor.g_reference-1.)
    repeat=repeat.reset_index(drop=True)
    assert repeat[FEATURES+['LBXGH','alternative']].gt(0).all().all()
    targets={'Chile-selected':ch,'NHANES-III-repeat-exam':repeat}
    # split by participant, fixed before evaluating outcomes
    rng=np.random.default_rng(20261226);perm=rng.permutation(len(anchor)); r=anchor.ratio.to_numpy()[perm]
    n=len(r);u=int(.4*n);w=int(.8*n)
    CTX=(src,targets,r[:u],r[u:w],r[w:])
    allrows=[]; alls=[];checks=0;person={}
    start=time.time()
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=mp.get_context('fork')) as ex:
        for i,(rows,sels,chks,pp) in enumerate(ex.map(run_seed,SEEDS[:args.seeds],chunksize=1),1):
            allrows.extend(rows);alls.extend(sels);checks+=chks
            for k,v in pp.items():
                if k not in person:person[k]=v.astype(float)
                else:person[k]+=v
            if i%10==0 or i==1:print('completed',i,'seeds',round(time.time()-start,1),flush=True)
    cols=['seed','model','cohort','group','n','alpha','delta','selected','radius','uniform_pad','anchor_hold_containment','hull_coverage','hull_width','hull_score','hull_mae','hull_rmse','pair_containment','base_miss','union_event_miss','hull_miss','uniform_coverage','uniform_width','uniform_score','uniform_mae','uniform_rmse','naive_coverage','naive_width','naive_score','naive_mae','naive_rmse','base_coverage','base_width','base_score','base_mae','base_rmse']
    d=pd.DataFrame(allrows,columns=cols); d.to_csv(out/'risk_budget_splits.csv',index=False)
    fixed=d.groupby(['model','cohort','group','n','alpha','delta']).mean(numeric_only=True).drop(columns=['seed']).reset_index()
    fixed.to_csv(out/'risk_budget_fixed.csv',index=False)
    s=d[d.selected.eq(1)].copy()
    summaries=[]
    for k,g in s.groupby(['model','cohort','group','n']):
        row=dict(zip(['model','cohort','group','n'],k));row['seeds']=len(g)
        for c in ['hull_coverage','hull_width','hull_score','hull_mae','hull_rmse','pair_containment','base_miss','union_event_miss','hull_miss','uniform_coverage','uniform_width','uniform_score','naive_coverage','naive_width','naive_score','base_coverage','base_width','base_score','anchor_hold_containment']:
            z=g[c]; row.update({c:float(z.mean()),c+'_p025':float(z.quantile(.025)),c+'_p975':float(z.quantile(.975))})
        for c in ['coverage','width','score']:
            z=g['hull_'+c]-g['uniform_'+c];row.update({'hull_minus_uniform_'+c:float(z.mean()),'hull_minus_uniform_'+c+'_p025':float(z.quantile(.025)),'hull_minus_uniform_'+c+'_p975':float(z.quantile(.975))})
        summaries.append(row)
    pd.DataFrame(summaries).to_csv(out/'risk_budget_selected.csv',index=False)
    sel=pd.DataFrame(alls,columns=['seed','model','alpha','delta','selected','tune_width','radius','status'])
    sel.to_csv(out/'allocation_selection_splits.csv',index=False)
    sel.groupby(['model','alpha','delta']).agg(selected_count=('selected','sum'),finite_count=('status',lambda x:(x=='finite').sum()),mean_tune_width=('tune_width','mean'),radius=('radius','mean')).reset_index().to_csv(out/'allocation_counts.csv',index=False)
    # Conditional fixed split-averaged empirical target person bootstrap; not a survey population CI.
    # Preserve cross-method person matching; no row-level results saved.
    bs=[];rng=np.random.default_rng(62027);person_cols=['hull_coverage','hull_width','hull_score','pair_containment','base_miss','union_event_miss','uniform_coverage','uniform_width','uniform_score','naive_coverage','naive_width','naive_score','base_coverage','base_width','base_score']
    for (model,cohort),arr in person.items():
        count=int(s[(s.model==model)&(s.cohort==cohort)&(s.group=='all')].shape[0])
        if count!=args.seeds:continue
        ar=arr/count
        for metric,ii,jj in [('hull_coverage',0,None),('hull_width',1,None),('hull_minus_uniform_coverage',0,6),('hull_minus_uniform_width',1,7),('hull_minus_uniform_score',2,8),('hull_minus_naive_coverage',0,9),('pair_containment',3,None)]:
            vec=ar[:,ii] if jj is None else ar[:,ii]-ar[:,jj]
            b=np.array([vec[rng.integers(0,len(vec),len(vec))].mean() for _ in range(2000)])
            bs.append(dict(model=model,cohort=cohort,metric=metric,n=len(vec),mean=vec.mean(),p025=np.quantile(b,.025),p975=np.quantile(b,.975),scope='selected sample row bootstrap conditional on source split-average; not survey design'))
    pd.DataFrame(bs).to_csv(out/'risk_budget_bootstrap.csv',index=False)
    qa={'source_n':len(src),'targets':{k:len(v) for k,v in targets.items()},'anchor_person_disjoint':True,'anchor_split_counts':[u,w-u,n-w],'seeds_completed':args.seeds,'models':MODELS,'checks':checks,'rows':len(d),'finite_selections':int(((sel.selected==1)&(sel.status=='finite')).sum()),'selected_expected':args.seeds*len(MODELS),'elapsed_seconds':time.time()-start,'clinical_guarantee':False}
    (out/'risk_budget_QA.json').write_text(json.dumps(qa,indent=2));print(qa,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for x in ['root','out','anchor','repeat']:p.add_argument('--'+x,required=True)
    p.add_argument('--seeds',type=int,default=100);p.add_argument('--workers',type=int,default=4)
    main(p.parse_args())
