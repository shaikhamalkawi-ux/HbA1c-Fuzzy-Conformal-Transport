"""R09 expanded multilayer empirical sensitivity; R08 primary comparison and first 32 resamples replicated exactly. Only aggregate results persisted."""
import argparse, json, time, math
from pathlib import Path
import numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import KNeighborsRegressor
from sklearn.linear_model import LogisticRegression
from risk_budget_r07 import source_cohort,chile,rankq,split,fit,raw,calibration,existing_hull,FEATURES
from audit import bin_id
CTX=None
SEEDS=list(range(20261001,20261041))
LEVELS=(.8,.9,.95)
MODELS=('affine_fasting','tree_cqr')
def observed(d,v):
    x=d.copy(); x['LBXGLU']=v;return x
def feat(d):
    x=d[FEATURES].to_numpy(float).copy()
    for k in ('LBXGLU','LBXTR'): x[:,FEATURES.index(k)]=np.log(x[:,FEATURES.index(k)])
    return x
def radii(r,d,mode):
    if mode=='sym':
        a=b=rankq(abs(r),1-d)
    else:
        a=max(0.,rankq(-r,1-d/2)); b=max(0.,rankq(r,1-d/2))
    return a,b
def qscore(x,f,m):
    l,u,_=raw(x,f,m); y=x.LBXGH.to_numpy()
    return np.maximum(l-y,y-u)
def expand(x,f,m,q):
    l,u,_=raw(x,f,m)
    return l-q,u+q
def get_hull(d,m,p,v,ab):
    if p is None or not np.isfinite(ab).all() or ab[0]>=1: return None
    return existing_hull(d,m,p,v,*ab)
def weighted_q(scores,w,wtest,lev):
    idx=np.argsort(scores);s=scores[idx];ww=w[idx];c=np.cumsum(ww);threshold=lev*(c[-1]+wtest)
    ii=np.searchsorted(c,threshold,side='left')
    return np.where(ii<len(s),s[np.minimum(ii,len(s)-1)],np.inf)
def mvals(y,lu,beta):
    n=len(y)
    if lu is None:return (0.,0.,np.nan,np.nan,np.nan,np.nan,np.nan)
    l,u=lu; l=np.broadcast_to(l,(n,));u=np.broadcast_to(u,(n,));finite=np.isfinite(l)&np.isfinite(u); assert np.all(l[finite]<=u[finite])
    hit=finite&(y>=l)&(y<=u)
    q=y[finite];w=u[finite]-l[finite]; score=w+(2/beta)*(np.maximum(l[finite]-q,0)+np.maximum(q-u[finite],0))
    def mean(x): return float(np.mean(x)) if len(x) else np.nan
    return (float(finite.mean()),float(hit.mean()),mean(hit[finite]),mean(w),mean(score),mean(w>2),mean(w>3))
def run(item):
    seed,boot=item;src,targets,dev,calr,hold=CTX
    rng=np.random.default_rng(seed+(100000 if boot else 900))
    fi,ti,ci=split(src,seed)
    if boot:
        fi,ti,ci=[rng.choice(i,len(i),replace=True) for i in (fi,ti,ci)]
        dev=rng.choice(dev,len(dev),replace=True);calr=rng.choice(calr,len(calr),replace=True)
        targets={k:v.iloc[rng.integers(len(v),size=len(v))].reset_index(drop=True) for k,v in targets.items()}
    tune=src.iloc[ti].copy();cal=src.iloc[ci].copy()
    ts=tune.LBXGLU.to_numpy()*(1+rng.choice(dev,len(tune),replace=True))
    cs=cal.LBXGLU.to_numpy()*(1+rng.choice(calr,len(cal),replace=True))
    tune_s=observed(tune,ts);cal_s=observed(cal,cs)
    scaler=StandardScaler().fit(feat(tune_s));xt=scaler.transform(feat(tune_s));xc=scaler.transform(feat(cal_s))
    cases={k:observed(x,x.alternative.to_numpy()) for k,x in targets.items()}
    weights={}
    for k,d in cases.items():
        xx=scaler.transform(feat(d))
        lr=LogisticRegression(class_weight='balanced',C=1,max_iter=500).fit(np.vstack([xt,xx]),np.r_[np.zeros(len(xt)),np.ones(len(xx))])
        # class-balanced odds approximate density ratio; clipping explicitly makes this heuristic.
        fun=lambda z:np.exp(np.clip(lr.decision_function(z),-4.,4.))
        weights[k]=(fun(xc),fun(xx),float((fun(xc).sum()**2)/(fun(xc)**2).sum()))
    rows=[];assays=[];checks=0
    for m in MODELS:
        f=fit(src,fi,m,seed)
        # Local scale fitted only on development simulated reports, independent of final calibration
        scale_model=KNeighborsRegressor(n_neighbors=45,weights='distance').fit(xt,np.maximum(.04,qscore(tune_s,f,m)))
        scale=lambda xx:np.maximum(.04,scale_model.predict(xx))
        cr=qscore(cal_s,f,m);cscl=scale(xc)
        tr={k:(d,scale(scaler.transform(feat(d)))) for k,d in cases.items()}
        for level in ((.9,) if boot else LEVELS):
            beta=round(1-level,8)
            p0=calibration(cal,f,m,beta)
            p_global=rankq(qscore(cal,f,m),level)
            # compute all source development allocations before final ranks
            shapes={}
            for mode in ('sym','asym'):
                candidates=[]
                for frac in (.2,.4,.6,.8):
                    a=beta*frac;dd=beta-a;pt=calibration(tune,f,m,a);ab=radii(dev,dd,mode)
                    h=get_hull(tune,m,pt,ts,ab)
                    if h is not None:candidates.append((float(np.mean(h[1]-h[0])),frac))
                chosen=min(candidates)[1] if candidates else None
                for lbl,frac in [('selected',chosen),('fixed',.5)]:
                    a=beta*frac if frac is not None else np.nan; dd=beta-a
                    p=calibration(cal,f,m,a) if frac is not None else None
                    ab=radii(calr,dd,mode) if frac is not None else (np.inf,np.inf)
                    shapes[mode+'_'+lbl]=(p,ab,a,dd,frac)
            for k,x in targets.items():
                v=x.alternative.to_numpy();g=x.LBXGLU.to_numpy();y=x.LBXGH.to_numpy();d,scl=tr[k]
                naive=get_hull(x,m,p0,v,(0.,0.))
                def emit(method,lu,frac=np.nan,a=np.nan,b=np.nan,pair=np.nan,miss=np.nan,ess=np.nan):
                    rows.append((seed,boot,m,k,len(x),level,method,frac,a,b,pair,miss,ess,*mvals(y,lu,beta)))
                    if not boot and level==.9 and k=='NHANES III':
                        for code in (1,2,3,4):
                            mask=x.hba1c_method.to_numpy()==code
                            lu2=None if lu is None else tuple(np.broadcast_to(z,y.shape)[mask] for z in lu)
                            assays.append((seed,m,code,int(mask.sum()),method,*mvals(y[mask],lu2,beta)))
                emit('naive_bins',naive)
                emit('naive_global',expand(d,f,m,max(0.,p_global)))
                emit('report_resampled',expand(d,f,m,max(0.,rankq(cr,level))))
                emit('local_normalized',expand(d,f,m,max(0.,rankq(cr/cscl,level))*scl))
                wc,wt,ess=weights[k];q=weighted_q(cr,wc,wt,level)
                emit('weighted_unlabeled',expand(d,f,m,np.maximum(0.,q)),ess=ess)
                for key,(p,ab,alpha,delta,frac) in shapes.items():
                    h=get_hull(x,m,p,v,ab)
                    if h is not None:
                        ref=get_hull(x,m,p,g,(0.,0.));pair=(g>=v/(1+ab[1]))&(g<=v/(1-ab[0]))
                        refhit=(y>=ref[0])&(y<=ref[1]);hh=(y>=h[0])&(y<=h[1])
                        assert np.all(h[0][pair]<=ref[0][pair]+1e-8) and np.all(h[1][pair]>=ref[1][pair]-1e-8)
                        assert not np.any(pair&refhit&~hh);checks+=len(x)
                        emit(key,h,frac,*ab,pair.mean(),(~(pair&refhit)).mean())
                    else:emit(key,None,frac,*ab)
                    if key=='sym_selected':
                        t_h=get_hull(tune,m,p,ts,ab); t_n=get_hull(tune,m,p0,ts,(0.,0.))
                        if t_h is None or t_n is None or naive is None:emit('uniform_width',None)
                        else:
                            pad=max(0.,np.mean(t_h[1]-t_h[0]-(t_n[1]-t_n[0]))/2)
                            emit('uniform_width',(naive[0]-pad,naive[1]+pad))
    return rows,checks,assays
def main():
    p=argparse.ArgumentParser()
    for a in ('root','anchor','repeat','out'):p.add_argument('--'+a,required=True)
    p.add_argument('--workers',type=int,default=4);p.add_argument('--seeds',type=int,default=40);p.add_argument('--boot',type=int,default=500)
    a=p.parse_args();global CTX
    root=Path(a.root);out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    src=source_cohort(root/'R06_work/J');ch=chile(root);ch=ch[ch.alternative.gt(0)].reset_index(drop=True)
    an=pd.read_csv(a.anchor);rep=pd.read_csv(a.repeat);intake=json.loads((Path(a.anchor).parent/'intake_QA.json').read_text());assert intake['anchor_person_overlap']==0 and len(an)==8070 and len(rep)==733
    r=an.ratio.to_numpy()[np.random.default_rng(20261226).permutation(len(an))]
    CTX=(src,{'Chile':ch,'NHANES III':rep},r[:3228],r[3228:6456],r[6456:])
    items=[(s,False) for s in SEEDS[:a.seeds]]+[(20261280+i,True) for i in range(a.boot)]
    rows=[];assays=[];checks=0;t=time.time()
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=get_context('fork')) as ex:
        for i,(rr,cc,aa) in enumerate(ex.map(run,items,chunksize=1),1):
            rows.extend(rr);checks+=cc;assays.extend(aa)
            if i%5==0 or i==1:print(i,len(items),round(time.time()-t,1),flush=True)
    cols=['seed','bootstrap','model','cohort','n','level','method','alpha_fraction','a','b','pair_containment','joint_miss','weight_ess','issued','coverage_all','coverage_issued','width','score','width_gt_2','width_gt_3']
    d=pd.DataFrame(rows,columns=cols);d.to_csv(out/'r09_comparison_splits.csv',index=False)
    keys=['bootstrap','model','cohort','n','level','method']
    d.groupby(keys).agg(**{c:(c,'mean') for c in cols[7:]},replicates=('seed','size')).reset_index().to_csv(out/'r09_comparison_aggregate.csv',index=False)
    b=d[d.bootstrap].pivot(index=['seed','model','cohort','level'],columns='method',values=['coverage_all','width','score'])
    rr=[]
    for (m,c,l),x in b.groupby(level=['model','cohort','level']):
        for method in ('sym_fixed','asym_fixed','asym_selected','report_resampled','local_normalized','weighted_unlabeled','uniform_width','naive_bins'):
            for met in ('coverage_all','width','score'):
                diff=(x[met]['sym_selected']-x[met][method]).dropna()
                rr.append((m,c,l,method,met,len(diff),diff.mean(),diff.quantile(.025),diff.quantile(.975)))
    pd.DataFrame(rr,columns=['model','cohort','level','comparator','metric','replicates','mean_diff','p025','p975']).to_csv(out/'r09_multilayer_sensitivity.csv',index=False)
    ad=pd.DataFrame(assays,columns=['seed','model','method_code','n','method',*cols[13:]])
    ad.to_csv(out/'r09_assay_splits.csv',index=False)
    ad.groupby(['model','method_code','n','method']).agg(**{c:(c,'mean') for c in cols[13:]},replicates=('seed','size')).reset_index().to_csv(out/'r09_assay_aggregate.csv',index=False)
    qa={'assay_rows':len(ad),'source_n':len(src),'anchor_n':len(an),'anchor_person_overlap':0,'targets':{'Chile':len(ch),'NHANES III':len(rep)},'nonbootstrap_seeds':a.seeds,'bootstrap_replicates':a.boot,'rows':len(d),'inclusion_checks':checks,'elapsed_s':time.time()-t,'target_covariates_used_only_by_weighted_baseline':True,'no_target_outcome_selection':True}
    (out/'r09_comparison_QA.json').write_text(json.dumps(qa,indent=2));print(qa,flush=True)
if __name__=='__main__':main()
