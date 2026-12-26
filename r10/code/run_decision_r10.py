import math,time,json,sys,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from risk_budget_r07 import source_cohort,chile,split,fit,calibration,raw,existing_hull,rankq,FEATURES
from benchmark_r09 import radii,observed,get_hull,qscore,expand
from certified_bands_r05 import TreeBand
from audit_r05 import build
from decision_r10 import *
CTX=None
RAD=(0,.025,.0436,.05,.10,.15,.20)
def image(x,m,p,v,a,b,y):
    if m=='tree_cqr':return tree_image(TreeBand(*p,x[FEATURES].to_numpy()),v,a,b,y)
    band,off,_=build(x,m,p)
    L=v/(1+b);U=v/(1-a);mask=np.zeros(len(v),np.uint8);hit=np.zeros(len(v),bool);lo=np.full(len(v),np.inf);hi=-lo.copy()
    for l,u,lc,uc,j,s,c in band.cells:
        act=((U>l)|((U==l)&lc))&((L<u)|((L==u)&uc))
        aa=np.where(act,np.maximum(L,l),1.);bb=np.where(act,np.minimum(U,u),1.)
        p0=band.h(aa);p1=band.h(bb)
        lower=np.minimum(p0,p1)-band.q[j]+off;upper=np.maximum(p0,p1)+band.q[j]+off
        mask[act]|=mask_interval(lower[act],upper[act]);hit|=act&(y>=lower)&(y<=upper)
        lo=np.where(act,np.minimum(lo,lower),lo);hi=np.where(act,np.maximum(hi,upper),hi)
    return mask,mask_interval(lo,hi),hit,lo,hi
def run(seed):
    src,targets,dev,calr=CTX;rng=np.random.default_rng(seed+900)
    fi,ti,ci=split(src,seed);tune=src.iloc[ti];cal=src.iloc[ci];ts=tune.LBXGLU.to_numpy()*(1+rng.choice(dev,len(tune)));cs=cal.LBXGLU.to_numpy()*(1+rng.choice(calr,len(cal)))
    rows=[];sweep=[];critical=[];checks=0
    for m in ['affine_fasting','tree_cqr']:
        f=fit(src,fi,m,seed)
        tune_pred=raw(tune,f,m)[2];cal_pred=raw(cal,f,m)[2]
        for level in [.8,.9,.95]:
            beta=round(1-level,8);p0=calibration(cal,f,m,beta)
            # Two disjoint residual-development intervals, independent expansion calibration.
            ints=shortest_two(tune.LBXGH.to_numpy()-tune_pred,math.ceil(level*len(tune)))
            q=rankq(distance(cal.LBXGH.to_numpy()-cal_pred,ints),level)
            shapes={}
            for mode in ['sym','asym']:
                cand=[]
                for frac in [.2,.4,.6,.8]:
                    pt=calibration(tune,f,m,beta*frac);ab=radii(dev,beta*(1-frac),mode);h=get_hull(tune,m,pt,ts,ab)
                    if h is not None:cand.append((np.mean(h[1]-h[0]),frac))
                for key,frac in [('fixed',.5),('selected',min(cand)[1])]:
                    shapes[mode+'_'+key]=(calibration(cal,f,m,beta*frac),*radii(calr,beta*(1-frac),mode))
            for cohort,x in targets.items():
                y=x.LBXGH.to_numpy();v=x.alternative.to_numpy();g=x.LBXGLU.to_numpy();alt=observed(x,v)
                def emit(method,res,**kw):rows.append(dict(seed=seed,model=m,cohort=cohort,n=len(x),level=level,method=method,**metrics(y,*res),**kw))
                def interval(method,lu):
                    l,u=lu;mask=mask_interval(l,u);emit(method,(mask,mask,(y>=l)&(y<=u),l,u))
                if p0 is not None:
                    naive=image(x,m,p0,v,0,0,y);emit('naive_bins',naive)
                interval('naive_global',expand(alt,f,m,max(0,rankq(qscore(cal,f,m),level))))
                interval('report_resampled',expand(alt,f,m,max(0,rankq(qscore(observed(cal,cs),f,m),level))))
                dp=dp_predict(raw(alt,f,m)[2],ints,y,q);emit('residual_two_interval',dp)
                for k,(p,a,b) in shapes.items():
                    if p is None or a>=1 or not np.isfinite([a,b]).all():continue
                    res=image(x,m,p,v,a,b,y);h=existing_hull(x,m,p,v,a,b)
                    assert np.allclose(h[0],res[3]) and np.allclose(h[1],res[4]);checks+=len(x)
                    ref=image(x,m,p,g,0,0,y);pair=(g>=v/(1+b))&(g<=v/(1-a))
                    assert not np.any(pair&ref[2]&~res[2])
                    emit(k,res,a=a,b=b,pair_containment=pair.mean(),joint_event_miss=(~(pair&ref[2])).mean())
                if level==.9 and p0 is not None:
                    if m=='tree_cqr':
                        bnd=TreeBand(*p0,x[FEATURES].to_numpy())
                        base,cr,at=tree_critical(bnd,v);elig=singleton(base)
                        critical.append(dict(seed=seed,cohort=cohort,n=len(x),clean_singleton=elig.mean(),finite_critical=np.mean(elig&np.isfinite(cr)),within_0436=np.mean(elig&(cr<=.0436)),within_10=np.mean(elig&(cr<=.1)),within_20=np.mean(elig&(cr<=.2)),attained=np.mean(elig&np.isfinite(cr)&at)))
                    previous=None
                    ref=image(x,m,p0,g,0,0,y)[0]
                    for r in RAD:
                        res=image(x,m,p0,v,r,r,y)
                        if previous is not None:assert np.all((previous&~res[0])==0)
                        if m=='tree_cqr':
                            # Away from exact floating boundaries, the critical infimum predicts singleton loss.
                            expected=elig&((r<cr)|((r==cr)&~at))
                            away=np.abs(cr-r)>1e-10
                            assert np.array_equal(singleton(res[0])[away],expected[away]);checks+=away.sum()
                        previous=res[0]
                        sweep.append(dict(seed=seed,cohort=cohort,model=m,n=len(x),radius=r,mask_agreement=np.mean(res[0]==ref),**metrics(y,*res)))
    return rows,sweep,critical,checks
def main():
    global CTX
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);src=source_cohort(root/'R06_work/J');ch=chile(root);ch=ch[ch.alternative.gt(0)].reset_index(drop=True)
    an=pd.read_csv(root/'r07_private/same_visit_anchor_pairs.csv');rep=pd.read_csv(root/'r07_private/same_visit_outcomes.csv')
    r=an.ratio.to_numpy()[np.random.default_rng(20261226).permutation(len(an))]
    assert (len(src),len(ch),len(rep),len(r))==(2219,1179,733,8070)
    CTX=(src,{'Chile':ch,'NHANES III':rep},r[:3228],r[3228:6456])
    allr=[];alls=[];allc=[];checks=0;tm=time.time()
    with ProcessPoolExecutor(max_workers=4,mp_context=get_context('fork')) as ex:
        for i,(rr,ss,cc,k) in enumerate(ex.map(run,range(20261001,20261041)),1):
            allr+=rr;alls+=ss;allc+=cc;checks+=int(k)
            if i%5==0 or i==1:print('completed',i,'seeds',round(time.time()-tm,1),flush=True)
    for name,rows,keys in [('decision',allr,['model','cohort','n','level','method']),('radius',alls,['model','cohort','n','radius']),('critical',allc,['cohort','n'])]:
        d=pd.DataFrame(rows);d.to_csv(out/f'r10_{name}_splits.csv',index=False);d.groupby(keys).agg(**{c:(c,'mean') for c in d.columns if c not in keys+['seed']},seeds=('seed','size')).reset_index().to_csv(out/f'r10_{name}_aggregate.csv',index=False)
    (out/'r10_clinical_QA.json').write_text(json.dumps(dict(source_n=len(src),paired_n=len(ch)+len(rep),anchor_n=len(an),seeds=40,checks=checks,comparison_rows=len(allr),radius_rows=len(alls),critical_rows=len(allc),elapsed=time.time()-tm),indent=2))
if __name__=='__main__': main()
