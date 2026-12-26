"""Frozen source splits; new actual-pair certificate and direct ordinal benchmark.
No target outcome or report used to choose confidence thresholds or contracts.
"""
import json,sys,time
from pathlib import Path
import numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.tree import DecisionTreeClassifier
from risk_budget_r07 import source_cohort,chile,split,fit,calibration,rankq,FEATURES
from benchmark_r09 import observed
from decision_r10 import label,singleton
from directional_r11 import cells_for,critical,image,safe
from run_decision_r10 import image as original_image
CTX=None
CONTRACTS=[(0,0),(.025,.025),(.0436,.0436),(.05,.05),(.10,.10),(.20,.20),(.025,.10),(.10,.025),(.05,.20),(.20,.05)]
def counts(mask,y):
    hit=(mask&label(y))>0;issued=singleton(mask);wrong=issued&~hit
    return dict(n=len(y),issued=int(issued.sum()),wrong=int(wrong.sum()),covered=int(hit.sum()),yield_rate=issued.mean(),joint_wrong=wrong.mean(),conditional_wrong=wrong.sum()/issued.sum() if issued.any() else np.nan,category_coverage=hit.mean())
def point(probs,cut):
    return np.where(probs.max(axis=1)>=cut,1<<probs.argmax(axis=1),0).astype(np.uint8)
def cset(probs,q):
    return ((probs>=1-q)*np.array([1,2,4])).sum(axis=1).astype(np.uint8)
def run(seed):
    src,targets,dev,calr=CTX;rng=np.random.default_rng(seed+1100)
    fi,ti,ci=split(src,seed);tune=src.iloc[ti];cal=src.iloc[ci]
    X=src[FEATURES].to_numpy();Y=np.digitize(src.LBXGH,[5.7,6.5]);ts=tune.LBXGLU.to_numpy()*(1+rng.choice(dev,len(tune)));cs=cal.LBXGLU.to_numpy()*(1+rng.choice(calr,len(cal)))
    tx=observed(tune,ts)[FEATURES].to_numpy();cx=observed(cal,cs)[FEATURES].to_numpy()
    rows=[];margins=[];checks=0;basechecks=0;near=0
    fitcls={}
    for name,model in [('logistic',make_pipeline(StandardScaler(),LogisticRegression(max_iter=1000))),('tree_class',DecisionTreeClassifier(max_depth=5,min_samples_leaf=40,random_state=seed))]:
        model.fit(X[fi],Y[fi]);assert list(model.classes_)==[0,1,2]
        tp=model.predict_proba(tx);cp=model.predict_proba(cx);fitcls[name]=(model,tp,cp)
        for cohort,d in targets.items():
            y=d.LBXGH.to_numpy();p=model.predict_proba(observed(d,d.alternative.to_numpy())[FEATURES].to_numpy())
            for lev in [.8,.9,.95]:
                q=rankq(1-cp[np.arange(len(ci)),Y[ci]],lev)
                rows.append(dict(seed=seed,cohort=cohort,method=name+'_conformal',level=lev,a=np.nan,b=np.nan,source_yield=np.nan,**counts(cset(p,q),y)))
            for target in [.05,.1,.2,.4,.6,.8,1.]:
                cut=np.quantile(tp.max(axis=1),1-target,method='higher') if target<1 else 0
                rows.append(dict(seed=seed,cohort=cohort,method=name+'_confidence',level=target,a=np.nan,b=np.nan,source_yield=np.mean(tp.max(axis=1)>=cut),**counts(point(p,cut),y)))
    for m in ['affine_fasting','tree_cqr']:
        f=fit(src,fi,m,seed)
        for lev in [.8,.9,.95]:
            p=calibration(cal,f,m,round(1-lev,8));assert p is not None
            tc=cells_for(tune,m,p);tcert=critical(tc,ts)
            for cohort,d in targets.items():
                y=d.LBXGH.to_numpy();v=d.alternative.to_numpy();dc=cells_for(d,m,p);cert=critical(dc,v)
                base,ar,at,br,bt=cert
                if lev==.9:
                    elig=singleton(base)
                    margins.append(dict(seed=seed,model=m,cohort=cohort,n=len(d),initial=int(elig.sum()),right_0436=int((elig&(ar<=.0436)).sum()),left_0436=int((elig&(br<=.0436)).sum()),either_0436=int((elig&(np.minimum(ar,br)<=.0436)).sum()),right_attained=int((elig&np.isfinite(ar)&at).sum()),left_attained=int((elig&np.isfinite(br)&bt).sum())))
                pp={name:mod.predict_proba(observed(d,v)[FEATURES].to_numpy()) for name,(mod,tp,cp) in fitcls.items()}
                for a,b in CONTRACTS:
                    direct=original_image(d,m,p,v,a,b,y)[0];oracle=image(dc,v,a,b)
                    assert np.array_equal(direct,oracle),(seed,m,cohort,lev,a,b)
                    basechecks+=len(d)
                    away=(np.abs(ar-a)>1e-10)&(np.abs(br-b)>1e-10)
                    expected=safe(cert,a,b);assert np.array_equal(expected[away],singleton(direct)[away]),(seed,m,cohort,lev,a,b)
                    checks+=int(away.sum());near+=int((~away).sum())
                    sy=float(safe(tcert,a,b).mean())
                    rows.append(dict(seed=seed,cohort=cohort,method=m+'_certificate',level=lev,a=a,b=b,source_yield=sy,**counts(direct,y)))
                    # Matching thresholds on tune only; ties may prevent identical source yield.
                    if lev==.9 and (a,b) in [(0,0),(.0436,.0436),(.025,.10),(.10,.025)]:
                        for name,(mod,tp,cp) in fitcls.items():
                            cut=np.inf if sy==0 else np.quantile(tp.max(axis=1),1-sy,method='higher')
                            rows.append(dict(seed=seed,cohort=cohort,method=name+'_matched_'+m,level=lev,a=a,b=b,source_yield=np.mean(tp.max(axis=1)>=cut),**counts(point(pp[name],cut),y)))
    return rows,margins,checks,basechecks,near
def main():
    global CTX
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);src=source_cohort(root/'R06_work/J');ch=chile(root);ch=ch[ch.alternative.gt(0)].reset_index(drop=True)
    an=pd.read_csv(root/'r07_private/same_visit_anchor_pairs.csv');rep=pd.read_csv(root/'r07_private/same_visit_outcomes.csv')
    r=an.ratio.to_numpy()[np.random.default_rng(20261226).permutation(len(an))]
    assert (len(src),len(ch),len(rep),len(r))==(2219,1179,733,8070)
    CTX=(src,{'Chile':ch,'NHANES III':rep},r[:3228],r[3228:6456])
    tm=time.time();rows=[];ms=[];k=b=n=0
    with ProcessPoolExecutor(max_workers=4,mp_context=get_context('fork')) as ex:
        for i,(rr,mm,kk,bb,nn) in enumerate(ex.map(run,range(20261001,20261041)),1):
            rows+=rr;ms+=mm;k+=kk;b+=bb;n+=nn
            if i%5==0 or i==1:print(i,'splits',round(time.time()-tm,1),flush=True)
    d=pd.DataFrame(rows);d.to_csv(out/'r11_decision_splits.csv',index=False)
    keys=['cohort','method','level','a','b'];g=d.groupby(keys,dropna=False).agg(n=('n','sum'),issued=('issued','sum'),wrong=('wrong','sum'),covered=('covered','sum'),source_yield=('source_yield','mean'),seeds=('seed','size')).reset_index()
    g['yield_rate']=g.issued/g.n;g['joint_wrong']=g.wrong/g.n;g['conditional_wrong']=g.wrong/g.issued.replace(0,np.nan);g['category_coverage']=g.covered/g.n;g.to_csv(out/'r11_decision_aggregate.csv',index=False)
    m=pd.DataFrame(ms);m.to_csv(out/'r11_margin_splits.csv',index=False);m.groupby(['model','cohort']).sum(numeric_only=True).drop(columns=['seed']).reset_index().to_csv(out/'r11_margin_aggregate.csv',index=False)
    (out/'r11_clinical_QA.json').write_text(json.dumps(dict(source_n=len(src),actual_paired_n=len(rep)+len(ch),anchor_n=len(an),splits=40,rows=len(d),exact_mask_comparisons=b,critical_checks=k,near_event_excluded=n,elapsed=time.time()-tm,failures=0),indent=2))
if __name__=='__main__':main()
