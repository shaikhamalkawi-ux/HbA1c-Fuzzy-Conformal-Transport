"""Incremental frozen-source R07 clean benchmark on NHANES III second-exam panel.
Only aggregate-by-split and aggregate-by-subgroup rows are saved. The bootstrap
is descriptive for this selected sample, conditional on fixed source fits and an
IID resampling thought experiment; not a complex-survey design CI.
"""
import argparse, json, time
from pathlib import Path
import numpy as np, pandas as pd
from experiment_r06 import MOD, Ensemble, scores
from official_audit import source_cohort
from certified_bands_r05 import FEATURES
from audit_r05 import make_model, build

MET=['coverage','width','interval_score','mae','rmse']

def main(root,out,splits,workers):
    out.mkdir(parents=True,exist_ok=True)
    src=source_cohort(root/'R06_work/J')
    d=pd.read_csv(root/'r07_private/all_second_exam_outcomes.csv')
    assert len(src)==2219 and len(d)==739
    X=d[FEATURES].to_numpy(float);g=d.LBXGLU.to_numpy(float);y=d.LBXGH.to_numpy(float)
    age=d.RIDAGEYR.to_numpy(float);method=d.hba1c_method.to_numpy();sex=d.RIAGENDR.to_numpy()
    groups={'all':np.ones(len(d),bool),'20-39':age<40,'40-64':(age>=40)&(age<65),'65+':age>=65,
            'method1_Diamat1':method==1,'method2_Diamat2':method==2,'method3_Diamat3':method==3,
            'method4_affinity':method==4,'male':sex==1,'female':sex==2,'glucose<100':g<100,
            'glucose100-125':(g>=100)&(g<126),'glucose>=126':g>=126}
    groups={k:v for k,v in groups.items() if v.sum()>=20}
    global CTX
    CTX=src,d,X,g,y,groups
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp
    seeds=range(20261001,20261001+splits)
    start=time.time(); rows=[]; per={}
    if workers>1:ex=ProcessPoolExecutor(max_workers=workers,mp_context=mp.get_context('fork'));rr=ex.map(run,seeds,chunksize=1)
    else:ex=None;rr=map(run,seeds)
    for i,(r,p) in enumerate(rr,1):
        rows+=r
        for m,v in p.items():
            if m not in per:per[m]=np.zeros_like(v)
            per[m]+=v
        if i%10==0 or i==1:print('completed',i,'of',splits,'seed splits',round(time.time()-start,2),'s',flush=True)
    if ex:ex.shutdown()
    frame=pd.DataFrame(rows,columns=['seed','model','group','n']+MET)
    frame.to_csv(out/'nhanes3_clean_splits.csv',index=False,float_format='%.9g')
    ag=frame.groupby(['model','group','n'])[MET].mean().reset_index()
    ag.to_csv(out/'nhanes3_clean_aggregate.csv',index=False,float_format='%.9g')
    # Compute paired contrasts based on 100 source-seed averages, not repeated-split independence.
    # 2000 fixed bootstrap resamples within selected panel; interpretation conditional on fits and iid resampling.
    rng=np.random.default_rng(11202612);B=2000
    R=[];base=per['affine_fasting']/splits
    for m,arr in sorted(per.items()):
        meanarr=arr/splits
        for name,mask in groups.items():
            ia=np.flatnonzero(mask);resamples=rng.choice(ia,size=(B,len(ia)),replace=True)
            # Last column is per-person squared error not averaged RMSE, so omit from contrasts.
            for j,metric in enumerate(MET[:-1]):
                for contrast,data in [('level',meanarr[:,j]),('minus_A5',meanarr[:,j]-base[:,j])]:
                    sam=data[resamples].mean(axis=1)
                    R.append([m,name,len(ia),metric,contrast,float(data[ia].mean()),float(np.quantile(sam,.025)),float(np.quantile(sam,.975))])
    pd.DataFrame(R,columns=['model','group','n','metric','contrast','estimate','boot_p025','boot_p975']).to_csv(out/'nhanes3_clean_bootstrap_descriptive.csv',index=False,float_format='%.9g')
    assert len(frame)==len(MOD)*len(groups)*splits
    assert frame[['coverage','width','interval_score','mae','rmse']].notna().all().all()
    assert frame.coverage.between(0,1).all() and frame.width.ge(0).all()
    q={'target_n':len(d),'source_n':len(src),'source_seeds':[20261001,20261000+splits],'models':MOD,'group_counts':{k:int(v.sum()) for k,v in groups.items()},'split_rows':len(frame),'aggregate_rows':len(ag),'bootstrap_rows':len(R),'bootstrap_draws':B,'bootstrap_label':'conditional descriptive IID resampling of selected-panel observations; no complex-survey population inference; not repeated-split standard error','fit_source_only':True,'elapsed_seconds':time.time()-start}
    (out/'nhanes3_clean_QA.json').write_text(json.dumps(q,indent=2)+'\n')
    print(ag.query("group=='all'").to_string(index=False))
    print(q,flush=True)

def run(seed):
    src,d,X,g,y,groups=CTX
    rows=[];per={}
    for m in MOD:
        if m in ('qrf5','boost5'):
            l,u,p=Ensemble(src,seed,m).clean(X)
        else:
            par=make_model(src,seed,m);band,off,p=build(d,m,par)
            l,u=band.evaluate(g,0);l+=off;u+=off
        assert len(l)==len(y) and np.all(l<=u)
        vals=scores(y,l,u,p)
        per[m]=vals
        for name,mask in groups.items():
            v=vals[mask].mean(axis=0);v[-1]=np.sqrt(v[-1])
            rows.append([seed,m,name,int(mask.sum()),*v])
    return rows,per

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--root',required=True);ap.add_argument('--out',required=True);ap.add_argument('--splits',type=int,default=100)
    ap.add_argument('--workers',type=int,default=2);a=ap.parse_args()
    main(Path(a.root),Path(a.out),a.splits,a.workers)
