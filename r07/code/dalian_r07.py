"""Independent Dalian community biochemical-domain frozen source audit.
R07 target eligibility specified before model evaluation; no fitted target information.
Raw published original was 10,300 participants; never export individual rows.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import argparse, hashlib, json, time, sys
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
from pathlib import Path
CONTEXT=None
SHA='3492438683ca4958d40dbb22e05c301d0809824ae749c8d8a287e5661ba0f6b6'
MODELS=('A4','Q4','B4')
METS=['coverage','width','interval_score','mae','rmse']
VM=['coverage','width','interval_score','mae','squared_error']
def load_target(xls):
    assert hashlib.sha256(xls.read_bytes()).hexdigest()==SHA
    df=pd.read_excel(xls,sheet_name='Sheet1')
    assert len(df)==10300 and df.number.is_unique
    original_missing={}
    for c in ['FPG','2hPG','HbA1c','BMI','TG']:
        z=pd.to_numeric(df[c],errors='coerce')
        original_missing[c]={'missing_original':int(df[c].isna().sum()),'nonnumeric_nonmissing':int((df[c].notna()&z.isna()).sum())}
        df[c]=z
    # Prespecified R07 gate (same HbA1c plausibility band as Bangladesh): numeric positive age>=40 and <=90,
    # known sex and positive BMI/FPG/TG, HbA1c in [3,20] percent. Nonnumeric/censored values unfilled.
    # Target phenotype groups defined from original codebook but only for reporting, not fitting/eligibility.
    complete=df.age.between(40,90)&df.sex.isin([1,2])&(df[['BMI','FPG','TG','HbA1c']]>0).all(axis=1)
    valid=complete&df.HbA1c.between(3,20)
    assert valid.sum()==10178 and int((valid&df.fundus.isin([1,2])).sum())==8367
    x=pd.DataFrame({'RIDAGEYR':df.age.clip(upper=80),'BMXBMI':df.BMI,'LBXGLU':df.FPG*18.018,'LBXTR':df.TG*88.57,'LBXGH':df.HbA1c,'postload_glucose':df['2hPG']*18.018,'group':df['glucose group'],'sex':df.sex,'fundus_eligible':df.fundus.isin([1,2])})
    x=x.loc[valid].reset_index(drop=True)
    x['group']=x.group.astype('int64')
    q={'raw_records':len(df),'raw_unique_participant_keys':int(df.number.nunique()),'positive_numeric_core':int(complete.sum()),'plausible_biochemical_records':len(x),
       'raw_fundus_1_or_2_records':int(df.fundus.isin([1,2]).sum()),'core_with_gradable_fundus_proxy_records':int(x.fundus_eligible.sum()),
       'published_analytic_n':8391,'fundus_note':'8367 biochemical QC and fundus-code1/2 intersection is a proxy, not exact published 8391 analytic domain; additional paper-specific exclusions unavailable.',
       'plausibility_exclusions_among_complete':int((complete&~valid).sum()),'plausibility_excluded_hba1c_values_pct':df.loc[complete&~valid,'HbA1c'].tolist(),
       'field_missingness':original_missing,'source_xls_sha256':SHA,'source_rar_sha256':'24e8a9dc34af784ef970259ffe3adc16970e1f74f481a3e3d406dd9a513aaed3',
       'group_counts':{'PDM':int(x.group.eq(1).sum()),'NGT':int(x.group.eq(2).sum()),'IGR':int(x.group.eq(3).sum()),'NDM':int(x.group.eq(4).sum())},
       'source_dataset':'https://doi.org/10.1371/journal.pone.0166597.s001','source_study':'https://doi.org/10.1371/journal.pone.0166597','license':'CC BY (PLOS ONE)',
       'documented_units':'Workbook Sheet2 explicitly FPG/2hPG and TG in mmol/L, HbA1c %. FPG *18.018 and TG *88.57 to mg/dL; paper Methods confirm >=8h overnight protocol and collection/assays, individual fasting duration absent.',
       'protocol':'Venous glucose hexokinase; HbA1c HPLC; TG phosphoglycerol oxidase; two Dalian communities 2011; no individual fasting hours or design fields.',
       'postload_note':'75g OGTT except previously diagnosed participants had standardized steamed bread meal; distinct physiological challenge, not measurement error; not used as prediction feature.',
       'cohort_scope':'Unweighted source-published biochemical records; not national inference; no sampling design/weights.'}
    return x,q
def masks(d):
    n=len(d); a=d.RIDAGEYR.to_numpy(); g=d.group.to_numpy()
    return {'biochemical_all':np.ones(n,bool),'gradable_fundus_proxy':d.fundus_eligible.to_numpy(),
            'PDM':g==1,'NGT':g==2,'IGR':g==3,'NDM':g==4,
            'male':d.sex.eq(1).to_numpy(),'female':d.sex.eq(2).to_numpy(),
            '40_64':a<65,'65_plus':a>=65}
def run_seed(seed):
    from audit_r05 import make_model,build
    from experiment_r06 import Ensemble,scores
    from certified_bands_r05 import FEATURES
    src,d,configs=CONTEXT
    X=d[FEATURES[:-1]].to_numpy(float);g=X[:,2];y=d.LBXGH.to_numpy(float)
    output=[];data={}
    for mod in MODELS:
        if mod=='A4':
            par=make_model(src,seed,'affine_full');band,off,p=build(d,'affine_full',par);ll,uu=band.evaluate(g,0);ll+=off;uu+=off
        else:
            m=Ensemble(src,seed,'qrf5' if mod=='Q4' else 'boost5',FEATURES[:-1]);ll,uu,p=m.clean(X)
        assert np.isfinite(ll).all() and np.isfinite(uu).all() and np.all(uu>=ll)
        arr=scores(y,ll,uu,p);data[mod]=arr
        for grp,msk in configs.items():
            values=arr[msk].mean(0);values[-1]=np.sqrt(values[-1]);output.append([seed,mod,'clean',grp,int(msk.sum()),*values])
    return output,data
def aggregate(out,R,A,n,d,configs):
    t=pd.DataFrame(R,columns=['seed','model','scenario','group','n']+METS);t.to_csv(out/'dalian_splits.csv',index=False,float_format='%.9g')
    agg=[]
    for k,dt in t.groupby(['model','scenario','group','n']):
        for met in METS:
            v=dt[met];agg.append((*k,met,v.mean(),v.quantile(.025),v.quantile(.975),v.std(ddof=1)))
    pd.DataFrame(agg,columns=['model','scenario','group','n','metric','mean_over_source_splits','split_p025','split_p975','split_sd']).to_csv(out/'dalian_aggregate.csv',index=False,float_format='%.9g')
    diff=[]
    for k,sub in t.groupby(['scenario','group','n']):
        p=sub.pivot(index='seed',columns='model',values=METS)
        for mod in ['Q4','B4']:
            for met in METS:
                v=p[met][mod]-p[met]['A4'];diff.append((*k,mod+'_minus_A4',met,v.mean(),v.quantile(.025),v.quantile(.975),int((v>0).sum()),int((v<0).sum())))
    pd.DataFrame(diff,columns=['scenario','group','n','contrast','metric','paired_split_mean','paired_split_p025','paired_split_p975','positive_splits','negative_splits']).to_csv(out/'dalian_paired_split_contrasts.csv',index=False,float_format='%.9g')
    # Conditional target-person bootstrap (no design inference); 2000 replications, preserve 4 phenotype stratum counts.
    rng=np.random.default_rng(20261227);bootstrap=[]
    evalv={m:A[m]/n for m in MODELS}
    evalv.update({m+'_minus_A4':evalv[m]-evalv['A4'] for m in ('Q4','B4')})
    g=d.group.to_numpy()
    for grp in ['biochemical_all','gradable_fundus_proxy','PDM','NGT','IGR','NDM']:
        mask=configs[grp];idxs=[np.flatnonzero(mask&(g==k)) for k in (1,2,3,4) if np.any(mask&(g==k))]
        totals={m:[] for m in evalv}
        for _ in range(20):
            ix=np.column_stack([rng.choice(c,size=(100,len(c)),replace=True) for c in idxs])
            for m,arr in evalv.items():totals[m].append(arr[ix].mean(1))
        for m,z in totals.items():
            v=np.concatenate(z)
            for j,metric in enumerate(VM):
                b=v[:,j];bootstrap.append((m,'clean',grp,int(mask.sum()),metric,b.mean(),np.quantile(b,.025),np.quantile(b,.975)))
    pd.DataFrame(bootstrap,columns=['model_or_contrast','scenario','group','n','metric','bootstrap_mean','bootstrap_p025','bootstrap_p975']).to_csv(out/'dalian_target_bootstrap.csv',index=False,float_format='%.9g')
def main(a):
    global CONTEXT
    sys.path.insert(0,str(a.r06_code))
    from official_audit import source_cohort
    src=source_cohort(a.source_J);assert len(src)==2219
    d,q=load_target(a.xls);cfg=masks(d);q['source_n']=len(src);q['planned_source_splits']=a.splits
    q['phenotype_subgroups']={}
    for grp,msk in cfg.items():
        z=d[msk];r=(z.postload_glucose/z.LBXGLU-1).dropna();q['phenotype_subgroups'][grp]={'n':len(z),'positive_postload_n':int(z.postload_glucose.gt(0).sum()),'postload_ratio_minus_1_median':float(r.median()),'p025_p975':r.quantile([.025,.975]).tolist(),'fasting_glucose_outside_source_minmax_n':int((~z.LBXGLU.between(src.LBXGLU.min(),src.LBXGLU.max())).sum())}
    a.out.mkdir(parents=True,exist_ok=True);(a.out/'dalian_cohort_QA.json').write_text(json.dumps(q,indent=2));CONTEXT=(src,d,cfg);R=[];A={};start=time.monotonic()
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as e:
        for n,(rows,vecs) in enumerate(e.map(run_seed,range(20261001,20261001+a.splits),chunksize=1),1):
            R+=rows
            for k,v in vecs.items():
                if k not in A:A[k]=v.copy()
                else:A[k]+=v
            if n%10==0 or n==1:print('Completed',n,'/',a.splits,'seconds',round(time.monotonic()-start,1),flush=True)
    aggregate(a.out,R,A,n,d,cfg);(a.out/'dalian_run_QA.json').write_text(json.dumps({'completed_splits':n,'first_seed':20261001,'last_seed':20261001+n-1,'n_rows_split_metrics':len(R),'elapsed_seconds':time.monotonic()-start,'source_only_fit_calibration':True,'target_no_refit':True,'bootstrap_replications':2000,'bootstrap_phenotype_stratified_conditional_target_only':True,'participant_level_outputs_written':False},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--r06-code',type=Path,required=True);p.add_argument('--source-J',type=Path,required=True);p.add_argument('--xls',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=2);p.add_argument('--splits',type=int,default=100);main(p.parse_args())
