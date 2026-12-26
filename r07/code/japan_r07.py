"""R07 additional independent Japan obesity outpatient clinic clinical sensitivity.
Source NHANES J only, frozen R06 A4, Q4, B4 parameterizations.
No target fitting, no target individual rows exported or fasting hours invented.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import argparse, hashlib, json, pathlib, time, sys
import numpy as np, pandas as pd, pyreadstat
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
from pathlib import Path
SRC=None
TARGET=None
QC=None
VECS=None
CONTEXT=None
MODELS=('A4','Q4','B4')
METS=['coverage','width','interval_score','mae','rmse']
VECT_METRICS=['coverage','width','interval_score','mae','squared_error']
def load_target(sav):
    SHA='9a2e72edc13577c08cd21728f8c19f70d8731712a6b31292ec7686f6f82d5fe9'
    assert hashlib.sha256(sav.read_bytes()).hexdigest()==SHA
    df=pd.read_excel(sav,sheet_name='data')
    assert len(df)==149 and df.No.is_unique
    valid=df.age.ge(20)&df.sex.isin([1,2])&df.DM.isin([0,1])&(df[['BMI','GLU','TG','HbA1cNGSP']]>0).all(axis=1)&df.HbA1cNGSP.between(3,20)
    assert valid.sum()==147
    x=pd.DataFrame({'RIDAGEYR':df.age.clip(upper=80),'BMXBMI':df.BMI,'LBXGLU':df.GLU,'LBXTR':df.TG,'LBXGH':df.HbA1cNGSP,'case':df.DM.eq(1),'sex':df.sex,'strict':valid})
    x=x.loc[valid].reset_index(drop=True)
    q={'raw_records':len(df),'complete_positive_adult_20plus':147,'plausible_records':147,'excluded_age_lt20':2,'strict_diabetes_count':int(x.case.sum()),'strict_non_diabetes_count':int((~x.case).sum()),'source_file_sha256':SHA,
       'exact_duplicate_rows_on_analysis_fields':int(x.duplicated().sum()),'unique_pseudonymous_serial_count':int(df.No.nunique()),'age_range_source':[float(df.age.min()),float(df.age.max())],
       'documented_units':'PLOS ONE 2021 Table 1: fasting glucose and TG mg/dL, HbA1c %; no conversion required',
       'clinical_group':'Patients attending obesity outpatient clinic, Osaka Japan 2013–2019; clinically selected, not population sample; DM status defined using FPG/casual glucose/HbA1c criteria in study.',
       'published_n_note':'Source abstract says 148 patients, Table 1 exactly 149 as supplemental workbook, R07 applies source adults age>=20 eligibility to 147; document discrepancy without changing rows.',
       'fasting_hours':'fasting blood collection protocol; individual duration not given; never inserted',
       'source_dataset':'https://doi.org/10.1371/journal.pone.0245678.s001','source_study':'https://doi.org/10.1371/journal.pone.0245678','license':'CC BY'}
    return x,q
def run_seed(seed):
    from audit_r05 import make_model,build
    from experiment_r06 import Ensemble,existing_hull,scores
    from certified_bands_r05 import FEATURES
    src,d=CONTEXT
    X=d[FEATURES[:-1]].to_numpy(float);g=X[:,2];y=d.LBXGH.to_numpy(float)
    strict=d.strict.to_numpy();case=d.case.to_numpy()
    configs={'strict_all':strict,'strict_diabetes':strict&case,'strict_control':strict&~case,'strict_male':strict&d.sex.eq(1).to_numpy(),'strict_female':strict&d.sex.eq(2).to_numpy()}
    output=[];data={}
    for mod in MODELS:
        if mod=='A4':
            par=make_model(src,seed,'affine_full')
            band,off,p=build(d,'affine_full',par);ll,uu=band.evaluate(g,0);ll+=off;uu+=off
            sl,su=existing_hull(d,'affine_full',par,g,.05,.05)
        else:
            m=Ensemble(src,seed,'qrf5' if mod=='Q4' else 'boost5',FEATURES[:-1]);ll,uu,p=m.clean(X);sl,su=m.hull(X,g,.05,.05)
        assert np.isfinite(ll).all() and np.isfinite(uu).all() and np.all(uu>=ll)
        assert np.all(sl<=ll+1e-8) and np.all(su>=uu-1e-8)
        for sc,l,u in [('clean',ll,uu),('fixed5_hypothetical',sl,su)]:
            arr=scores(y,l,u,p);data[(mod,sc)]=arr
            for grp,msk in configs.items():
                values=arr[msk].mean(0);values[-1]=np.sqrt(values[-1]);output.append([seed,mod,sc,grp,int(msk.sum()),*values])
    return output,data
def save_tables(out,R,A,n,d):
    t=pd.DataFrame(R,columns=['seed','model','scenario','group','n']+METS)
    t.to_csv(out/'japan_splits.csv',index=False,float_format='%.9g')
    agg=[]
    for k,dt in t.groupby(['model','scenario','group','n']):
        for met in METS:
            v=dt[met]
            agg.append((*k,met,v.mean(),v.quantile(.025),v.quantile(.975),v.std(ddof=1)))
    pd.DataFrame(agg,columns=['model','scenario','group','n','metric','mean_over_source_splits','split_p025','split_p975','split_sd']).to_csv(out/'japan_aggregate.csv',index=False,float_format='%.9g')
    diff=[]
    for k,sub in t.groupby(['scenario','group','n']):
        p=sub.pivot(index='seed',columns='model',values=METS)
        for mod in ['Q4','B4']:
            for met in METS:
                v=p[met][mod]-p[met]['A4']
                diff.append((*k,mod+'_minus_A4',met,v.mean(),v.quantile(.025),v.quantile(.975),int((v>0).sum()),int((v<0).sum())))
    pd.DataFrame(diff,columns=['scenario','group','n','contrast','metric','paired_split_mean','paired_split_p025','paired_split_p975','positive_splits','negative_splits']).to_csv(out/'japan_paired_split_contrasts.csv',index=False,float_format='%.9g')
    # Bootstrap case/control strata separately at fixed n, 2000 replications.
    # Source-split average participant metric; no model refitting in this conditional target bootstrap.
    rng=np.random.default_rng(20261227);strict=d.strict.to_numpy();case=d.case.to_numpy()
    samples={}
    ci=np.flatnonzero(strict&case);co=np.flatnonzero(strict&~case)
    samples['strict_diabetes']=rng.choice(ci,size=(2000,len(ci)),replace=True)
    samples['strict_control']=rng.choice(co,size=(2000,len(co)),replace=True)
    samples['strict_all']=np.column_stack([samples['strict_diabetes'],samples['strict_control']])
    b=[]
    def add(key,arr):
        for grp,ix in samples.items():
            m=arr[ix].mean(axis=1)
            for j,metric in enumerate(VECT_METRICS):
                mb=m[:,j]
                b.append((*key,grp,ix.shape[1],metric,float(np.mean(mb)),float(np.quantile(mb,.025)),float(np.quantile(mb,.975))))
    for k,arr in A.items():add(k,arr/n)
    for sc in ('clean','fixed5_hypothetical'):
        for mod in ('Q4','B4'):
            add((mod+'_minus_A4',sc),(A[(mod,sc)]-A[('A4',sc)])/n)
    pd.DataFrame(b,columns=['model_or_contrast','scenario','group','n','metric','bootstrap_mean','bootstrap_p025','bootstrap_p975']).to_csv(out/'japan_target_bootstrap.csv',index=False,float_format='%.9g')
def main(a):
    global CONTEXT
    sys.path.insert(0,str(a.r06_code))
    from official_audit import source_cohort
    src=source_cohort(a.source_J);assert len(src)==2219
    d,q=load_target(a.sav);q['source_n']=len(src);q['source_splits']=a.splits
    for group,mask in [('all',d.strict),('diabetes',d.strict&d.case),('control',d.strict&~d.case)]:
        z=d[mask]
        q[group]={'n':len(z),'fasting_glucose_outside_source_range_n':int((~z.LBXGLU.between(src.LBXGLU.min(),src.LBXGLU.max())).sum())}
    a.out.mkdir(parents=True,exist_ok=True);(a.out/'japan_cohort_QA.json').write_text(json.dumps(q,indent=2))
    CONTEXT=(src,d);R=[];A={};start=time.monotonic()
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as e:
        for n,(rows,vecs) in enumerate(e.map(run_seed,range(20261001,20261001+a.splits),chunksize=1),1):
            R+=rows
            for k,v in vecs.items():
                if k not in A:A[k]=v.copy()
                else:A[k]+=v
            if n%10==0 or n==1: print('Completed',n,'/',a.splits,'seconds',round(time.monotonic()-start,1),flush=True)
    save_tables(a.out,R,A,n,d);(a.out/'japan_run_QA.json').write_text(json.dumps({'completed_splits':n,'first_seed':20261001,'last_seed':20261001+n-1,'n_rows_split_metrics':len(R),'elapsed_seconds':time.monotonic()-start,'source_only_fit_calibration':True,'target_no_refit':True,'exact_hull_clean_containment_asserted':True,'bootstrap_replications':2000,'bootstrap_case_control_stratified':True,'participant_level_outputs_written':False},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--r06-code',type=Path,required=True);p.add_argument('--source-J',type=Path,required=True);p.add_argument('--sav',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=2);p.add_argument('--splits',type=int,default=200); main(p.parse_args())
