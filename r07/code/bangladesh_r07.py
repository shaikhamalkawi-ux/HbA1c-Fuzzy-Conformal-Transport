"""R07 additional independent Bangladesh clinical case-control sensitivity.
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
SHA='f6e4ef562955857d640f46fb5a6de6de7f764743291f1f3730d74553c77df3db'
MODELS=('A4','Q4','B4')
METS=['coverage','width','interval_score','mae','rmse']
VECT_METRICS=['coverage','width','interval_score','mae','squared_error']
def load_target(sav):
    assert hashlib.sha256(sav.read_bytes()).hexdigest()==SHA
    cols=['age','sex','BMI','g1_fastingBS','g2_ABF','triglycerides','hba1c','Diabetes_group']
    df,meta=pyreadstat.read_sav(sav,usecols=cols)
    assert len(df)==271
    complete_positive=(df.age.ge(20)&df.sex.isin([1,2])&df.Diabetes_group.isin([0,1])&(df[['BMI','g1_fastingBS','triglycerides','hba1c']]>0).all(axis=1))
    # Source Table 1 identifies HbA1c in percent. Two values 94 and 139 are impossible
    # as % on this scale, not guessed decimal corrections. Clinical data QC excludes both.
    plausible=complete_positive&df.hba1c.between(3,20)
    assert complete_positive.sum()==270 and plausible.sum()==268
    x=pd.DataFrame({'RIDAGEYR':df.age.clip(upper=80),'BMXBMI':df.BMI,'LBXGLU':df.g1_fastingBS*18.018,'LBXTR':df.triglycerides,'LBXGH':df.hba1c,'postprandial_glucose':df.g2_ABF*18.018,'case':df.Diabetes_group.eq(1),'sex':df.sex,'strict':plausible})
    x=x.loc[complete_positive].reset_index(drop=True)
    q={'raw_records':len(df),'complete_positive':int(complete_positive.sum()),'plausible_records':int(plausible.sum()),
       'missing_required_rows':int((~complete_positive).sum()),'out_of_bounds_hba1c_values_pct':df.loc[complete_positive&~plausible,'hba1c'].tolist(),'excluded_outlier_decimal_guess':False,
       'strict_case_count':int(x.loc[x.strict,'case'].sum()),'strict_control_count':int((~x.loc[x.strict,'case']).sum()),'source_file_sha256':SHA,
       'exact_duplicate_rows_on_analysis_fields':int(df[cols].duplicated().sum()),'age_range':[float(x.RIDAGEYR.min()),float(x.RIDAGEYR.max())],
       'documented_units':'Barman et al. 2024 Table 1: fasting & 2-h postprandial glucose mmol/L, TG mg/dL, HbA1c %; glucose *18.018 for mg/dL',
       'clinical_group':'case-control; no survey weights, not independent population sample',
       'postprandial_measurement_semantics':'postprandial vs fasting is distinct physiology, not same-assay or replicate error; not model feature',
       'fasting_hours':'NOT MEASURED; never substituted',
       'source_dataset':'https://doi.org/10.17632/2yxpv6s4d7.1','source_study':'https://doi.org/10.1371/journal.pgph.0002715','study_corrigendum':'https://doi.org/10.1371/journal.pgph.0006352','license':'CC BY 4.0'}
    return x,q
def run_seed(seed):
    from audit_r05 import make_model,build
    from experiment_r06 import Ensemble,existing_hull,scores
    from certified_bands_r05 import FEATURES
    src,d=CONTEXT
    X=d[FEATURES[:-1]].to_numpy(float);g=X[:,2];y=d.LBXGH.to_numpy(float)
    strict=d.strict.to_numpy();case=d.case.to_numpy()
    configs={'strict_all':strict,'strict_T2DM':strict&case,'strict_control':strict&~case,'strict_male':strict&d.sex.eq(1).to_numpy(),'strict_female':strict&d.sex.eq(2).to_numpy(),'raw_complete_all':np.ones(len(d),bool)}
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
    t.to_csv(out/'bangladesh_splits.csv',index=False,float_format='%.9g')
    agg=[]
    for k,dt in t.groupby(['model','scenario','group','n']):
        for met in METS:
            v=dt[met]
            agg.append((*k,met,v.mean(),v.quantile(.025),v.quantile(.975),v.std(ddof=1)))
    pd.DataFrame(agg,columns=['model','scenario','group','n','metric','mean_over_source_splits','split_p025','split_p975','split_sd']).to_csv(out/'bangladesh_aggregate.csv',index=False,float_format='%.9g')
    diff=[]
    for k,sub in t.groupby(['scenario','group','n']):
        p=sub.pivot(index='seed',columns='model',values=METS)
        for mod in ['Q4','B4']:
            for met in METS:
                v=p[met][mod]-p[met]['A4']
                diff.append((*k,mod+'_minus_A4',met,v.mean(),v.quantile(.025),v.quantile(.975),int((v>0).sum()),int((v<0).sum())))
    pd.DataFrame(diff,columns=['scenario','group','n','contrast','metric','paired_split_mean','paired_split_p025','paired_split_p975','positive_splits','negative_splits']).to_csv(out/'bangladesh_paired_split_contrasts.csv',index=False,float_format='%.9g')
    # Bootstrap case/control strata separately at fixed n, 2000 replications.
    # Source-split average participant metric; no model refitting in this conditional target bootstrap.
    rng=np.random.default_rng(20261227);strict=d.strict.to_numpy();case=d.case.to_numpy()
    samples={}
    ci=np.flatnonzero(strict&case);co=np.flatnonzero(strict&~case)
    samples['strict_T2DM']=rng.choice(ci,size=(2000,len(ci)),replace=True)
    samples['strict_control']=rng.choice(co,size=(2000,len(co)),replace=True)
    samples['strict_all']=np.column_stack([samples['strict_T2DM'],samples['strict_control']])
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
    pd.DataFrame(b,columns=['model_or_contrast','scenario','group','n','metric','bootstrap_mean','bootstrap_p025','bootstrap_p975']).to_csv(out/'bangladesh_target_bootstrap.csv',index=False,float_format='%.9g')
def main(a):
    global CONTEXT
    sys.path.insert(0,str(a.r06_code))
    from official_audit import source_cohort
    src=source_cohort(a.source_J);assert len(src)==2219
    d,q=load_target(a.sav);q['source_n']=len(src);q['source_splits']=a.splits
    for group,mask in [('all',d.strict),('T2DM',d.strict&d.case),('control',d.strict&~d.case)]:
        z=d[mask];r=z.postprandial_glucose/z.LBXGLU-1
        q[group]={'n':len(z),'postprandial_glucose_over_fasting_minus_one_median':float(r.median()),'p025_p975':r.quantile([.025,.975]).tolist(),'within_fixed5_fraction':float(r.between(-.05,.05).mean()),'fasting_glucose_outside_source_range_n':int((~z.LBXGLU.between(src.LBXGLU.min(),src.LBXGLU.max())).sum())}
    a.out.mkdir(parents=True,exist_ok=True);(a.out/'bangladesh_cohort_QA.json').write_text(json.dumps(q,indent=2))
    CONTEXT=(src,d);R=[];A={};start=time.monotonic()
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as e:
        for n,(rows,vecs) in enumerate(e.map(run_seed,range(20261001,20261001+a.splits),chunksize=1),1):
            R+=rows
            for k,v in vecs.items():
                if k not in A:A[k]=v.copy()
                else:A[k]+=v
            if n%10==0 or n==1: print('Completed',n,'/',a.splits,'seconds',round(time.monotonic()-start,1),flush=True)
    save_tables(a.out,R,A,n,d);(a.out/'bangladesh_run_QA.json').write_text(json.dumps({'completed_splits':n,'first_seed':20261001,'last_seed':20261001+n-1,'n_rows_split_metrics':len(R),'elapsed_seconds':time.monotonic()-start,'source_only_fit_calibration':True,'target_no_refit':True,'exact_hull_clean_containment_asserted':True,'bootstrap_replications':2000,'bootstrap_case_control_stratified':True,'participant_level_outputs_written':False},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--r06-code',type=Path,required=True);p.add_argument('--source-J',type=Path,required=True);p.add_argument('--sav',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=2);p.add_argument('--splits',type=int,default=200); main(p.parse_args())
