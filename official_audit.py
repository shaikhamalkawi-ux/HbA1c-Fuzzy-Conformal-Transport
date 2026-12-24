"""R03 official ENSANUT linkage and paired frozen-source audit. Aggregate output only."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from audit import cohort, quantile, bin_id, intervals, metrics, GROUPS, METHODS, EPS
from external_audit import continuum

KEY=['FOLIO_I','FOLIO_INT','ID_INT']
FILES={'blood':'toma_de_sangre_ensanut2020_diab_w.csv.csv.zip','anthro':'antropometria_ensanut2020_w.csv.csv.zip','adult':'adultos_vac_tab_ensanut2020_w.csv.csv.zip'}
FEATURES={'common':['RIDAGEYR','LBXGLU','LBXTR'],'full':['RIDAGEYR','BMXBMI','LBXGLU','LBXTR'],'extended':['RIDAGEYR','BMXBMI','LBXGLU','LBXTR','fasting_hours']}
def read(cache, name):
    path=Path(cache)/FILES[name]
    manifest=json.loads((Path(__file__).parent/'official_manifest.json').read_text())
    expected=next(m['sha256'] for m in manifest if m['filename']==path.name)
    if hashlib.sha256(path.read_bytes()).hexdigest()!=expected: raise ValueError('source fingerprint changed')
    with zipfile.ZipFile(path) as z:
        with z.open(path.name.removesuffix('.csv.zip')) as f:
            d=pd.read_csv(f,encoding='latin1',low_memory=False,dtype={k:str for k in KEY})
    if d[KEY].isna().any().any() or d.duplicated(KEY).any() or d.FOLIO_INT.duplicated().any(): raise ValueError('invalid link key')
    return d

def official_cohort(cache):
    b=read(cache,'blood');a=read(cache,'anthro');v=read(cache,'adult')
    cols=['H0302','H0303','an01_1','an01_2','an04_01','an04_02','an03','an05','an06']
    d=b.merge(a[KEY+cols],on=KEY,how='left',indicator=True,validate='one_to_one',suffixes=('','_a'))
    flow={'blood_rows':len(b),'anthropometry_rows':len(a),'adult_vaccine_tobacco_rows':len(v),
          'adult_exact_key_overlap':len(b.merge(v[KEY],on=KEY,validate='one_to_one'))}
    def gate(label,mask):
        nonlocal d
        d=d.loc[mask].copy();flow[label]=len(d)
    gate('linked_anthropometry',d._merge.eq('both'))
    if not ((d.H0302==d.H0302_a)&(d.H0303==d.H0303_a)&(d.Sexo==d.H0302)&(d.Edad==d.H0303)).all(): raise ValueError('age/sex mismatch')
    flow['linked_age_sex_agree']=len(d)
    gate('adult_age',d.Edad>=20)
    gate('positive_complete_lab',d[['HB1AC.Valor','valor.GLU_SUERO','valor.TRIG']].apply(pd.to_numeric,errors='coerce').gt(0).all(axis=1))
    gate('fasting_8_to_under_24',d.san04.between(8,23))
    gate('exclude_reported_pregnancy_or_unknown',~pd.to_numeric(d.an06,errors='coerce').isin([1,3,9]))
    gate('valid_anthropometry',d.an03.eq(1)&d.an05.eq(1)&d[['an01_1','an01_2','an04_01','an04_02']].gt(0).all(axis=1)&d[['an01_1','an01_2']].lt(222.22).all(axis=1)&d[['an04_01','an04_02']].lt(222.2).all(axis=1))
    # Official questionnaire calls for third reading at >=0.4 kg or >=1 cm;
    # released dataset contains only first two. Primary analysis excludes discrepant pairs.
    d['replicate_ok']=(abs(d.an01_1-d.an01_2)<.4-1e-10)&(abs(d.an04_01-d.an04_02)<1-1e-10)
    flow['replicate_discrepant']=int((~d.replicate_ok).sum())
    d['BMXBMI']=d[['an01_1','an01_2']].mean(axis=1)/(d[['an04_01','an04_02']].mean(axis=1)/100)**2
    d=d.rename(columns={'Edad':'RIDAGEYR','valor.GLU_SUERO':'LBXGLU','valor.TRIG':'LBXTR','HB1AC.Valor':'LBXGH','san04':'fasting_hours','ponde_g20':'survey_weight'})
    d.RIDAGEYR=d.RIDAGEYR.clip(upper=80)
    # Preserve relaxed replicate sensitivity cohort separately, no records published.
    cols=['RIDAGEYR','BMXBMI','LBXGLU','LBXTR','LBXGH','fasting_hours','survey_weight']
    relaxed=d[cols].apply(pd.to_numeric,errors='raise')
    gate('eligible_primary',d.replicate_ok)
    x=d[cols].apply(pd.to_numeric,errors='raise')
    flow['age_groups']=[int((x.RIDAGEYR<40).sum()),int(((x.RIDAGEYR>=40)&(x.RIDAGEYR<65)).sum()),int((x.RIDAGEYR>=65).sum())]
    flow['fasting_hours_range']=[int(x.fasting_hours.min()),int(x.fasting_hours.max())]
    flow['fasting_hours_median']=float(x.fasting_hours.median())
    flow['bmi_median']=float(x.BMXBMI.median())
    flow['bmi_range']=[float(x.BMXBMI.min()),float(x.BMXBMI.max())]
    flow['survey_weights_positive']=int((x.survey_weight>0).sum())
    return x.reset_index(drop=True),relaxed.reset_index(drop=True),flow

def source_cohort(cache):
    manifest=json.loads((Path(__file__).parent/'source_manifest.json').read_text())
    for entry in manifest:
        if entry['cycle']=='2017-18':
            path=Path(cache)/entry['file']
            if hashlib.sha256(path.read_bytes()).hexdigest()!=entry['sha256']: raise ValueError('NHANES source fingerprint changed')
    d,_=cohort(cache,'2017-18')
    f=pd.read_sas(Path(cache)/'FASTQX_J.xpt',format='xport')[['SEQN','PHAFSTHR','PHAFSTMN']]
    d=d.merge(f,on='SEQN',validate='one_to_one')
    d['fasting_hours']=d.PHAFSTHR+d.PHAFSTMN/60
    if not d.fasting_hours.between(8,24,inclusive='left').all(): raise ValueError('invalid source duration')
    return d.sort_values('SEQN')

def fit_model(d,seed,features):
    rng=np.random.default_rng(seed);age=d.RIDAGEYR.to_numpy();fi=[];ca=[]
    for mask in (age<40,(age>=40)&(age<65),age>=65):
        idx=rng.permutation(np.flatnonzero(mask));k=int(.8*len(idx));fi.extend(idx[:k]);ca.extend(idx[k:])
    x=d[features].to_numpy();A=np.column_stack([np.ones(len(x)),x]);y=d.LBXGH.to_numpy()
    b=np.linalg.lstsq(A[fi],y[fi],rcond=None)[0];r=np.abs(y[ca]-A[ca]@b);j=bin_id(d.LBXGLU.to_numpy()[ca])
    return b,quantile(r),np.array([quantile(r[j==i]) for i in range(3)])

def evaluate(d,b,qg,qs,features,model,seed,cohort_name,epsilons=EPS):
    x=d[features].to_numpy(dtype=float);y=d.LBXGH.to_numpy(dtype=float);age=d.RIDAGEYR.to_numpy(dtype=float);g=d.LBXGLU.to_numpy(dtype=float)
    k=features.index('LBXGLU');slope=b[k+1];offset=b[0]+x@b[1:]-slope*g
    pred=offset+slope*g; masks=[np.ones(len(y),bool),age<40,(age>=40)&(age<65),age>=65]
    rows=[];joint=[];checks=0;weights=d.survey_weight.to_numpy()
    ref=intervals(offset,slope,g,qg,qs,0)['glucose_mondrian']
    for eps in epsilons:
        scen={m:[] for m in METHODS}
        for s in (-1,0,1):
            z=intervals(offset,slope,g*(1+s*eps),qg,qs,eps)
            l,h=z['partition_envelope']
            assert np.all(l<=ref[0]+1e-9) and np.all(h>=ref[1]-1e-9)
            checks+=len(g)
            for m,(l,h) in z.items(): scen[m].append(metrics(y,l,h,None))
        co=continuum(offset,slope,g,qg,qs,eps)
        l,h=co['partition_envelope'];assert np.all(l<=ref[0]+1e-9) and np.all(h>=ref[1]-1e-9);checks+=len(g)
        for m,ss in scen.items():
            cv=np.stack([r[0] for r in ss]);wi=np.stack([r[1] for r in ss]);sc=np.stack([r[2] for r in ss])
            l,h=co[m];cc=(y>=l)&(y<=h)
            for group,mask in zip(GROUPS,masks):
                for weighting in ['unweighted','blood_weighted']:
                    w=weights[mask] if weighting=='blood_weighted' else None
                    avg=lambda a:float(np.average(a[mask],weights=w))
                    rows.append(dict(seed=seed,cohort=cohort_name,model=model,epsilon=eps,method=m,group=group,weighting=weighting,n=int(mask.sum()),coverage_continuum=avg(cc),coverage_all3=avg(cv.all(axis=0)),coverage_zero=avg(cv[1]),mean_width=avg(wi.mean(axis=0)),mean_interval_score=avg(sc.mean(axis=0)),mae=avg(np.abs(pred-y)),rmse=np.sqrt(avg((pred-y)**2))))
        # Exact additional independent measurement-error support: BMI +/-2%, TG +/-5%.
        # For 4/5 features, compute report-wise Minkowski shifts and exact intersection
        # with propagated coordinates; test all nine endpoint/center combinations.
        if eps==.05 and model!='common' and cohort_name=='primary':
            dz=[];wplus=np.zeros(len(y));shift=np.zeros(len(y))
            for name,e in [('BMXBMI',.02),('LBXTR',.05)]:
                j=features.index(name);z=x[:,j];beta=b[j+1]
                zlo=z*(1-e);zhi=z*(1+e)
                # extrema across the report interval; verify cancellation to true contribution
                lowers=[];uppers=[]
                for report in (zlo,z,zhi):
                    al=beta*(report/(1+e)-z);ah=beta*(report/(1-e)-z)
                    lowers.append(np.minimum(al,ah));uppers.append(np.maximum(al,ah))
                lm=np.stack(lowers);um=np.stack(uppers)
                assert np.max(np.abs(lm.max(axis=0)))<1e-9 and np.max(np.abs(um.min(axis=0)))<1e-9
                checks+=2*len(y);wplus+=(um-lm).mean(axis=0);shift+=abs(beta)*z*e
            for m in ('glucose_mondrian','partition_envelope'):
                l,h=co[m];prop=m=='partition_envelope'
                # Without propagation, nominal intersection contracts by exact sum of deviations.
                lc=l if prop else l+shift;hc=h if prop else h-shift
                wid=np.stack([r[1] for r in scen[m]]).mean(axis=0)+(wplus if prop else 0)
                for group,mask in zip(GROUPS,masks):
                    joint.append(dict(seed=seed,model=model,group=group,method=m,n=int(mask.sum()),coverage_glucose_only=float(((y>=l)&(y<=h))[mask].mean()),coverage_joint=float(((y>=lc)&(y<=hc))[mask].mean()),mean_joint_width=float(wid[mask].mean()),extra_width=float((wplus if prop else np.zeros(len(y)))[mask].mean())))
    return rows,joint,checks

def main():
    p=argparse.ArgumentParser();p.add_argument('--nhanes-cache',required=True);p.add_argument('--ensanut-cache',required=True);p.add_argument('--out',required=True);p.add_argument('--splits',type=int,default=200);args=p.parse_args()
    out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    d,relaxed,flow=official_cohort(args.ensanut_cache);source=source_cohort(args.nhanes_cache)
    flow['nhanes_source_n']=len(source);(out/'linkage_flow.json').write_text(json.dumps(flow,indent=2)+'\n');print(flow,flush=True)
    rows=[];joint=[];checks=0
    for i,seed in enumerate(range(20261001,20261001+args.splits),1):
        for model,features in FEATURES.items():
            b,qg,qs=fit_model(source,seed,features)
            r,j,c=evaluate(d,b,qg,qs,features,model,seed,'primary');rows+=r;joint+=j;checks+=c
            if model=='full':
                r,j,c=evaluate(relaxed,b,qg,qs,features,model,seed,'replicate_relaxed',(.05,));rows+=r;checks+=c
        if i%20==0:print('splits',i,flush=True)
    d=pd.DataFrame(rows);j=pd.DataFrame(joint)
    d.to_csv(out/'split_metrics.csv',index=False);j.to_csv(out/'joint_splits.csv',index=False)
    keys=['cohort','model','epsilon','method','group','weighting']
    cols=['n','coverage_continuum','coverage_all3','coverage_zero','mean_width','mean_interval_score','mae','rmse']
    d.groupby(keys)[cols].mean().reset_index().to_csv(out/'r03_aggregate.csv',index=False,float_format='%.9f')
    s=d[d.group!='all'].groupby(['seed','cohort','model','epsilon','method','weighting']).coverage_continuum.min().reset_index()
    s.groupby(['cohort','model','epsilon','method','weighting']).coverage_continuum.agg(['mean',lambda x:x.quantile(.025),lambda x:x.quantile(.975)]).set_axis(['min_mean','min_p025','min_p975'],axis=1).reset_index().to_csv(out/'r03_subgroup.csv',index=False,float_format='%.9f')
    j.groupby(['model','group','method'])[['n','coverage_glucose_only','coverage_joint','mean_joint_width','extra_width']].mean().reset_index().to_csv(out/'r03_joint.csv',index=False,float_format='%.9f')
    pair=d[(d.cohort=='primary')&(d.epsilon==.05)&(d.weighting=='unweighted')&(d.group=='all')&(d.method=='partition_envelope')].pivot(index='seed',columns='model',values=['coverage_continuum','mean_width','mean_interval_score','mae','rmse'])
    p=[]
    for a,b in [('full','common'),('extended','full')]:
        for metric in pair.columns.levels[0]:
            z=pair[metric][a]-pair[metric][b];p.append(dict(comparison=f'{a}_minus_{b}',metric=metric,mean=z.mean(),p025=z.quantile(.025),p975=z.quantile(.975),positive_fraction=(z>0).mean()))
    pd.DataFrame(p).to_csv(out/'r03_paired.csv',index=False,float_format='%.9f')
    (out/'r03_checks.json').write_text(json.dumps({'splits':args.splits,'scalar_containment_and_cancellation_checks':checks,'metric_rows':len(d),'joint_rows':len(j)},indent=2)+'\n')
    print('verified',checks,flush=True)
if __name__=='__main__': main()
